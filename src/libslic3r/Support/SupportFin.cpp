#include "SupportFin.hpp"

#include <algorithm>
#include <array>
#include <boost/log/trivial.hpp>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <queue>
#include <utility>
#include <vector>

#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Fill/FillArcOverhang.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "libslic3r/Geometry/MedialAxis.hpp"
#include "libslic3r/I18N.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/NonplanarTopSlice.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Slicing.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r {

bool has_painted_support_fins(const ModelObject &object)
{
    return std::any_of(object.volumes.begin(), object.volumes.end(), [](const ModelVolume *volume) {
        return volume->is_model_part() && volume->supported_facets.has_facets(*volume, EnforcerBlockerType::FIN_SUPPORT);
    });
}

bool PrintObject::has_support_material() const
{
    return has_support_material(config()) || has_painted_support_fins(*model_object());
}

int PrintObject::selected_fin_filament() const
{
    const auto &cfg = config();
    if (cfg.support_fin_filament.value <= 0 ||
        (!has_auto_fins(cfg) && !has_painted_support_fins(*model_object()))) return 0;
    return cfg.support_fin_filament.value;
}

namespace {

// A private ownership marker survives collection cloning. No generated fin is
// inferred from an extrusion role shared with ordinary overhang supports.
class FinPaths final : public ExtrusionEntityCollection {
public:
    // Only the first fin collection on a layer owns its original metadata.
    // Reconstructing it from bead widths would change ordinary support islands.
    std::optional<ExPolygons> previous_islands;
    bool contact = false;
    ExtrusionEntity *clone() const override { return new FinPaths(*this); }
    ExtrusionEntity *clone_move() override { return new FinPaths(std::move(*this)); }
};

class FinLayer final : public SupportLayer {
public:
    FinLayer(size_t id, size_t interface_id, PrintObject *object, double height, double z) :
        SupportLayer(id, interface_id, object, height, z, -1.) {}
    ~FinLayer() override = default;
};

void relink(PrintObject &object)
{
    auto &layers = object.support_layers();
    std::sort(layers.begin(), layers.end(), [](const auto *a, const auto *b) { return a->print_z < b->print_z; });
    for (size_t i = 0; i < layers.size(); ++i) {
        layers[i]->set_id(i);
        layers[i]->lower_layer = i ? layers[i - 1] : nullptr;
        layers[i]->upper_layer = i + 1 < layers.size() ? layers[i + 1] : nullptr;
    }
}

bool remove_fins(PrintObject &object)
{
    auto &layers = object.support_layers();
    bool changed = false;
    for (auto layer = layers.begin(); layer != layers.end();) {
        auto &entities = (*layer)->support_fills.entities;
        bool removed = false;
        std::optional<ExPolygons> previous_islands;
        for (auto entity = entities.begin(); entity != entities.end();) {
            if (auto *fin = dynamic_cast<FinPaths *>(*entity)) {
                if (fin->previous_islands)
                    previous_islands = std::move(fin->previous_islands);
                delete *entity;
                entity = entities.erase(entity);
                removed = changed = true;
            } else ++entity;
        }
        if (removed && entities.empty() && dynamic_cast<FinLayer *>(*layer)) {
            delete static_cast<FinLayer *>(*layer);
            layer = layers.erase(layer);
        } else {
            if (previous_islands)
                (*layer)->support_islands = std::move(*previous_islands);
            ++layer;
        }
    }
    if (changed) relink(object);
    return changed;
}

Polygons coverage(const Polyline &line, double width)
{
    return offset(Polylines{line}, float(scale_(0.5 * width)), jtRound, DefaultLineMiterLimit, etOpenRound);
}

struct FinCandidate { Vec2d anchor; Vec2d normal; };
struct PaintedFinTriangle { std::array<Vec3d, 3> points; Vec2d normal; double normal_z; };

bool wants_fins(const PrintObject &object)
{
    return PrintObject::has_auto_fins(object.config()) || has_painted_support_fins(*object.model_object());
}

using FinPatch = std::vector<PaintedFinTriangle>;

std::vector<FinPatch> painted_fin_patches(const PrintObject &object)
{
    std::vector<FinPatch> result;
    for (const ModelVolume *volume : object.model_object()->volumes) {
        if (!volume->is_model_part() || !volume->supported_facets.has_facets(*volume, EnforcerBlockerType::FIN_SUPPORT)) continue;
        const auto facets = volume->supported_facets.get_facets_strict(*volume, EnforcerBlockerType::FIN_SUPPORT);
        if (facets.indices.empty()) continue;
        const Transform3d transform = object.trafo_sliced() * volume->get_matrix();
        const double orientation = transform.linear().determinant() < 0. ? -1. : 1.;
        // The project stores painted facets, not brush gesture IDs. Strict
        // facets are split at T-junctions, so a shared edge identifies one
        // continuous mark, even across brush subdivisions.
        for (const auto &patch : its_split(facets)) {
            auto &out = result.emplace_back();
            out.reserve(patch.indices.size());
            for (const auto &indices : patch.indices) {
                if (object.print()->canceled()) throw CanceledException();
                PaintedFinTriangle triangle;
                for (size_t i = 0; i < 3; ++i) triangle.points[i] = transform * patch.vertices[indices[i]].cast<double>();
                const Vec3d normal = orientation * (triangle.points[1] - triangle.points[0]).cross(triangle.points[2] - triangle.points[0]);
                triangle.normal_z = normal.norm() > EPSILON ? normal.z() / normal.norm() : 0.;
                triangle.normal = normal.head<2>();
                if (triangle.normal.norm() > EPSILON) triangle.normal.normalize();
                else triangle.normal.setZero();
                // Keep horizontal paint too: an unsupported painted placement
                // must not fall back to automatic fins elsewhere on the model.
                out.push_back(std::move(triangle));
            }
        }
    }
    return result;
}

bool tab_layer(const Layer &layer, const PrintObjectConfig &config)
{
    const double end = std::ceil((layer.print_z - EPSILON) / config.support_fin_tab_spacing.value) * config.support_fin_tab_spacing.value;
    return end > EPSILON && layer.print_z <= end + EPSILON &&
        layer.print_z - layer.height >= end - config.support_fin_tab_height.value - EPSILON;
}

bool painted_contact(const std::vector<PaintedFinTriangle> &paint, const Vec2d &contact,
                     const Vec2d &normal, double width, const Layer &layer)
{
    const Vec2d tangent(-normal.y(), normal.x());
    // A round bead does not contact a sloped wall over its full height.
    // Require continuous paint across the bead's width and central contact
    // band. The radial slab still binds it to the measured slice boundary,
    // and the later tab checks independently verify actual model contact.
    const double contact_half_height = 0.125 * layer.height;
    const double bottom = layer.slice_z - contact_half_height, top = layer.slice_z + contact_half_height;
    const double drift = std::min(0.25 * width, 0.5 * layer.height) + EPSILON;
    Polygons projected;
    for (const auto &triangle : paint) {
        if (triangle.normal.dot(normal) < 0.9) continue;
        std::array<Vec3d, 3> local;
        for (size_t i = 0; i < local.size(); ++i) {
            const Vec2d delta = triangle.points[i].head<2>() - contact;
            local[i] = Vec3d(delta.dot(normal), delta.dot(tangent), triangle.points[i].z());
        }
        const auto outside = [&](int axis, double value, bool above) {
            return std::all_of(local.begin(), local.end(), [=](const Vec3d &p) {
                return above ? p[axis] > value : p[axis] < value;
            });
        };
        if (outside(2, top, true) || outside(2, bottom, false) ||
            outside(1, 0.5 * width, true) || outside(1, -0.5 * width, false) ||
            outside(0, drift, true) || outside(0, -drift, false)) continue;
        std::vector<Vec3d> clipped(local.begin(), local.end());
        for (double sign : {-1., 1.}) {
            std::vector<Vec3d> next;
            for (size_t i = 0; i < clipped.size(); ++i) {
                const Vec3d &a = clipped[i], &b = clipped[(i + 1) % clipped.size()];
                const double da = sign * a.x() - drift, db = sign * b.x() - drift;
                if (da <= 0.) next.push_back(a);
                if ((da < 0. && db > 0.) || (da > 0. && db < 0.))
                    next.push_back(a + (b - a) * (da / (da - db)));
            }
            clipped = std::move(next);
        }
        if (clipped.size() < 3) continue;
        Polygon polygon;
        for (const Vec3d &point : clipped)
            polygon.points.push_back(Point::new_scale(Vec2d(point.y(), point.z())));
        polygon.make_counter_clockwise();
        projected.push_back(std::move(polygon));
    }
    const Polygon required = Polygon::new_scale({Vec2d(-0.5 * width, bottom), Vec2d(0.5 * width, bottom),
        Vec2d(0.5 * width, top), Vec2d(-0.5 * width, top)});
    return !projected.empty() && diff_ex(Polygons{required}, union_(projected)).empty();
}

std::vector<FinCandidate> painted_fin_candidates(const PrintObject &object, const std::vector<PaintedFinTriangle> &paint)
{
    std::vector<FinCandidate> result;
    const double spacing = object.config().support_fin_spacing.value;
    for (const Layer *layer : object.layers()) {
        const double z = layer->slice_z;
        for (const auto &triangle : paint) {
            if (object.print()->canceled()) throw CanceledException();
            if (triangle.normal.squaredNorm() < 0.5) continue;
            std::vector<Vec2d> intersections;
            for (size_t i = 0; i < 3; ++i) {
                const Vec3d &a = triangle.points[i], &b = triangle.points[(i + 1) % 3];
                if ((a.z() <= z && b.z() > z) || (b.z() <= z && a.z() > z))
                    intersections.push_back((a + (b - a) * ((z - a.z()) / (b.z() - a.z()))).head<2>());
            }
            if (intersections.size() != 2) continue;
            const size_t count = std::max<size_t>(1, size_t(std::ceil((intersections[1] - intersections[0]).norm() / spacing)));
            for (size_t i = 0; i < count; ++i) {
                const Vec2d anchor = intersections[0] + (intersections[1] - intersections[0]) * ((double(i) + 0.5) / double(count));
                if (std::any_of(result.begin(), result.end(), [&](const FinCandidate &candidate) {
                    return candidate.normal.dot(triangle.normal) > 0.9 && (candidate.anchor - anchor).squaredNorm() < spacing * spacing;
                })) continue;
                if (!painted_contact(paint, anchor, triangle.normal, object.config().support_fin_tab_width.value, *layer)) continue;
                // These are alternative anchors for one painted wall, not
                // separate requested fins. Bound the search on very wide paint.
                if (result.size() == 128) return result;
                result.push_back({anchor, triangle.normal});
            }
        }
    }
    return result;
}

bool validate(const PrintObject &object, double &base_nozzle)
{
    bool check_wall_contact = false;
    const auto &config = object.config();
    const auto &printer = object.print()->config();
    if (printer.belt_printer.value || config.raft_layers.value || printer.spiral_mode.value ||
        object.layers().empty() || object.layers().front()->print_z - object.layers().front()->height > EPSILON)
        throw SlicingError(_u8L("Stabilizing fins require a flat-bed object starting on the plate, without a raft or spiral vase."));
    if (printer.print_sequence.value != PrintSequence::ByLayer)
        throw SlicingError(_u8L("Stabilizing fins require printing by layer. Sequential object clearance does not yet include the generated fins."));
    if (printer.enable_prime_tower.value)
        throw SlicingError(_u8L("Disable the prime tower when using stabilizing fins. Tower placement does not yet account for the generated fins."));
    if (object.has_support() && printer.independent_support_layer_height.value)
        throw SlicingError(_u8L("Disable independent support layer height when combining stabilizing fins with overhang supports."));
    if (object.get_shared_object() || std::any_of(object.print()->objects().begin(), object.print()->objects().end(),
        [&object](const PrintObject *other) { return other->get_shared_object() == &object; }))
        throw SlicingError(_u8L("Stabilizing fins cannot currently be used with objects sharing cached sliced layers. Use independent objects or disable fins."));
    for (size_t ri = 0; ri < object.num_printing_regions(); ++ri) {
        const auto &region = object.printing_region(ri).config();
        check_wall_contact |= region.nonplanar_layers.value || region.nonplanar_infill.value ||
            region.nonplanar_top_surface.value || region.top_surface_z_mode.value != TopSurfaceZMode::Disabled ||
            region.perimeter_layering.value != PerimeterLayeringMode::Standard;
    }
    // Leave tool selection and purge overrides to ordinary support dispatch.
    // When the tool is automatic, size the path for every nozzle that could
    // be active rather than silently treating Automatic as filament one.
    const auto tools = object.print()->extruders();
    const bool assigns_tools = object.print()->filament_map_assigns_tools();
    const auto nozzle_range = [&](int selection) {
        const auto diameter = [&](int filament) {
            return nozzle_diameter_for_filament(printer, filament, assigns_tools);
        };
        double lo = diameter(selection), hi = lo;
        if (!selection && !tools.empty()) {
            lo = hi = diameter(int(tools.front()) + 1);
            for (unsigned id : tools) {
                const double d = diameter(int(id) + 1);
                lo = std::min(lo, d);
                hi = std::max(hi, d);
            }
        }
        return std::make_pair(lo, hi);
    };
    const int fin = object.selected_fin_filament();
    const auto base = nozzle_range(fin ? fin : config.support_filament.value);
    base_nozzle = base.second;
    if (!std::isfinite(config.support_fin_base_width.value) || config.support_fin_base_width.value < 0. ||
        config.support_fin_base_width.value > 15. || !std::isfinite(config.support_fin_bridge_height.value) ||
        config.support_fin_bridge_height.value < 0. || config.support_fin_bridge_height.value > 3.)
        throw SlicingError(_u8L("Fin base width per side must be between 0 and 15 mm and fin contact height between 0 and 3 mm."));
    const std::array<double, 7> dimensions{config.support_fin_thickness.value, config.support_fin_length.value,
        config.support_fin_spacing.value, config.support_fin_gap.value, config.support_fin_tab_width.value,
        config.support_fin_tab_height.value, config.support_fin_tab_spacing.value};
    if (std::any_of(dimensions.begin(), dimensions.end(), [](double v) { return !std::isfinite(v) || v <= 0.; }) ||
        !std::isfinite(config.support_fin_bridge_length.value) ||
        config.support_fin_bridge_length.value < 0. || config.support_fin_bridge_length.value > 15. ||
        !std::isfinite(config.support_fin_bridge_gap.value) || config.support_fin_bridge_gap.value < 0. ||
        config.support_fin_thickness.value < base_nozzle || config.support_fin_thickness.value > 3. * base.first ||
        config.support_fin_tab_width.value < base_nozzle ||
        config.support_fin_tab_width.value > config.support_fin_thickness.value ||
        config.support_fin_gap.value > std::min(1., 2. * base.first) || config.support_fin_length.value > 20. ||
        config.support_fin_spacing.value < 5. || config.support_fin_tab_spacing.value < 4. * config.support_fin_tab_height.value)
        throw SlicingError(_u8L("Stabilizing fin dimensions are invalid for this nozzle. Fin thickness must be one to three nozzle diameters, tab width between one nozzle diameter and fin thickness, and the gap at most two nozzle diameters or 1 mm."));
    for (const Layer *layer : object.layers())
        if (layer->height > config.support_fin_tab_height.value + EPSILON || layer->height >= config.support_fin_tab_width.value)
            throw SlicingError(_u8L("Stabilizing fin tabs must fit at least one complete print layer and be wider than the layer height."));
    return check_wall_contact;
}

// A slice can touch a tab in XY even when the actual wall is lowered or
// staggered. Only accept a contact with a deposited outer bead occupying
// the tab's height band. Do not move or replace the original wall course.
bool tab_contacts_wall(const Layer &layer, const Point &tab_tip, double tab_width)
{
    const Vec2d tip = unscale(tab_tip);
    bool touches = false;
    bool raised_wall = false;
    for (const LayerRegion *region : layer.regions())
        for_each_extrusion_path(region->perimeters, [&](const ExtrusionPath &path) {
            if ((path.role() != erExternalPerimeter && path.role() != erOverhangPerimeter && !path.staggered_perimeter) ||
                path.is_force_no_extrusion() || path.mm3_per_mm <= 0.)
                return;
            const auto &points = path.polyline.points;
            const double radius = 0.5 * (path.width + tab_width);
            for (size_t i = 1; i < points.size(); ++i) {
                const Vec2d a = unscale(points[i - 1].to_point()), b = unscale(points[i].to_point());
                const Vec2d ab = b - a;
                const double length2 = ab.squaredNorm();
                if (length2 <= sqr(EPSILON)) continue;
                const double t = std::clamp((tip - a).dot(ab) / length2, 0., 1.);
                if ((tip - a - t * ab).squaredNorm() >= sqr(radius)) continue;
                const double z = path.z_contoured ? unscale<double>(points[i - 1].z()) +
                    t * unscale<double>(points[i].z() - points[i - 1].z()) : 0.;
                const double overlap = std::min(0., z) - std::max(-layer.height, z - path.height);
                raised_wall |= z > EPSILON;
                touches |= overlap > 0.25 * std::min(layer.height, double(path.height));
            }
        });
    return touches && !raised_wall;
}

// Forecasting can run while another object is slicing. Read only the immutable
// volume hulls, never another object's layers or mutable 2D projection cache.
// Empty means we cannot refine the original bounding-box rejection.
struct FinNeighbour {
    Polygons footprint;
    BoundingBox bounds;
};
using FinNeighbours = std::map<const PrintObject *, FinNeighbour>;
Polygons neighbour_envelope(const PrintObject &other, double gap)
{
    const auto &printer = other.print()->config();
    const auto &cfg = other.config();
    if (other.cut_segment() || printer.belt_printer.value || !printer.slicing_pipeline_plugin.values.empty() ||
        printer.build_plate_tilt_x.value != 0. || printer.build_plate_tilt_y.value != 0. ||
        printer.nozzle_diameter.values.empty()) return {};
    for (size_t i = 0; i < other.num_printing_regions(); ++i) {
        const auto &region = other.printing_region(i).config();
        if (region.layer_rotation_b.value != 0. || region.layer_rotation_c.value != 0. || region.make_overhang_printable.value ||
            (region.fuzzy_skin.value != FuzzySkinType::None && region.fuzzy_skin.value != FuzzySkinType::Disabled_fuzzy))
            return {};
    }
    // The print transform includes filament shrinkage and centers each object
    // in its slice frame. Instance offsets are applied separately below.
    Points points;
    for (const ModelVolume *volume : other.model_object()->volumes) {
        if (!volume->is_model_part()) continue;
        const auto &hull = volume->get_convex_hull_shared_ptr();
        if (!hull || hull->its.vertices.empty()) return {};
        const Transform3d transform = other.trafo_sliced() * volume->get_matrix();
        for (const auto &vertex : hull->its.vertices) {
            const Vec3d p = transform * vertex.cast<double>();
            if (!p.allFinite()) return {};
            points.push_back(Point::new_scale(p.x(), p.y()));
        }
    }
    const Polygon hull = Geometry::convex_hull(std::move(points));
    if (hull.points.size() < 3) return {};
    const auto &diameters = printer.nozzle_diameter.values;
    const double margin = gap + std::abs(cfg.xy_contour_compensation.value) + std::abs(cfg.xy_hole_compensation.value) +
        2. * cfg.slice_closing_radius.value + printer.resolution.value + *std::max_element(diameters.begin(), diameters.end());
    return offset(hull, scaled<float>(margin), jtSquare);
}

// Every copy must fit. A diagonal part can have large empty corners inside
// its bounding box. Require clearance from its entire projected hull instead.
bool placement_clear(const PrintObject &object, const Polygons &local, FinNeighbours &neighbours,
                     bool check_supports = true, const Layer *level = nullptr)
{
    const Print &print = *object.print();
    Polygon bed = Polygon::new_scale(print.config().printable_area.values);
    const Point plate_origin = Point::new_scale(print.get_plate_origin().head<2>());
    bed.translate(plate_origin);
    Polygons excluded;
    // Project all configured keep-out volumes, even those raised above the
    // bed. This is conservative for short fins and avoids entering a gantry
    // or cleaner volume later in the fin's height.
    for (const auto &regions : get_bed_excluded_regions_by_extruder(print.config()))
        for (const auto &region : regions) {
            excluded.push_back(region.polygon);
            excluded.back().translate(plate_origin);
        }
    // Legacy profiles may concatenate independent four-point rectangles.
    // The generic volume helper also accepts a single polygon; retain each
    // legacy rectangle explicitly so joining them cannot hide a keep-out.
    const Pointfs &legacy = print.config().bed_exclude_area.values;
    if (legacy.size() > 4 && legacy.size() % 4 == 0)
        for (size_t i = 0; i < legacy.size(); i += 4) {
            Polygon rectangle = Polygon::new_scale(Pointfs(legacy.begin() + i, legacy.begin() + i + 4));
            rectangle.make_counter_clockwise();
            rectangle.translate(plate_origin);
            excluded.push_back(std::move(rectangle));
        }
    excluded = union_(excluded);
    for (const PrintInstance &instance : object.instances()) {
        if (print.canceled()) throw CanceledException();
        Polygons world = local;
        for (Polygon &p : world) p.translate(instance.shift);
        if (!diff_ex(world, Polygons{bed}).empty()) return false;
        if (!excluded.empty() && !intersection_ex(world, excluded).empty()) return false;
        const BoundingBox world_bounds = get_extents(world);
        for (const PrintObject *other : print.objects())
            for (const PrintInstance &other_instance : other->instances()) {
                if (other == &object && &other_instance == &instance) continue;
                auto [it, inserted] = neighbours.try_emplace(other);
                FinNeighbour &neighbour = it->second;
                if (inserted) {
                    const double gap = object.config().support_fin_gap.value;
                    neighbour.footprint = neighbour_envelope(*other, gap);
                    if (neighbour.footprint.empty()) {
                        BoundingBox fallback = other->bounding_box();
                        fallback.offset(scale_(gap));
                        neighbour.footprint.push_back(fallback.polygon());
                    }
                    // The raw model box may not contain the compensated footprint.
                    neighbour.bounds = get_extents(neighbour.footprint);
                }
                BoundingBox bounds = neighbour.bounds;
                bounds.translate(other_instance.shift);
                if (!world_bounds.overlap(bounds)) continue;
                Polygons relative = world;
                for (Polygon &p : relative) p.translate(-other_instance.shift);
                if (!intersection_ex(relative, neighbour.footprint).empty()) return false;
            }
        if (!check_supports) continue;
        for (const PrintObject *other : print.objects())
            for (const PrintInstance &other_instance : other->instances()) {
                Polygons relative = world;
                for (Polygon &p : relative) p.translate(-other_instance.shift);
                const BoundingBox bounds = get_extents(relative);
                for (const SupportLayer *layer : other->support_layers()) {
                    if (print.canceled()) throw CanceledException();
                    if (level && (layer->print_z <= level->print_z - level->height + EPSILON ||
                                  layer->print_z - layer->height >= level->print_z - EPSILON))
                        continue;
                    if (!layer->support_islands.empty() && bounds.overlap(get_extents(layer->support_islands)) &&
                        !intersection_ex(relative, layer->support_islands).empty()) return false;
                }
            }
    }
    return true;
}

enum class FinPlacement { NoContact, Obstructed, Partial, Placed };

// Index paths by their owner's nominal layer, not by every layer they span.
// Side fins are emitted at nominal Z, but a nearby bead from a different
// layer can reach into their bodies or tabs. Keep bounds conservative; test
// individual segments only after the Z and XY broad phases agree.
class DisplacedFinObstacles {
    struct Path {
        const ExtrusionPath *source;
        BoundingBox bounds;
    };
    struct Level {
        double z;
        std::vector<Path> paths;
    };
    std::vector<Level> levels;
    double max_above = 0., max_below = 0.;

public:
    explicit DisplacedFinObstacles(const PrintObject &object)
    {
        for (const Layer *layer : object.layers()) {
            if (object.print()->canceled()) throw CanceledException();
            Level level{layer->print_z, {}};
            const auto collect = [&](const ExtrusionPath &path) {
                if (!path.z_contoured || path.is_force_no_extrusion() || path.mm3_per_mm <= 0. ||
                    path.polyline.points.size() < 2) return;
                BoundingBox bounds;
                coord_t lo = 0, hi = 0;
                for (const Point3 &p : path.polyline.points) {
                    lo = std::min(lo, p.z());
                    hi = std::max(hi, p.z());
                    bounds.merge(p.to_point());
                }
                if (lo == 0 && hi == 0 && path.height <= layer->height + EPSILON) return;
                max_above = std::max(max_above, unscale<double>(hi));
                max_below = std::max(max_below, path.height - unscale<double>(lo));
                bounds.offset(scaled<coord_t>(0.5 * path.width + 0.002));
                level.paths.push_back({&path, bounds});
            };
            for (const LayerRegion *region : layer->regions()) {
                for_each_extrusion_path(region->perimeters, collect);
                for_each_extrusion_path(region->fills, collect);
            }
            if (!level.paths.empty()) levels.push_back(std::move(level));
        }
    }

    bool empty() const { return levels.empty(); }

    bool intersects(const Polygons &area, const Layer &layer) const
    {
        if (levels.empty()) return false;
        const double bottom = layer.print_z - layer.height, top = layer.print_z;
        const BoundingBox bounds = get_extents(area);
        auto level = std::lower_bound(levels.begin(), levels.end(), bottom - max_above,
            [](const Level &l, double z) { return l.z < z; });
        for (; level != levels.end() && level->z < top + max_below; ++level) {
            for (const Path &entry : level->paths) {
                if (!bounds.overlap(entry.bounds)) continue;
                const auto &path = *entry.source;
                const auto &points = path.polyline.points;
                for (size_t i = 1; i < points.size(); ++i) {
                    const auto &a = points[i - 1], &b = points[i];
                    if (level->z + unscale<double>(std::max(a.z(), b.z())) <= bottom + EPSILON ||
                        level->z + unscale<double>(std::min(a.z(), b.z())) - path.height >= top - EPSILON) continue;
                    Polyline centerline(a.to_point(), b.to_point());
                    if (centerline.first_point() == centerline.last_point()) ++centerline.points.back().x();
                    if (!intersection_ex(area, coverage(centerline, path.width)).empty()) return true;
                }
            }
        }
        return false;
    }
};

struct LoweredBead {
    double bottom_z;
    Point a, b;
    double width;

    BoundingBox bounds() const
    {
        BoundingBox box;
        box.merge(a);
        box.merge(b);
        box.offset(scale_(0.5 * width));
        return box;
    }
};

std::vector<LoweredBead> lowered_model_beads(const PrintObject &object, const Polylines &wall,
                                            double fin_width, double tip_reach)
{
    BoundingBox fin_bounds;
    for (const Polyline &line : wall) fin_bounds.merge(get_extents(line));
    fin_bounds.offset(scale_(0.5 * fin_width + tip_reach + 0.002));
    std::vector<LoweredBead> result;
    for (const Layer *layer : object.layers()) {
        if (object.print()->canceled()) throw CanceledException();
        const double nominal_bottom = layer->print_z - layer->height;
        const auto collect = [&](const ExtrusionPath &path) {
            if (!path.z_contoured || path.is_force_no_extrusion() || path.mm3_per_mm <= 0.) return;
            const auto &points = path.polyline.points;
            for (size_t i = 1; i < points.size(); ++i) {
                const auto &a = points[i - 1], &b = points[i];
                const double bottom = layer->print_z - path.height + unscale<double>(std::min(a.z(), b.z()));
                if (bottom >= nominal_bottom - EPSILON) continue;
                const LoweredBead bead{bottom, a.to_point(), b.to_point(), path.width};
                if (bead.bounds().overlap(fin_bounds)) result.push_back(bead);
            }
        };
        for (const LayerRegion *region : layer->regions()) {
            for_each_extrusion_path(region->perimeters, collect);
            for_each_extrusion_path(region->fills, collect);
        }
    }
    std::sort(result.begin(), result.end(), [](const auto &a, const auto &b) { return a.bottom_z < b.bottom_z; });
    return result;
}

void append_fin_layer(PrintObject &object, size_t li, std::unique_ptr<FinPaths> paths, Polygons deposited,
                      bool contact = false)
{
    if (paths->entities.empty()) return;
    const Layer &layer = *object.layers()[li];
    auto *support = object.get_support_layer_at_printz(layer.print_z, EPSILON);
    if (!support) {
        auto &layers = object.support_layers();
        const auto position = std::lower_bound(layers.begin(), layers.end(), layer.print_z,
            [](const SupportLayer *entry, double z) { return entry->print_z < z; });
        support = new FinLayer(layers.size(), li, &object, layer.height, layer.print_z);
        layers.insert(position, support);
    }
    if (std::none_of(support->support_fills.entities.begin(), support->support_fills.entities.end(),
        [](const ExtrusionEntity *entry) { return dynamic_cast<const FinPaths *>(entry) != nullptr; }))
        paths->previous_islands = support->support_islands;
    // Contact geometry limits foot expansion. It never creates or modifies
    // an ordinary support interface, even on a shared support layer.
    paths->contact = contact;
    paths->no_sort = true;
    append(support->support_islands, union_ex(deposited));
    support->support_fills.entities.push_back(paths.release());
}

void append_fin_line(FinPaths &paths, Polygons &deposited, const Polyline &line, double width, double height, double nozzle)
{
    const Flow flow{float(width), float(height), float(nozzle)};
    auto path = std::make_unique<ExtrusionPath>(erSupportMaterial, flow.mm3_per_mm(), float(width), float(height));
    path->polyline = Polyline3(line);
    paths.entities.push_back(path.release());
    append(deposited, coverage(line, width));
}

template <class Emit>
void for_each_fin_rail(const Polyline &line, double width, double height, double nozzle, Emit emit)
{
    if (width < 2. * nozzle) {
        emit(line, width);
        return;
    }
    const double bead = 0.5 * (width + height * (1. - PI / 4.));
    std::array<Polyline, 2> rails;
    for (size_t i = 0; i < line.points.size(); ++i) {
        const Vec2d p = unscale(line.points[i]);
        const Point &a = line.points[i > 0 ? i - 1 : i];
        const Point &b = line.points[std::min(i + 1, line.points.size() - 1)];
        const Vec2d direction = unscale(b) - unscale(a);
        if (direction.norm() <= EPSILON) {
            emit(line, width);
            return;
        }
        // Bound the displacement by half the road spacing at corners.
        const Vec2d delta = Vec2d(-direction.y(), direction.x()).normalized() * (0.5 * (width - bead));
        rails[0].points.push_back(Point::new_scale(p + delta));
        rails[1].points.push_back(Point::new_scale(p - delta));
    }
    for (const auto &rail : rails) emit(rail, bead);
}

// A painted line tests many adjacent seats on the same tread. Clip its
// candidate roof to the exported arc walls only once per affected region.
class FinRoofWalls {
    std::map<const LayerRegion *, std::optional<ExtrusionEntityCollection>> m_cache;
public:
    const ExtrusionEntityCollection &operator()(const LayerRegion &region)
    {
        const auto &fills = region.fills.entities;
        auto [it, fresh] = m_cache.try_emplace(&region);
        if (fresh && std::any_of(fills.begin(), fills.end(), [](const auto *fill) { return is_arc_fill(fill->role()); })) {
            auto &clipped = it->second.emplace();
            visit_arc_perimeters({&region.perimeters}, {fills.begin(), fills.end()}, region.region().config(), false,
                                 [&](const ExtrusionPath &wall) { clipped.append(wall); });
        }
        return it->second ? *it->second : region.perimeters;
    }
};

// A point hit is not a printable seat. Measure the length of the deposited
// roof road borne by this cap, discounting contact only at the outer edge
// of a flattened bead. A round bridge must sit on the flat of the tip.
double fin_roof_bearing(const Polyline &cap, const PrintObject &object, size_t li, double width, FinRoofWalls &walls)
{
    const auto &layers = object.layers();
    const Layer &layer = *layers[li];
    // The bulging sides do not meet at a layer boundary. Use the flat top
    // and bottom of the deposited sections, with only writer rounding in Z.
    constexpr double z_tolerance = 0.001;
    const double tip_face = width - layer.height;
    const Polygons seat = coverage(cap, 0.85 * tip_face);
    double bearing = 0.;
    for (size_t idx = li + 1; idx < layers.size(); ++idx) {
        const auto &model = *layers[idx];
        if (model.print_z - 2. * model.height > layer.print_z + z_tolerance) break;
        const auto consider = [&](const ExtrusionPath &path) {
            if (path.mm3_per_mm <= 0. || path.is_force_no_extrusion()) return;
            const auto &points = path.polyline.points;
            const double roof_face = is_bridge(path.role()) ? 0. : std::max(0., double(path.width - path.height));
            const double full_reach = 0.5 * (tip_face + roof_face) + 0.001; // Writer XY precision.
            BoundingBox nearby = get_extents(cap);
            nearby.offset(scale_(full_reach));
            for (size_t i = 1; i < points.size(); ++i) {
                const auto &a = points[i - 1], &b = points[i];
                Line roof(a.to_point(), b.to_point());
                if (!nearby.overlap(BoundingBox(roof.a.cwiseMin(roof.b), roof.a.cwiseMax(roof.b)))) continue;
                const double nominal_gap = model.print_z - path.height - layer.print_z;
                const double za = nominal_gap + (path.z_contoured ? unscale<double>(a.z()) : 0.);
                const double zb = nominal_gap + (path.z_contoured ? unscale<double>(b.z()) : 0.);
                if (std::max(za, zb) < -EPSILON || std::min(za, zb) > z_tolerance) continue;
                if (za != zb) {
                    // A sloping segment may only seat in the middle. Restrict
                    // its XY projection to the interval which actually meets
                    // this layer; proximity elsewhere is not a contact.
                    const double t0 = (-EPSILON - za) / (zb - za), t1 = (z_tolerance - za) / (zb - za);
                    const Vec2d start = unscale(roof.a), delta = unscale(roof.b) - start;
                    roof.a = Point::new_scale(start + std::clamp(std::min(t0, t1), 0., 1.) * delta);
                    roof.b = Point::new_scale(start + std::clamp(std::max(t0, t1), 0., 1.) * delta);
                }
                if (roof.a == roof.b) continue;
                const Polyline road(roof.a, roof.b);
                const double direct = total_length(intersection_pl(road, seat));
                // Count off-center but well-seated roads on a flattened
                // roof at reduced weight. Tangency is not a contact.
                const double partial = roof_face <= 0. ? 0. :
                    total_length(intersection_pl(road, coverage(cap, 0.65 * (tip_face + roof_face))));
                bearing += unscale<double>(direct + 0.5 * std::max(0., partial - direct));
            }
        };
        for (const auto *region : model.regions()) {
            for_each_extrusion_path(walls(*region), consider);
            for_each_extrusion_path(region->fills, consider);
        }
    }
    return bearing;
}

// A brush outline has a branched medial axis even when the user drew a
// straight line. Its small side branches describe the brush edges, not
// additional fins. Trace one connected spine without inventing segments.
Polyline fin_spine(const ExPolygon &ribbon, double nozzle)
{
    Polylines skeleton;
    Geometry::MedialAxis(scale_(0.35 * nozzle), get_extents(ribbon).size().cast<double>().norm(), ribbon).build(&skeleton);
    std::map<Point, size_t> ids;
    Points vertices;
    std::vector<std::vector<size_t>> edges;
    const auto vertex = [&](const Point &p) {
        auto [it, fresh] = ids.emplace(p, vertices.size());
        if (fresh) { vertices.push_back(p); edges.emplace_back(); }
        return it->second;
    };
    for (const auto &part : skeleton) {
        if (part.points.empty()) continue;
        size_t a = vertex(part.first_point());
        for (size_t i = 1; i < part.points.size(); ++i) {
            const size_t b = vertex(part.points[i]);
            if (a != b && std::find(edges[a].begin(), edges[a].end(), b) == edges[a].end()) {
                edges[a].push_back(b);
                edges[b].push_back(a);
            }
            a = b;
        }
    }
    // A closed brush stroke has a hole. Strip skeleton leaves to retain
    // its circuit if it has one; an arbitrary diameter would cut it in half.
    if (ribbon.holes.size() == 1) {
        std::vector<size_t> degree;
        std::queue<size_t> leaves;
        for (const auto &neighbors : edges) {
            if (neighbors.size() == 1) leaves.push(degree.size());
            degree.push_back(neighbors.size());
        }
        while (!leaves.empty()) {
            size_t a = leaves.front();
            leaves.pop();
            degree[a] = 0;
            for (size_t b : edges[a]) if (degree[b] && --degree[b] == 1) leaves.push(b);
        }
        const auto first = std::find(degree.begin(), degree.end(), 2);
        if (first != degree.end() && *std::max_element(degree.begin(), degree.end()) == 2) {
            size_t start = size_t(first - degree.begin()), a = start, prev = vertices.size();
            Polyline loop;
            do {
                loop.points.push_back(vertices[a]);
                const auto next = std::find_if(edges[a].begin(), edges[a].end(),
                    [&](size_t b) { return b != prev && degree[b] == 2; });
                if (next == edges[a].end()) break;
                prev = a;
                a = *next;
            } while (a != start && loop.points.size() <= vertices.size());
            if (a == start && loop.points.size() >= 3) {
                loop.points.push_back(vertices[start]);
                return loop;
            }
        }
    }
    // Two weighted graph sweeps recover the diameter of each tree. If
    // minimum-width clipping left several components, never jump the gap.
    std::vector<bool> seen(vertices.size(), false);
    std::vector<size_t> parent(vertices.size()), visited;
    std::vector<double> distance(vertices.size(), std::numeric_limits<double>::infinity());
    const auto farthest = [&](size_t start) {
        for (size_t a : visited) distance[a] = std::numeric_limits<double>::infinity();
        visited.clear();
        using Item = std::pair<double, size_t>;
        std::priority_queue<Item, std::vector<Item>, std::greater<Item>> pending;
        pending.emplace(0., start);
        distance[start] = 0.;
        size_t last = start;
        while (!pending.empty()) {
            const auto [d, a] = pending.top();
            pending.pop();
            if (d != distance[a]) continue;
            seen[a] = true;
            visited.push_back(a);
            last = a;
            for (size_t b : edges[a]) {
                const double next = d + (vertices[a] - vertices[b]).cast<double>().norm();
                if (next >= distance[b]) continue;
                parent[b] = a;
                distance[b] = next;
                pending.emplace(next, b);
            }
        }
        return last;
    };
    Polyline best;
    double longest = 0.;
    for (size_t i = 0; i < vertices.size(); ++i) {
        if (seen[i]) continue;
        size_t start = farthest(i), end = farthest(start);
        if (distance[end] <= longest) continue;
        longest = distance[end];
        best.points.clear();
        for (; end != start; end = parent[end]) best.points.push_back(vertices[end]);
        best.points.push_back(vertices[start]);
    }
    return best;
}

// Painted underside strokes are projected as ribbons, not sampled as
// radial ribs. Skeletonize each ribbon in XY, then shorten the same
// bed-anchored paths as successive layers approach the part.
// Work in distances along one original rail. Clipper may reverse or split
// a line, but two adjacent ranges must resolve to the very same XY point.
struct FinSpan {
    double lo, hi;
    double length() const { return hi - lo; }
    FinSpan overlap(FinSpan b) const { return {std::max(lo, b.lo), std::min(hi, b.hi)}; }
};
using FinSpans = std::vector<FinSpan>;

void join_spans(FinSpans &spans)
{
    std::sort(spans.begin(), spans.end(), [](const FinSpan &a, const FinSpan &b) { return a.lo < b.lo; });
    size_t used = 0;
    for (const FinSpan s : spans) {
        if (used && spans[used - 1].hi + SCALED_EPSILON >= s.lo)
            spans[used - 1].hi = std::max(spans[used - 1].hi, s.hi);
        else
            spans[used++] = s;
    }
    spans.resize(used);
}

FinSpans uncovered_spans(FinSpan span, const FinSpans &covered)
{
    FinSpans gaps;
    for (const FinSpan c : covered) {
        if (c.hi <= span.lo) continue;
        if (c.lo >= span.hi) break;
        if (c.lo > span.lo + SCALED_EPSILON) gaps.push_back({span.lo, c.lo});
        span.lo = c.hi;
    }
    if (span.hi > span.lo + SCALED_EPSILON) gaps.push_back(span);
    return gaps;
}

struct FinRail {
    Polyline path;
    double bead;
    std::vector<double> distance{0.};

    FinRail(const Polyline &line, double width) : path(line), bead(width)
    {
        for (const Line &segment : path.lines()) distance.push_back(distance.back() + segment.length());
    }

    double along(const Point &p) const
    {
        const auto [i, foot] = foot_pt(path.points, p);
        return distance[i] + (foot - path.points[i]).cast<double>().norm();
    }

    FinSpans ranges(const Polylines &lines) const
    {
        FinSpans result;
        for (const Polyline &p : lines) {
            double a = along(p.first_point()), b = along(p.last_point());
            if (a > b) std::swap(a, b);
            if (b > a + SCALED_EPSILON) result.push_back({a, b});
        }
        join_spans(result);
        return result;
    }

    Polyline segment(FinSpan span) const
    {
        Polyline result = path;
        result.clip_end(distance.back() - span.hi);
        result.clip_start(span.lo);
        return result;
    }
};

FinPlacement emit_underside_rails(PrintObject &object, Polylines wall, double nozzle, double *projected_return)
{
    const auto &cfg = object.config();
    const double width = cfg.support_fin_thickness.value, tab = cfg.support_fin_tab_width.value;
    const double gap = cfg.support_fin_gap.value, bridge_gap = std::min(gap, cfg.support_fin_bridge_gap.value);
    const double contact_height = cfg.support_fin_bridge_height.value;
    const double interval = scale_(cfg.support_fin_spacing.value);
    const double patch_length = std::min(scale_(cfg.support_fin_bridge_length.value), 0.6 * interval);
    const double min_length = scale_(nozzle);
    const auto &layers = object.layers();
    if (layers.empty()) return FinPlacement::NoContact;
    const auto lowered = lowered_model_beads(object, wall, width, nozzle);
    const auto clip_at_ceiling = [&](Polylines &paths, size_t &index, size_t &lowered_index,
                                     double top, double separation, double bead, double lowered_width) {
        const double ceiling = top + separation - EPSILON;
        while (!paths.empty() && index < layers.size() && layers[index]->print_z - layers[index]->height < ceiling) {
            if (!layers[index]->lslices.empty())
                paths = diff_pl(paths, offset(layers[index]->lslices, scaled<float>(0.5 * bead + 0.002)));
            ++index;
        }
        if (paths.empty() || lowered_index == lowered.size() || lowered[lowered_index].bottom_z >= ceiling) return;
        Linesf segments;
        for (const Polyline &line : paths)
            for (size_t i = 1; i < line.size(); ++i)
                segments.emplace_back(unscale(line.points[i - 1]), unscale(line.points[i]));
        const AABBTreeLines::LinesDistancer<Linef> target(std::move(segments));
        Polygons blocked;
        while (lowered_index < lowered.size() && lowered[lowered_index].bottom_z < ceiling) {
            const auto &path = lowered[lowered_index++];
            // The padded bead fits in this disk. Keep exact clipping for
            // everything within reach, including an epsilon for rounding.
            const Linef segment(unscale(path.a), unscale(path.b));
            const double clearance_width = path.width + lowered_width + 0.004;
            const double reach = 0.5 * (segment.length() + clearance_width) + EPSILON;
            if (target.distance_from_lines<false>(0.5 * (segment.a + segment.b)) > reach) continue;
            // A zero-XY-contoured segment still occupies a bead-sized disk.
            Polyline centerline(path.a, path.b);
            if (centerline.first_point() == centerline.last_point())
                centerline.points.back().x() += 1;
            append(blocked, coverage(centerline, clearance_width));
        }
        // Keep Clipper's path order even if all the new beads were distant.
        paths = diff_pl(paths, union_(blocked));
    };
    const auto body_gap = [&](const Layer &layer) {
        return std::max(gap, bridge_gap + std::max(contact_height, bridge_gap < gap - EPSILON ? layer.height : 0.));
    };
    // Existing support, including that of an adjacent instance, is a
    // permanent cut. Never grow a new branch above it.
    const auto obstruction = [&](const Layer &layer) {
        ExPolygons blocked;
        if (!projected_return) {
            for (const auto &instance : object.instances())
                for (const PrintObject *other : object.print()->objects())
                    for (const auto &other_instance : other->instances())
                        for (const SupportLayer *support : other->support_layers()) {
                            if (support->print_z <= layer.print_z - layer.height + EPSILON ||
                                support->print_z - support->height >= layer.print_z - EPSILON ||
                                support->support_islands.empty()) continue;
                            ExPolygons local = support->support_islands;
                            for (ExPolygon &island : local) island.translate(other_instance.shift - instance.shift);
                            append(blocked, std::move(local));
                        }
        }
        return blocked;
    };
    size_t bed_index = 0, bed_lowered = 0;
    const Layer &bed = *layers.front();
    clip_at_ceiling(wall, bed_index, bed_lowered, bed.print_z, body_gap(bed), width, width);
    const auto occupied = obstruction(bed);
    if (!occupied.empty()) wall = diff_pl(wall, offset(occupied, scaled<float>(0.5 * width + 0.002)));
    if (wall.empty()) return FinPlacement::Obstructed;
    const Polyline &foot = *std::max_element(wall.begin(), wall.end(),
        [](const Polyline &a, const Polyline &b) { return a.length() < b.length(); });
    if (foot.length() < min_length) return FinPlacement::NoContact;

    struct Course {
        FinSpans body, reach, extensions, contacts;
    };
    struct Plan {
        FinRail rail;
        std::vector<Course> courses;
    };
    std::vector<Plan> plans;
    for_each_fin_rail(foot, width, bed.height, nozzle, [&](const Polyline &rail, double bead) {
        plans.push_back({FinRail(rail, bead), {}});
    });
    FinRoofWalls roof_walls;
    const double min_tip = scale_(1.5 * nozzle);
    const double target = std::max(min_tip, patch_length - scale_(tab));
    const double span = foot.length();
    const size_t count = std::max<size_t>(1, size_t(std::ceil(span / interval)));
    const double start = 0.5 * (span - (count - 1) * interval);
    struct Tread {
        size_t li;
        FinSpan edge;
        FinSpan clear;
    };
    struct Patch {
        Plan *plan = nullptr;
        std::vector<Tread> steps;
        double score = -1.;
    };
    std::vector<Patch> selected(count);
    size_t stored = 0;
    for (auto &plan : plans) {
        auto &courses = plan.courses;
        const FinRail &rail = plan.rail;
        Polylines body{rail.path}, reach{rail.path};
        size_t wall_index = 0, wall_lowered = 0, tip_index = 0, tip_lowered = 0;
        const double body_width = std::max(rail.bead, tab);
        const double length = rail.distance.back();
        courses.push_back({{{0., length}}, {{0., length}}, {}, {}});
        for (size_t li = 1; li < layers.size() && !reach.empty(); ++li) {
            if (object.print()->canceled()) throw CanceledException();
            const Layer &layer = *layers[li];
            clip_at_ceiling(body, wall_index, wall_lowered, layer.print_z, body_gap(layer), body_width, body_width);
            // A lower-than-nominal bead is a keep-out, not a stair tread.
            // Never fill a cut in the wider wall with a thinner extension.
            clip_at_ceiling(reach, tip_index, tip_lowered, layer.print_z, bridge_gap, tab, body_width);
            const auto blocked = obstruction(layer);
            if (!blocked.empty()) {
                const auto keepout = offset(blocked, scaled<float>(0.5 * body_width + 0.002));
                body = diff_pl(body, keepout);
                reach = diff_pl(reach, keepout);
            }
            for (const auto &p : body) stored += p.size();
            for (const auto &p : reach) stored += p.size();
            if (stored > 1'000'000) return FinPlacement::Obstructed;
            courses.push_back({rail.ranges(body), rail.ranges(reach), {}, {}});
        }

        // Each element of the rail has a highest printable layer. Where
        // the next layer recedes, the difference is one stair tread. Use
        // the *whole* tread, not a fixed-pitch sample that can skip it.
        std::vector<Tread> treads;
        for (size_t li = 1; li + 1 < courses.size(); ++li) {
            if (object.print()->canceled()) throw CanceledException();
            const Layer &layer = *layers[li];
            for (FinSpan free : courses[li].reach) {
                if (free.length() < min_tip) continue;
                for (FinSpan edge : uncovered_spans(free, courses[li + 1].reach)) {
                    if (edge.length() < scale_(0.02)) continue;
                    const double floor = layer.print_z - body_gap(layer) + bridge_gap;
                    size_t foot_layer = li - 1;
                    while (foot_layer > 0 && layers[foot_layer]->print_z > floor + EPSILON) --foot_layer;
                    if (foot_layer > 0) --foot_layer;
                    for (FinSpan root : courses[foot_layer].body) {
                        const FinSpan supported = free.overlap(root);
                        const FinSpan flat = edge.overlap(supported);
                        if (supported.length() < min_tip || flat.length() < scale_(0.02)) continue;
                        if (projected_return) {
                            // Without the final roof paths a perimeter can still
                            // land on the edge of the tip. Bound the whole tread.
                            *projected_return = std::max(*projected_return, layers[li + 1]->print_z);
                            continue;
                        }
                        // Another support or a lowered path may cut the rail
                        // well below the painted roof. That is not a seat.
                        if (bridge_gap > EPSILON) {
                            bool roof = false;
                            const double ceiling = layers[li + 1]->print_z + bridge_gap;
                            for (size_t i = li + 1; i < layers.size() && layers[i]->print_z - layers[i]->height < ceiling - EPSILON; ++i)
                                if (!intersection_pl(Polylines{rail.segment(flat)}, layers[i]->lslices).empty()) {
                                    roof = true;
                                    break;
                                }
                            if (!roof) continue;
                        }
                        treads.push_back({li, flat, supported});
                    }
                }
            }
        }
        if (projected_return) continue;
        std::sort(treads.begin(), treads.end(), [](const Tread &a, const Tread &b) { return a.edge.lo < b.edge.lo; });
        const bool single = patch_length <= scale_(tab);
        const auto tip_span = [&](FinSpan seat, FinSpan clear) {
            const double size = std::max(seat.length(), min_tip);
            const double a = std::clamp((seat.lo + seat.hi - size) * 0.5, clear.lo, std::max(clear.lo, clear.hi - size));
            return FinSpan{a, a + size};
        };
        for (size_t slot = 0; slot < count; ++slot) {
            if (object.print()->canceled()) throw CanceledException();
            const double middle = (start + slot * interval) * length / span;
            // Reserve a break between neighbouring patches, even when a
            // better contact lies near the edge of a pitch window.
            const FinSpan window{std::max(0., middle - 0.45 * interval), std::min(length, middle + 0.45 * interval)};
            if (window.length() < min_tip) continue;
            std::vector<Tread> run;
            const auto consider = [&]() {
                if (run.empty()) return;
                const double size = std::min(target, run.back().edge.hi - run.front().edge.lo);
                const double first = run.front().edge.lo, last = run.back().edge.hi;
                const double desired = middle - 0.5 * size;
                double a = std::clamp(desired, first, std::max(first, last - size));
                // End the patch at a real shoulder. Truncating the uphill
                // tread instead leaves a gap at the next step. Flat roofs
                // have no shoulder and keep the centred placement.
                double best = std::numeric_limits<double>::infinity();
                for (const Tread &step : run) {
                    const bool uphill = step.edge.hi + SCALED_EPSILON < step.clear.hi;
                    const bool downhill = step.edge.lo > step.clear.lo + SCALED_EPSILON;
                    if (uphill == downhill) continue;
                    const double aligned = uphill ? step.edge.hi - size : step.edge.lo;
                    if (aligned >= first - SCALED_EPSILON && aligned + size <= last + SCALED_EPSILON &&
                        std::abs(aligned - desired) < best) {
                        best = std::abs(aligned - desired);
                        a = aligned;
                    }
                }
                const double score = std::min(1., size / target) - 0.25 * std::abs(a + 0.5 * size - middle) / interval;
                if (score <= selected[slot].score) return;
                Patch candidate{&plan, {}, score};
                for (const Tread &step : run) {
                    FinSpan seat = step.edge.overlap({a, a + size});
                    if (seat.length() < scale_(0.02)) continue;
                    // Spend the minimum bead length on the actual tread
                    // first, before expanding into the backing wall.
                    if (step.edge.hi < step.clear.hi - SCALED_EPSILON)
                        seat.lo = std::max(step.edge.lo, std::min(seat.lo, seat.hi - min_tip));
                    else if (step.edge.lo > step.clear.lo + SCALED_EPSILON)
                        seat.hi = std::min(step.edge.hi, std::max(seat.hi, seat.lo + min_tip));
                    const FinSpan tip = tip_span(seat, step.clear);
                    if (bridge_gap <= EPSILON && fin_roof_bearing(rail.segment(tip), object, step.li, tab, roof_walls)
                        < 0.25 * nozzle) return;
                    candidate.steps.push_back({step.li, tip, step.clear});
                }
                if (!candidate.steps.empty()) selected[slot] = std::move(candidate);
            };
            for (Tread step : treads) {
                if (step.edge.lo >= window.hi) break;
                // A pitch boundary is not a physical shoulder. Do not
                // strand the end of a sloping tread inside the window.
                if ((step.edge.hi > window.hi && step.clear.hi > step.edge.hi + SCALED_EPSILON) ||
                    (step.edge.lo < window.lo && step.clear.lo < step.edge.lo - SCALED_EPSILON))
                    continue;
                step.edge = step.edge.overlap(window);
                step.clear = step.clear.overlap(window);
                if (step.edge.length() < scale_(0.02) || step.clear.length() < min_tip) continue;
                if (!run.empty() && (single || step.edge.lo - run.back().edge.hi > SCALED_EPSILON ||
                                     step.li > run.back().li + 1 || run.back().li > step.li + 1)) {
                    consider();
                    run.clear();
                }
                const FinSpan probe = tip_span(step.edge, step.clear);
                if (bridge_gap <= EPSILON && fin_roof_bearing(rail.segment(probe), object, step.li, tab, roof_walls)
                    < 0.25 * nozzle) continue;
                run.push_back(step);
            }
            consider();
        }
    }
    if (projected_return) return *projected_return > 0. ? FinPlacement::Placed : FinPlacement::NoContact;
    size_t top = 0;
    for (const Patch &patch : selected)
        for (const Tread &step : patch.steps) {
            patch.plan->courses[step.li].contacts.push_back(step.edge);
            top = std::max(top, step.li);
        }
    if (!top) return FinPlacement::NoContact;

    // Build the support down from the selected contacts. Each added span is
    // backed by the same rail on the layer below. Fill the run back to the
    // body only through the next layer's clearance, never through another
    // tread (which would create an unrequested contact).
    for (Plan &plan : plans) {
        auto &courses = plan.courses;
        FinSpans carry;
        for (size_t li = std::min(top, courses.size() - 1); li > 0; --li) {
            Course &course = courses[li];
            auto &additions = course.extensions;
            additions = std::move(carry);
            append(additions, course.contacts);
            if (additions.empty()) continue;
            join_spans(additions);
            if (li + 1 < courses.size()) {
                for (FinSpan &s : additions)
                    for (const FinSpan free : courses[li + 1].reach) {
                        if (s.overlap(free).length() < -SCALED_EPSILON) continue;
                        for (const FinSpan body : course.body) {
                            if (body.hi <= s.lo && body.hi >= free.lo) s.lo = body.hi;
                            if (body.lo >= s.hi && body.lo <= free.hi) {
                                s.hi = body.lo;
                                break;
                            }
                        }
                    }
            }
            join_spans(additions);
            carry.clear();
            for (const FinSpan s : additions)
                append(carry, uncovered_spans(s, course.body));
            additions = carry;
        }
    }

    for (size_t li = 0; li <= top; ++li) {
        auto paths = std::make_unique<FinPaths>(), tips = std::make_unique<FinPaths>();
        Polygons deposited, tip_area;
        for (const Plan &plan : plans) {
            if (li >= plan.courses.size()) continue;
            const Course &course = plan.courses[li];
            FinSpans runs = course.body;
            append(runs, course.extensions);
            join_spans(runs);
            for (const FinSpan run : runs) {
                if (run.length() < min_length) continue;
                // Keep the contact on the continuous rail. Its geometry
                // determines direction, never a separate extrusion role.
                const auto tip = std::find_if(course.contacts.begin(), course.contacts.end(),
                    [&](FinSpan tip) { return run.overlap(tip).length() > SCALED_EPSILON; });
                const bool contact = tip != course.contacts.end();
                // Start on the seated part of the rail, not on the exposed tip.
                const bool reverse = contact && tip->lo - run.lo < run.hi - tip->hi;
                const double h = layers[li]->height;
                auto &group = contact ? tips : paths;
                auto &area = contact ? tip_area : deposited;
                const double bead = plan.rail.bead;
                const auto &rail = plan.rail;
                if (course.extensions.empty() || std::abs(tab - bead) < 0.005) {
                    Polyline line = rail.segment(run);
                    if (reverse) line.reverse();
                    append_fin_line(*group, area, line, bead, h, nozzle);
                    continue;
                }
                // One uninterrupted extrusion even if the neck is narrower
                // than the wall. Change the flow at the shoulder, not XY.
                auto road = std::make_unique<ExtrusionMultiPath>();
                const auto add = [&](FinSpan s, double w) {
                    if (s.length() < SCALED_EPSILON) return;
                    Polyline p = rail.segment(s);
                    if (!road->paths.empty()) p.points.front() = road->last_point();
                    const Flow flow{float(w), float(h), float(nozzle)};
                    road->paths.emplace_back(erSupportMaterial, flow.mm3_per_mm(), float(w), float(h));
                    road->paths.back().polyline = Polyline3(p);
                    append(area, coverage(p, w));
                };
                double pos = run.lo;
                for (const FinSpan s : course.extensions) {
                    const FinSpan neck = run.overlap(s);
                    if (neck.length() <= SCALED_EPSILON) continue;
                    add({pos, neck.lo}, bead);
                    add(neck, tab);
                    pos = neck.hi;
                }
                add({pos, run.hi}, bead);
                if (reverse) road->reverse();
                if (!road->empty()) group->entities.push_back(road.release());
            }
        }
        // Both rails use the same direction for measuring the contact pitch.
        // Turn back along the adjacent rail instead of travelling the length
        // of the fin between passes. Preserve the contact's print direction.
        if (plans.size() == 2 && !paths->empty() && paths->entities.size() + tips->entities.size() == 2) {
            auto *turn = paths->entities.back();
            const auto *other = tips->empty() ? paths->entities.front() : tips->entities.front();
            if (turn->first_point().distance_to(other->first_point()) < turn->last_point().distance_to(other->first_point()))
                turn->reverse();
        }
        append_fin_layer(object, li, std::move(paths), std::move(deposited));
        append_fin_layer(object, li, std::move(tips), std::move(tip_area), true);
    }
    relink(object);
    return FinPlacement::Placed;
}

std::optional<FinPlacement> generate_underside_fin(PrintObject &object,
    const std::vector<PaintedFinTriangle> &paint, double nozzle, double *projected_return = nullptr)
{
    Polygons shadow;
    for (const auto &triangle : paint) {
        if (triangle.normal_z > -0.35) continue;
        Polygon p;
        for (const auto &v : triangle.points)
            p.points.emplace_back(Point::new_scale(Vec2d(v.head<2>())));
        if (std::abs(p.area()) <= 1.) continue;
        p.make_counter_clockwise();
        shadow.emplace_back(std::move(p));
    }
    if (shadow.empty()) return std::nullopt;
    const auto &cfg = object.config();
    const double width = cfg.support_fin_thickness.value;
    Polylines wall;
    FinNeighbours neighbours;
    const ExPolygons paint_mask = union_ex(shadow);
    for (const ExPolygon &ribbon : expolygons_simplify(paint_mask, scale_(0.05))) {
        if (object.print()->canceled()) throw CanceledException();
        Polyline path = fin_spine(ribbon, nozzle);
        if (path.size() < 2) continue;
        path.simplify(scale_(0.04));
        if (path.length() < scale_(std::max(2., 3. * width))) continue;
        if (!placement_clear(object, coverage(path, width), neighbours, false)) continue;
        // One connected 3D mark may have more than one valid downward
        // projection; retain its longest usable run, not independent fins.
        if (wall.empty()) wall.emplace_back(std::move(path));
        else if (path.length() > wall.front().length()) wall.front() = std::move(path);
    }
    if (wall.empty()) return FinPlacement::NoContact;
    const FinPlacement result = emit_underside_rails(object, wall, nozzle, projected_return);
    if (result != FinPlacement::NoContact || projected_return || width >= 2. * nozzle ||
        cfg.support_fin_bridge_gap.value > EPSILON ||
        !std::all_of(paint.begin(), paint.end(), [](const auto &face) { return face.normal_z < -0.9999; }))
        return result;

    // A single bead can lie exactly between two parallel bridge roads.
    // Move its entire spine within the painted strip, not just the tips.
    // Each trial repeats the bed, neighbour, lowered-bead and roof checks.
    const auto &spine = wall.front();
    const Vec2d axis = unscale(spine.last_point()) - unscale(spine.first_point());
    if (axis.norm() < nozzle) return result;
    const Vec2d offset = Vec2d(-axis.y(), axis.x()).normalized() * (0.4 * nozzle);
    for (double sign : {1., -1.}) {
        Polyline trial = spine;
        trial.translate(Point::new_scale(offset * sign));
        if (!diff_pl(Polylines{trial}, paint_mask).empty() || !placement_clear(object, coverage(trial, width), neighbours, false))
            continue;
        if (emit_underside_rails(object, {trial}, nozzle, nullptr) == FinPlacement::Placed)
            return FinPlacement::Placed;
    }
    return result;
}

FinPlacement generate_patch(PrintObject &object, const FinPatch &paint, double nozzle, bool check_wall_contact)
{
    const auto &config = object.config();
    BoundingBox bounds;
    for (const Layer *layer : object.layers())
        if (!layer->lslices.empty()) bounds.merge(get_extents(layer->lslices));
    if (!bounds.defined) return FinPlacement::NoContact;
    const double thickness = config.support_fin_thickness.value, neck = config.support_fin_tab_width.value;
    // Do not turn a previously saved thin fin into two under-width lines.
    const bool two_lines = thickness >= 2. * nozzle;
    if (auto underside = generate_underside_fin(object, paint, nozzle))
        return *underside;
    const DisplacedFinObstacles displaced(object);
    FinNeighbours neighbours;
    // Side fins cannot use a clipped planar outline as proof that a tab
    // reaches a curved shell. Where they share its XY footprint, they may
    // only attach below all curved beads. Underside fins instead check
    // actual lowered beads per level.
    const auto curved_footprint = nonplanar_top_footprint(object);
    double curved_floor = std::numeric_limits<double>::infinity();
    if (curved_footprint)
        for (const Layer *layer : object.layers())
            for (const LayerRegion *region : layer->regions())
                for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                    if (!path.nonplanar_shell) return;
                    for (const Point3 &p : path.polyline.points)
                        curved_floor = std::min(curved_floor, layer->print_z + unscale<double>(p.z()) - path.height);
                });
    std::vector<FinCandidate> candidates = painted_fin_candidates(object, paint);
    if (paint.empty()) for (int side = 0; side < 4; ++side) {
        const int normal_axis = side / 2, tangent_axis = 1 - normal_axis;
        Vec2d normal = Vec2d::Zero();
        normal[normal_axis] = side % 2 ? 1. : -1.;
        const double span = unscale<double>(bounds.max[tangent_axis] - bounds.min[tangent_axis]);
        const size_t count = std::max<size_t>(1, size_t(std::floor(span / config.support_fin_spacing.value)));
        if (count > 128 - candidates.size())
            throw SlicingError(_u8L("Too many stabilizing fins were requested. Increase fin spacing."));
        for (size_t at = 0; at < count; ++at) {
            if (object.print()->canceled()) throw CanceledException();
            Vec2d anchor;
            anchor[normal_axis] = unscale<double>(side % 2 ? bounds.max[normal_axis] : bounds.min[normal_axis]);
            anchor[tangent_axis] = unscale<double>(bounds.min[tangent_axis]) + span * (double(at) + 0.5) / double(count);
            candidates.push_back({anchor, normal});
        }
    }
    size_t generated = 0, candidates_with_tabs = 0, candidates_within_reach = 0;
    size_t matching_paint_layers = 0, touching_slice_layers = 0, touching_wall_layers = 0;
    for (const FinCandidate &candidate : candidates) {
        const Vec2d &anchor = candidate.anchor, &normal = candidate.normal;
        const double separation = config.support_fin_gap.value;
        const double nominal_front = separation + 0.5 * thickness;
        const size_t layer_count = object.layers().size();
        const bool painted = !paint.empty();
        std::vector<double> fronts(layer_count, nominal_front);
        std::vector<double> edges(layer_count, -std::numeric_limits<double>::infinity());
        std::vector<Polyline> tabs(layer_count);
        // Search the full lateral deflection of a painted wall, but only use
        // its outermost slice intersection. Buried/internal marks cannot attach.
        const double reach = painted ? unscale<double>(bounds.size().cast<double>().norm()) + 1. : 2. * nozzle;
        const Polyline probe(Points{Point::new_scale(anchor - normal * reach),
            Point::new_scale(anchor + normal * (painted ? reach : 1.))});
        for (size_t li = 0; li < layer_count; ++li) {
            if (object.print()->canceled()) throw CanceledException();
            const Layer &layer = *object.layers()[li];
            if (!painted && !tab_layer(layer, config)) continue;
            for (const auto &contact : intersection_pl(Polylines{probe}, layer.lslices))
                for (const Point &p : contact.points)
                    edges[li] = std::max(edges[li], (unscale(p) - anchor).dot(normal));
        }
        if (painted) {
            // Where the ray passes beneath an overhang there may be no wall.
            // Carry a neighboring fin position down to the plate. Never let
            // the model-facing edge grow inward faster than half a layer.
            double next_front = nominal_front;
            for (size_t li = layer_count; li-- > 0;) {
                if (std::isfinite(edges[li])) next_front = edges[li] + nominal_front;
                fronts[li] = next_front;
            }
            for (size_t li = 1; li < layer_count; ++li)
                fronts[li] = std::max(fronts[li], fronts[li - 1] - 0.5 * object.layers()[li]->height);
        }
        size_t last = 0;
        bool has_tab = false;
        double painted_band_start = -std::numeric_limits<double>::infinity();
        for (size_t li = 0; li < layer_count; ++li) {
            if (object.print()->canceled()) throw CanceledException();
            const Layer &layer = *object.layers()[li];
            const double bottom = layer.print_z - layer.height;
            if (painted && layer.print_z > painted_band_start + config.support_fin_tab_height.value + EPSILON &&
                bottom < painted_band_start + config.support_fin_tab_spacing.value - EPSILON) continue;
            const double edge = edges[li];
            const double gap = fronts[li] - 0.5 * thickness - edge;
            if (!std::isfinite(edge) || gap < 0. || gap > std::min(1., 2. * nozzle)) continue;
            if (painted && !painted_contact(paint, anchor + normal * edge, normal, neck, layer)) continue;
            ++matching_paint_layers;
            // Only 0.05 mm of the rounded tab end enters the model. The
            // rest of the fin remains separated by the configured gap.
            const Polyline tab(Points{Point::new_scale(anchor + normal * fronts[li]),
                Point::new_scale(anchor + normal * (edge + 0.5 * neck - 0.05))});
            const Polygons tab_area = coverage(tab, neck);
            if (displaced.intersects(tab_area, layer)) continue;
            if (curved_footprint && layer.print_z >= curved_floor - EPSILON &&
                !intersection_ex(tab_area, *curved_footprint).empty()) continue;
            const ExPolygons touch = intersection_ex(tab_area, layer.lslices);
            if (touch.empty()) continue;
            ++touching_slice_layers;
            if (check_wall_contact && !tab_contacts_wall(layer, tab.points.back(), neck)) continue;
            ++touching_wall_layers;
            double contact_area = 0.;
            for (const ExPolygon &polygon : touch) contact_area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
            if (contact_area > neck * 0.1 + 1e-6) continue;
            // Painted bands choose their own first supported layer instead of
            // inheriting the automatic mode's bed-relative periodic phase.
            if (painted && bottom >= painted_band_start + config.support_fin_tab_spacing.value - EPSILON)
                painted_band_start = bottom;
            tabs[li] = tab;
            last = li;
            has_tab = true;
        }
        if (!has_tab) continue;
        ++candidates_with_tabs;
        // Derive reach from the height covered by the paint and maintain a
        // common outside edge, leaving a continuous spine from the bed up.
        const double max_front = *std::max_element(fronts.begin(), fronts.begin() + last + 1);
        const double min_front = *std::min_element(fronts.begin(), fronts.begin() + last + 1);
        const double foot = painted ? std::clamp(0.15 * object.layers()[last]->print_z, 4. * thickness, 8.) :
            config.support_fin_length.value;
        const double outside = max_front + foot;
        if (outside - min_front > 20.) continue;
        ++candidates_within_reach;
        const auto fin_at = [&](size_t li) {
            return Polyline(Points{Point::new_scale(anchor + normal * fronts[li]),
                Point::new_scale(anchor + normal * outside)});
        };
        const auto each_body_line = [&](size_t li, const auto &visit) {
            Polyline line = fin_at(li);
            const double height = object.layers()[li]->height;
            if (!two_lines) {
                visit(line, thickness);
                return;
            }
            const double width = 0.5 * (thickness + height * (1. - PI / 4.));
            const Vec2d tangent(-normal.y(), normal.x());
            const Point offset = Point::new_scale(tangent * (0.5 * (thickness - width)));
            line.translate(offset);
            visit(line, width);
            line.translate(offset * -2.);
            line.reverse();
            visit(line, width);
        };
        // Add the actual paired rail footprints below: a wide rounded
        // single-line end alone does not bound both individual rail ends.
        Polygons occupied = coverage(Polyline(Points{Point::new_scale(anchor + normal * min_front),
            Point::new_scale(anchor + normal * outside)}), thickness);
        // The entire spine must stay clear, not just the tabs. If it passes
        // beneath a shell, finish at the last attachment below the shell.
        if (curved_footprint && object.layers()[last]->print_z >= curved_floor - EPSILON &&
            !intersection_ex(occupied, *curved_footprint).empty()) {
            while (last > 0 && (object.layers()[last]->print_z >= curved_floor - EPSILON || tabs[last].empty()))
                --last;
            if (object.layers()[last]->print_z >= curved_floor - EPSILON || tabs[last].empty()) continue;
        }
        bool body_clear = true;
        for (size_t li = 0; li <= last; ++li) {
            if (object.print()->canceled()) throw CanceledException();
            if (painted || two_lines || !displaced.empty())
                each_body_line(li, [&](const Polyline &line, double width) {
                    Polygons area = coverage(line, width);
                    body_clear &= !displaced.intersects(area, *object.layers()[li]) &&
                        (!(painted || two_lines) || intersection_ex(area, object.layers()[li]->lslices).empty());
                    if (two_lines) append(occupied, std::move(area));
                });
            if (!body_clear) break;
            if (!tabs[li].empty()) append(occupied, coverage(tabs[li], neck));
        }
        if (!body_clear) continue;
        occupied = union_(occupied);
        if ((curved_footprint && object.layers()[last]->print_z >= curved_floor - EPSILON &&
             !intersection_ex(occupied, *curved_footprint).empty()) ||
            !placement_clear(object, occupied, neighbours)) continue;
        for (size_t li = 0; li <= last; ++li) {
            if (object.print()->canceled()) throw CanceledException();
            const Layer &layer = *object.layers()[li];
            auto paths = std::make_unique<FinPaths>();
            Polygons deposited;
            each_body_line(li, [&](const Polyline &line, double width) {
                append_fin_line(*paths, deposited, line, width, layer.height, nozzle);
            });
            append_fin_layer(object, li, std::move(paths), std::move(deposited));
            if (!tabs[li].empty()) {
                auto tips = std::make_unique<FinPaths>();
                Polygons tip_area;
                append_fin_line(*tips, tip_area, tabs[li], neck, layer.height, nozzle);
                append_fin_layer(object, li, std::move(tips), std::move(tip_area), true);
            }
        }
        ++generated;
        if (painted) break; // Other anchors on this mark are alternative placements, not extra ribs.
    }
    BOOST_LOG_TRIVIAL(debug) << "Stabilizing fins for " << object.model_object()->name
        << ": painted triangles=" << paint.size() << ", candidates=" << candidates.size()
        << ", matching paint layers=" << matching_paint_layers << ", touching slices=" << touching_slice_layers
        << ", touching wall paths=" << touching_wall_layers
        << ", with tabs=" << candidates_with_tabs << ", within reach=" << candidates_within_reach
        << ", placed=" << generated;
    if (generated > 0) relink(object);
    return generated > 0 ? FinPlacement::Placed :
        candidates_with_tabs > 0 ? FinPlacement::Obstructed : FinPlacement::NoContact;
}

// Plan the foot after all the fins. An optional extra line must never
// displace a neighbouring painted wall or take the place of a real tab.
void add_fin_base(PrintObject &object, double nozzle)
{
    const double extra = object.config().support_fin_base_width.value;
    if (extra <= EPSILON || object.layers().empty()) return;
    const Layer &bed = *object.layers().front();
    const SupportLayer *support = object.get_support_layer_at_printz(bed.print_z, EPSILON);
    if (!support) return;
    Polygons footprint, blocked;
    double bead = 0.;
    for (const auto *entity : support->support_fills.entities) {
        const auto *fin = dynamic_cast<const FinPaths *>(entity);
        if (!fin) continue;
        if (fin->previous_islands) append(blocked, to_polygons(*fin->previous_islands));
        for_each_extrusion_path(*fin, [&](const ExtrusionPath &path) {
            if (!fin->contact) {
                bead = path.width;
                append(footprint, coverage(path.polyline.to_polyline(), bead));
            } else {
                append(blocked, coverage(path.polyline.to_polyline(), path.width));
            }
        });
    }
    if (footprint.empty() || bead <= bed.height) return;
    const double spacing = Flow::rounded_rectangle_extrusion_spacing(bead, bed.height);
    const int count = int(std::round(extra / spacing));
    if (!count) return;

    const double gap = object.config().support_fin_gap.value;
    for (const auto *layer : object.layers()) {
        if (layer->print_z - layer->height >= bed.print_z + gap - EPSILON) break;
        append(blocked, offset(layer->lslices, scaled<float>(gap)));
    }
    for (const auto &instance : object.instances())
        for (const PrintObject *other : object.print()->objects())
            for (const auto &copy : other->instances())
                for (const auto *level : other->support_layers()) {
                    if (level->print_z - level->height >= bed.print_z - EPSILON) break;
                    if (level == support && &instance == &copy) continue;
                    for (Polygon p : to_polygons(level->support_islands)) {
                        p.translate(copy.shift - instance.shift);
                        blocked.emplace_back(std::move(p));
                    }
                }
    footprint = union_(footprint);
    blocked = offset(union_(blocked), scaled<float>(0.5 * bead + 0.002));
    const DisplacedFinObstacles displaced(object);
    FinNeighbours neighbours;
    auto paths = std::make_unique<FinPaths>();
    Polygons deposited;
    Polygons previous = footprint;
    for (int i = 1; i <= count && !previous.empty(); ++i) {
        if (object.print()->canceled()) throw CanceledException();
        Polylines ring = to_polylines(offset(footprint, scaled<float>(i * spacing - 0.5 * bead), jtRound));
        if (!blocked.empty()) ring = diff_pl(ring, blocked);
        Polygons next;
        for (const Polyline &line : ring) {
            if (line.length() < scale_(2. * bead)) continue;
            const Polygons area = coverage(line, bead);
            if (intersection_ex(area, previous).empty() || displaced.intersects(area, bed) ||
                !placement_clear(object, area, neighbours, false)) continue;
            append_fin_line(*paths, next, line, bead, bed.height, nozzle);
        }
        previous = union_(next);
        append(deposited, std::move(next));
    }
    append_fin_layer(object, 0, std::move(paths), std::move(deposited));
}

FinPlacement generate(PrintObject &object, double &nozzle)
{
    const bool check_wall_contact = validate(object, nozzle);
    const auto patches = painted_fin_patches(object);
    if (patches.empty()) return generate_patch(object, {}, nozzle, check_wall_contact);
    // Keep any independently printable fins; still report paint that did not
    // produce a grounded contact instead of falling back to automatic ribs.
    FinPlacement failure = FinPlacement::NoContact;
    bool any_placed = false, any_missed = false;
    for (const auto &patch : patches) {
        const auto placed = generate_patch(object, patch, nozzle, check_wall_contact);
        if (placed == FinPlacement::Placed) {
            any_placed = true;
            continue;
        }
        // Strict brush subdivision can leave an isolated triangle only a
        // few microns across. It cannot request a separate contact. Ignore
        // it for partial warnings only; a wholly unserved mark still warns.
        if (placed == FinPlacement::NoContact && patch.size() == 1) {
            const auto &p = patch.front().points;
            const double speck = 0.25 * nozzle;
            if ((p[0] - p[1]).norm() < speck && (p[1] - p[2]).norm() < speck && (p[2] - p[0]).norm() < speck)
                continue;
        }
        any_missed = true;
        failure = placed;
    }
    if (!any_placed) return failure;
    return any_missed ? FinPlacement::Partial : FinPlacement::Placed;
}
} // namespace

double projected_fin_return_z(PrintObject &object)
{
    const auto &config = object.config();
    if (config.support_fin_bridge_gap.value > EPSILON || !has_painted_support_fins(*object.model_object()))
        return 0.;
    double nozzle;
    validate(object, nozzle);
    const auto patches = painted_fin_patches(object);
    if (patches.empty() || patches.size() > 8) return 0.;
    double horizon = 0.;
    const auto &params = object.slicing_parameters();
    for (const auto &patch : patches) {
        double projected = 0.;
        if (generate_underside_fin(object, patch, nozzle, &projected) != FinPlacement::Placed) {
            // Wall markings, isolated strokes and unseated probes keep their
            // entire configured height. Never infer that they won't print.
            for (const auto &triangle : patch)
                for (const auto &point : triangle.points)
                    projected = std::max(projected, params.object_print_z_min +
                        point.z() * std::max(1., params.object_shrinkage_compensation_z) +
                        std::max(config.layer_height.value, params.max_layer_height));
        }
        horizon = std::max(horizon, projected);
    }
    return horizon;
}

bool is_support_fin_collection(const ExtrusionEntity &paths)
{
    return dynamic_cast<const FinPaths *>(&paths) != nullptr;
}

bool is_support_fin_contact(const ExtrusionEntity &paths)
{
    const auto *fin = dynamic_cast<const FinPaths *>(&paths);
    return fin && fin->contact;
}

void generate_support_fins(Print &print)
{
    // Paint explicitly requests fins. The process option controls unpainted
    // objects only; geometry is still limited to paint when it exists.
    if (std::none_of(print.objects().begin(), print.objects().end(),
        [](const PrintObject *object) { return wants_fins(*object); })) return;
    bool removed = false;
    for (PrintObject *object : print.objects())
        if (!object->get_shared_object()) removed |= remove_fins(*object);
    if (removed)
        for (PrintObject *object : print.objects())
            if (object->get_shared_object()) object->copy_layers_from_shared_object();
    // A legacy projected course can be emitted out of nominal layer order.
    // Its cross-object transitions were not planned against subsequently
    // added support. A configured mode without such output is not a conflict.
    // The newer curved-shell writer independently checks the combined moves.
    for (const PrintObject *object : print.objects()) {
        bool unresolved = object->cut_segment() != nullptr;
        const auto inspect = [&](const ExtrusionPath &p) {
            unresolved |= !p.nonplanar_shell && (p.nonplanar_surface || p.nonplanar_schedule_owned) &&
                          !p.is_force_no_extrusion() && p.mm3_per_mm > 0.;
        };
        for (const Layer *layer : object->layers()) {
            if (print.canceled()) throw CanceledException();
            if (unresolved) break;
            for (const LayerRegion *region : layer->regions()) {
                for_each_extrusion_path(region->perimeters, inspect);
                for_each_extrusion_path(region->fills, inspect);
            }
        }
        for (const SupportLayer *layer : object->support_layers()) {
            if (unresolved) break;
            for_each_extrusion_path(layer->support_fills, inspect);
        }
        if (unresolved) {
            print.active_step_add_warning(PrintStateBase::WarningLevel::NON_CRITICAL,
                _u8L("Stabilizing fins were omitted because clearance for a tilted or separately scheduled path could not be verified. Ordinary supports are unchanged."));
            return;
        }
    }
    std::vector<std::pair<PrintObject *, double>> bases;
    for (PrintObject *object : print.objects()) {
        if (print.canceled()) throw CanceledException();
        if (!wants_fins(*object)) continue;
        double nozzle = 0.;
        const FinPlacement placement = generate(*object, nozzle);
        if (placement == FinPlacement::Placed || placement == FinPlacement::Partial)
            bases.emplace_back(object, nozzle);
        if (placement == FinPlacement::Partial)
            print.active_step_add_warning(PrintStateBase::WarningLevel::NON_CRITICAL,
                _u8L("Some painted fins could not reach both the bed and the model. Other painted fins were generated."));
        else if (placement != FinPlacement::Placed)
            print.active_step_add_warning(PrintStateBase::WarningLevel::NON_CRITICAL,
                has_painted_support_fins(*object->model_object())
                    ? (placement == FinPlacement::NoContact
                        ? _u8L("No stabilizing fins could attach to the painted areas. Paint a continuous strip below the overhang or a wider patch on an outside wall.")
                        : _u8L("No stabilizing fins could reach the painted areas from the bed. Check for obstructions from the model, other supports, or the printable bed boundary."))
                    : _u8L("No stabilizing fins could be placed. Check fin and tab spacing, model clearance, existing supports and the printable bed boundary."));
    }
    for (const auto &[object, nozzle] : bases)
        add_fin_base(*object, nozzle);
}
} // namespace Slic3r
