#include "DeckDensity.hpp"

#include "../BoundingBox.hpp"
#include "../ClipperUtils.hpp"
#include "../ExPolygon.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Flow.hpp"
#include "../Layer.hpp"
#include "../Point.hpp"
#include "../Polygon.hpp"
#include "../Polyline.hpp"
#include "../Print.hpp"
#include "../PrintBase.hpp"
#include "../PrintConfig.hpp"
#include "../Surface.hpp"
#include "../SurfaceCollection.hpp"
#include "../libslic3r.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace Slic3r {
namespace {

constexpr size_t ramp_courses = 3;
constexpr size_t max_starts = 128;

// Intersect all the scanlines at once, then match the occupied intervals
// below to the empty intervals above by (row, x). Never join through a wall,
// even if the lower layer has a line running right across it.
struct Interval {
    coord_t y, left, right;
};

std::vector<Interval> intervals(const Polylines &rows, const ExPolygons &mask)
{
    std::vector<Interval> result;
    for (const Polyline &line : intersection_pl(rows, mask)) {
        const Point &a = line.first_point(), &b = line.last_point();
        result.push_back({a.y(), std::min(a.x(), b.x()), std::max(a.x(), b.x())});
    }
    std::sort(result.begin(), result.end(), [](const Interval &a, const Interval &b) {
        return std::tie(a.y, a.left) < std::tie(b.y, b.left);
    });
    return result;
}

Polylines supported_lines(ExPolygons available, ExPolygons seats, ExPolygons loads, coord_t width, double angle)
{
    expolygons_rotate(available, -angle);
    expolygons_rotate(seats, -angle);
    expolygons_rotate(loads, -angle);
    const BoundingBox box = get_extents(available);
    const coord_t pitch = width + width / 2;
    if (box.size().y() > 1024. * pitch)
        return {};
    // A curved lattice can leave only a few narrow seats between the
    // courses. Probe their centers as well as the regular raster.
    std::vector<coord_t> probes;
    if (seats.size() < 1024)
        for (const ExPolygon &seat : seats)
            probes.push_back(get_extents(seat).center().y());
    for (coord_t y = box.min.y() + pitch / 2; y < box.max.y(); y += pitch)
        probes.push_back(y);
    std::sort(probes.begin(), probes.end());
    Polylines rows;
    for (coord_t y : probes)
        if (rows.empty() || y - rows.back().first_point().y() >= width / 8)
            rows.emplace_back(Point(box.min.x(), y), Point(box.max.x(), y));

    Polylines lines;
    const auto bearings = intervals(rows, seats);
    const auto above = intervals(rows, loads);
    auto seat = bearings.begin();
    auto load = above.begin();
    coord_t last_y = 0, last_end = 0;
    for (const Interval &space : intervals(rows, available)) {
        if (!lines.empty() && space.y != last_y && space.y - last_y < pitch)
            continue;
        while (seat != bearings.end() && (seat->y < space.y || (seat->y == space.y && seat->right <= space.left)))
            ++seat;
        coord_t start = space.left, end = start;
        const auto emit = [&] {
            if (end - start < 4 * width || (!lines.empty() && space.y == last_y && start - last_end < pitch))
                return;
            // Don't pay for a travel and two pressure transients to print a
            // line that carries none of the next course.
            while (load != above.end() && (load->y < space.y || (load->y == space.y && load->right <= start)))
                ++load;
            for (auto it = load; it != above.end() && it->y == space.y && it->left < end; ++it) {
                if (std::min(end, it->right) - std::max(start, it->left) < width / 3)
                    continue;
                lines.emplace_back(Point(start, space.y).rotated(angle), Point(end, space.y).rotated(angle));
                last_y = space.y;
                last_end = end;
                break;
            }
        };
        for (; seat != bearings.end() && seat->y == space.y && seat->left < space.right; ++seat) {
            // Require a runway at both ends, since the travel planner may
            // reverse a road. A tangency or a single supported tip won't do.
            const coord_t left = std::max(space.left, seat->left);
            const coord_t right = std::min(space.right, seat->right);
            if (right - left < width / 2)
                continue;
            if (end == start || left - end > 10 * width) {
                emit();
                start = left;
            }
            end = right;
        }
        emit();
    }
    return lines;
}

// Work with the generated paths, not a prediction based on nominal pattern
// spacing. Leave room for the later path simplifier and for rounded end caps.
void reinforce(PrintObject &object, size_t layer_idx, size_t region_idx, size_t combined,
               size_t depth, const ExPolygons &projection)
{
    Layer &layer = *object.layers()[layer_idx];
    LayerRegion &region = *layer.regions()[region_idx];
    const Layer &below = *object.layers()[layer_idx - combined];
    const Flow flow = region.flow(frInfill, layer.print_z - below.print_z);
    const coord_t width = flow.scaled_width();
    if (width <= 0 || flow.height() > flow.width() || count_points(projection) > 8192)
        return;
    const ExPolygons interior = shrink_ex(projection, float(1.5 * width));
    if (interior.empty())
        return;

    const PrintConfig &print = object.print()->config();
    const double tolerance = scale_(std::max(print.resolution.value, SPARSE_INFILL_RESOLUTION) + .005);
    const BoundingBox box = get_extents(interior).inflated(width + tolerance);
    size_t points = 0;
    constexpr size_t max_points = 24000;
    Polygons obstacles, contacts, carrying;
    Polylines native;
    const PrintRegion &lower_region = below.regions()[region_idx]->region();
    const unsigned tool = region.region().extruder(frInfill);
    enum class Use { Obstacle, Current, Bearing, Load };
    const auto collect = [&](const ExtrusionPath &path, Use use) {
        if (points > max_points || path.is_force_no_extrusion() || path.mm3_per_mm <= 0. || path.polyline.size() < 2)
            return;
        const bool planar = !path.shrinkage_compensation && !path.nonplanar_infill && !path.z_contoured &&
                            !path.nonplanar_surface && !path.nonplanar_shell && !path.nonplanar_schedule_owned &&
                            !path.contour_z_generated && path.np_flow.empty() && !dynamic_cast<const ExtrusionPathSloped *>(&path);
        const bool sparse = planar && path.role() == erInternalInfill;
        if (use == Use::Load && !planar)
            return;
        if (use == Use::Bearing) {
            // Thin decks may have only one sparse course between a solid
            // floor and the bridge. Count its actual floor paths, never a
            // nominally solid area or a strand laid by a different tool.
            const bool solid = planar && path.role() == erSolidInfill;
            if ((!sparse && !solid) || lower_region.extruder(solid ? frSolidInfill : frInfill) != tool)
                return;
        }
        const double radius = scale_(.5 * path.width);
        Polyline line = path.polyline.to_polyline();
        if (!box.inflated(radius).overlap(get_extents(line)))
            return;
        points += line.size();
        if (points > max_points)
            return;
        if (use == Use::Bearing || use == Use::Load) {
            if (radius > tolerance)
                polygons_append(use == Use::Load ? carrying : contacts,
                                offset(line, float(radius - tolerance), jtRound, scale_(.01), etOpenButt));
        } else {
            polygons_append(obstacles, offset(line, float(radius + .5 * width + tolerance), jtSquare, 0., etOpenSquare));
            if (use == Use::Current && sparse && std::abs(flow.height() - path.height) < EPSILON)
                native.emplace_back(std::move(line));
        }
    };
    // A combined extrusion occupies all the underlying void courses. Protect
    // walls (including stepped brick courses) and fills in every such layer.
    for (size_t i = layer_idx - combined; i <= layer_idx; ++i) {
        for (const LayerRegion *r : object.layers()[i]->regions()) {
            for_each_extrusion_path(r->perimeters, [&](const ExtrusionPath &p) { collect(p, Use::Obstacle); });
            if (i > layer_idx - combined) {
                const Use use = r == &region ? Use::Current : Use::Obstacle;
                for_each_extrusion_path(r->fills, [&](const ExtrusionPath &p) { collect(p, use); });
            }
        }
    }
    for_each_extrusion_path(below.regions()[region_idx]->fills, [&](const ExtrusionPath &p) { collect(p, Use::Bearing); });
    if (points > max_points || contacts.empty() || native.empty() || intersection_pl(native, interior).empty())
        return;
    // The next printed sparse course may skip nominal layers. Only its real
    // bead thickness can cross those slots; do not project a roof through air.
    for (size_t i = layer_idx + 1; i < object.layer_count() && i <= layer_idx + (depth == 0 ? 1 : 8); ++i) {
        const Layer &upper = *object.layers()[i];
        const LayerRegion &r = *upper.regions()[region_idx];
        for_each_extrusion_path(r.fills, [&](const ExtrusionPath &p) {
            if (p.height + EPSILON < upper.print_z - layer.print_z)
                return;
            FlowRole role;
            if (p.role() == erInternalInfill)
                role = frInfill;
            else if (i != layer_idx + 1)
                return;
            else if (p.role() == erSolidInfill || p.role() == erInternalBridgeInfill)
                role = frSolidInfill;
            else if (p.role() == erTopSolidInfill)
                role = frTopSolidInfill;
            else
                return;
            if (r.region().extruder(role) == tool)
                collect(p, Use::Load);
        });
    }
    if (points > max_points || carrying.empty())
        return;
    const ExPolygons available = diff_ex(interior, obstacles);
    const ExPolygons seats = intersection_ex(available, contacts);
    const ExPolygons loads = intersection_ex(available, carrying);
    if (seats.empty() || loads.empty())
        return;

    // For an alternating rectilinear lattice the useful direction is the
    // current raster, not necessarily the orientation of the deck. Curved
    // lattices may instead have the most bearing area on a different axis.
    double orientation = 0., longest = 0.;
    for (const Polyline &line : native)
        for (size_t i = 1; i < line.size(); ++i) {
            const Vec2d delta = (line.points[i] - line.points[i - 1]).cast<double>();
            if (delta.squaredNorm() > longest) {
                longest = delta.squaredNorm();
                orientation = std::atan2(delta.y(), delta.x());
            }
        }
    // Limit the additional volume to 4%, 8%, then 12% of one dense layer;
    // combined paths use more volume per mm. The budget is a scaled length.
    double budget = .04 * (ramp_courses - depth) * area(interior) * layer.height * SCALING_FACTOR / flow.mm3_per_mm();
    Polylines best;
    double length = 0.;
    constexpr size_t directions = 8;
    for (size_t i = 0; i <= directions; ++i) {
        if (object.print()->canceled())
            throw CanceledException();
        const double angle = i == 0 ? orientation : (i - 1) * PI / directions;
        Polylines trial = supported_lines(available, seats, loads, width, angle);
        const double supported = total_length(trial);
        if (supported > length) {
            length = supported;
            best = std::move(trial);
            if (length >= budget && best.size() * (budget / length) <= max_starts)
                break;
        }
    }
    if (best.empty())
        return;

    // Spread whole roads over the footprint. Never shorten a road to fit:
    // its new end might be in mid-air.
    const double fraction = std::min({1., budget / length, double(max_starts) / best.size()});
    double credit = 0.;
    size_t starts = 0;
    for (const Polyline &line : best) {
        const double cost = line.length();
        credit += fraction * cost;
        if (credit < .5 * cost || cost > budget)
            continue;
        ExtrusionPath path(erInternalInfill, flow.mm3_per_mm(), flow.width(), flow.height());
        path.polyline = Polyline3(line);
        path.shrinkage_compensation = true;
        // The writer assigns a collection to an island by its first point.
        ExtrusionEntityCollection collection;
        collection.append(std::move(path));
        region.fills.append(std::move(collection));
        budget -= cost;
        credit -= cost;
        if (++starts == max_starts)
            break;
    }
}

} // namespace

bool has_deck_density(const Print &print)
{
    for (size_t i = 0; i < print.num_print_regions(); ++i) {
        const auto &config = print.get_print_region(i).config();
        if (config.localized_shrinkage_strategy.value == LocalizedShrinkageStrategy::StrengthPreserving &&
            config.strength_deck_density.value)
            return true;
    }
    return false;
}

bool may_flush_into_infill(const PrintObject &object)
{
    const auto &print = object.print()->config();
    return print.enable_prime_tower.value && print.filament_diameter.size() > 1 &&
           (object.config().flush_into_infill.value || object.config().flush_into_objects.value);
}

void add_deck_density(PrintObject &object, const std::vector<size_t> *refreshed_layers)
{
    const PrintConfig &print = object.print()->config();
    if (print.belt_printer.value || print.enable_mixed_color_sublayer.value || print.spiral_mode.value ||
        may_flush_into_infill(object))
        return;
    for (size_t r = 0; r < object.num_printing_regions(); ++r) {
        const PrintRegionConfig &config = object.printing_region(r).config();
        if (config.localized_shrinkage_strategy.value != LocalizedShrinkageStrategy::StrengthPreserving ||
            !config.strength_deck_density.value || config.sparse_infill_density.value <= 0. ||
            config.sparse_infill_density.value >= 100. || config.top_surface_density.value <= 0. ||
            config.nonplanar_infill.value ||
            (object.config().set_other_flow_ratios.value && std::abs(config.sparse_infill_flow_ratio.value - 1.) > EPSILON))
            continue;

        // Depth zero follows the real top through contiguous solid courses
        // (including the first internal bridge). Only sparse courses advance
        // the ramp. Neither a cavity nor an exterior bridge transmits it.
        std::map<size_t, std::array<ExPolygons, ramp_courses>> pending;
        for (size_t i = object.layer_count(); i-- > 1;) {
            LayerRegion &region = *object.layers()[i]->regions()[r];
            if (region.hull_line_decks.empty() && !pending.count(i))
                continue;
            if (object.print()->canceled())
                throw CanceledException();
            auto masks = std::move(pending[i]);
            pending.erase(i);
            if (region.is_spiral_vase_active())
                continue;
            const SurfaceCollection &surfaces = region.fill_surfaces;
            ExPolygons shell;
            if (!masks[0].empty())
                shell = intersection_ex(surfaces.filter_by_types({stInternalSolid, stInternalBridge}), masks[0]);
            if (!region.hull_line_decks.empty())
                expolygons_append(shell, intersection_ex(surfaces.filter_by_type(stTop), region.hull_line_decks));
            if (!shell.empty())
                pending[i - 1][0] = union_ex(shell);

            std::map<size_t, ExPolygons> courses;
            for (const Surface &s : surfaces.surfaces)
                if (s.surface_type == stInternal && s.thickness_layers > 0 && s.thickness_layers <= i &&
                    s.thickness_layers <= 8)
                    courses[s.thickness_layers].push_back(s.expolygon);

            const bool rebuild = !refreshed_layers ||
                std::binary_search(refreshed_layers->begin(), refreshed_layers->end(), i);
            for (auto &[combined, sparse] : courses) {
                // Only skip slots explicitly reserved for this combined
                // course. Ordinary empty infill supplies no bearing surface.
                for (size_t k = 1; k < combined && !sparse.empty(); ++k) {
                    const auto &slot = object.layers()[i - k]->regions()[r]->fill_surfaces;
                    sparse = intersection_ex(slot.filter_by_type(stInternalVoid), sparse);
                }
                for (size_t depth = 0; depth < ramp_courses; ++depth) {
                    if (sparse.empty() || masks[depth].empty())
                        continue;
                    ExPolygons area = intersection_ex(sparse, masks[depth]);
                    if (area.empty())
                        continue;
                    if (rebuild)
                        reinforce(object, i, r, combined, depth, area);
                    if (depth + 1 < ramp_courses)
                        expolygons_append(pending[i - combined][depth + 1], std::move(area));
                }
            }
        }
    }
}

} // namespace Slic3r
