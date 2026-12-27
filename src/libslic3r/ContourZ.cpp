#include "AABBTreeLines.hpp"
#include "Exception.hpp"
#include "ClipperUtils.hpp"
#include "BoundingBox.hpp"
#include "NonplanarSelfClearance.hpp"
#include "NonplanarTopSlice.hpp"
#include "NonplanarGantryGeometry.hpp"
#include "SequentialGantryGeometry.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "ExPolygon.hpp"
#include "Layer.hpp"
#include "Line.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Print.hpp"
#include "PrintBase.hpp"
#include "Utils.hpp"
#include "SLA/IndexedMesh.hpp"
#include "libslic3r.h"
#include <Eigen/Core>
#include <tbb/parallel_for.h>
#include <atomic>
#include <mutex>
#include <optional>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <math.h>
#include <string>
#include <typeinfo>
#include <utility>
#include <algorithm>
#include <map>
#include <vector>
#include <boost/log/trivial.hpp>
#include "Config.hpp"
#include "Polyline.hpp"
#include "PrintConfig.hpp"

namespace Slic3r {

namespace {
// One layer pass owns this cache, so no entries can outlive their immutable
// shell footprint. Variable-width walls cannot grow it without bound.
class ContourFootprintGuard {
public:
    ContourFootprintGuard(const ExPolygons *footprint, const AABBTreeLines::LinesDistancer<Line> *edges)
        : m_footprint(footprint), m_edges(edges)
    {
        if (footprint)
            for (const ExPolygon &part : *footprint)
                m_bounds.push_back(get_extents(part.contour));
    }

    bool intersects(const ExtrusionPath &path)
    {
        if (m_footprint == nullptr || m_footprint->empty()) return false;

        const Polyline line = path.polyline.to_polyline();
        if (std::isfinite(path.width) && path.width > 0. && line.points.size() >= 2) {
            BoundingBox box = get_extents<true>(line.points);
            // A miter can extend farther than the offset. Include a rounding
            // margin and run the original polygon test at every possible hit.
            box.offset(scaled<coord_t>((DefaultMiterLimit + 1.) * path.width + EPSILON));
            if (std::none_of(m_bounds.begin(), m_bounds.end(), [&](const BoundingBox &b) { return b.overlap(box); }))
                return false;
            // The 3D clearance test comes later. Here we protect XY
            // ownership. A point inside a shell alone disqualifies
            // the path. Conversely, the entire path fits inside a disk around
            // that point: a shell farther away than the disk plus the maximum
            // miter reach cannot affect the clip. Keep every borderline case
            // for the original exact offset, including paths inside holes.
            const Point &mid = line.points[line.points.size() / 2];
            // Variable-width walls can have a unique width on every short piece.
            // The miter offset contains the width-radius disk around each edge,
            // even at a clipped miter. Keep borderline cases for exact clipping.
            const double edge_distance = m_edges ? m_edges->distance_from_lines<false>(mid) : 0.;
            if (m_edges && edge_distance < scaled<double>(path.width - EPSILON)) return true;
            double span_sq = 0.;
            for (const Point &pt : line.points)
                span_sq = std::max(span_sq, (pt - mid).cast<double>().squaredNorm());
            const double reach = std::sqrt(span_sq) + scaled<double>((DefaultMiterLimit + 1.) * path.width + EPSILON);
            bool near = false;
            for (size_t i = 0; i < m_bounds.size(); ++i) {
                if (!m_bounds[i].overlap(box)) continue;
                const ExPolygon &part = (*m_footprint)[i];
                if (part.contains(mid)) return true;
                if (m_edges ? edge_distance <= reach :
                    !part.holes.empty() || (part.point_projection(mid) - mid).cast<double>().squaredNorm() <= reach * reach)
                    near = true;
            }
            if (!near) return false;
        }
        if (std::isfinite(path.width))
            for (const auto &entry : m_buffers)
                if (entry.first == path.width)
                    return !intersection_pl(Polylines{line}, entry.second).empty();
        ExPolygons buffered = offset_ex(*m_footprint, float(scale_(path.width)));
        const bool intersects = !intersection_pl(Polylines{line}, buffered).empty();

        // Preserve the uncached predicate for nonfinite widths or a full
        // cache; neither case may accidentally reuse another width's guard.
        if (std::isfinite(path.width) && m_buffers.size() < 8)
            m_buffers.emplace_back(path.width, std::move(buffered));
        return intersects;
    }

private:
    const ExPolygons *m_footprint;
    const AABBTreeLines::LinesDistancer<Line> *m_edges;
    std::vector<BoundingBox> m_bounds;
    std::vector<std::pair<float, ExPolygons>> m_buffers;
};
} // namespace

static double follow_slope_down(double angle_rad, double dist)
{
	return -dist * std::sin(angle_rad);
}

static double slope_from_normal(const Eigen::Vector3d& normal)
{
    // Ensure the normal is normalized
    Eigen::Vector3d n = normal.normalized();

    // Compute angle between normal and z-axis
    double angle_rad = std::acos(std::abs(n.z()));  // angle between normal and vertical
	return angle_rad;
}

static bool contour_extrusion_path(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionPath &path,
                                   ContourFootprintGuard &footprint_guard)
{
    // In hybrid mode this pass runs after non-planar consolidation. Accepted
    // paths already contain the validated mesh-following XYZ geometry and
    // must never be contoured a second time. Conventional paths that remain
    // are precisely the safe fallback ownership left by rejected patches.
    if (path.nonplanar_surface || path.nonplanar_shell || path.z_contoured ||
        path.nonplanar_replacement_remainder)
        return false;
    if (path.role() != erTopSolidInfill && path.role() != erIroning && path.role() != erExternalPerimeter && path.role() != erPerimeter) {
		return false;
	}
	Layer *layer = region->layer();
	coordf_t mesh_slice_z = layer->slice_z + mesh.ground_level();
	coordf_t min_z = region->region().config().zaa_min_z;

	const Points3 &points = path.polyline.points;
	double resolution_mm = 0.1;

	coordf_t height = layer->height;

	double minimize_perimeter_height_angle = region->region().config().zaa_minimize_perimeter_height;

	Pointf3s contoured_points;
	bool was_contoured = false;

    if (points.size() < 2) {
        // Safety check. The loop below does not handle paths with less than two points correctly.
        return false;
    }

    for (Points3::const_iterator it = points.begin(); it != points.end()-1; ++it) {
		Vec2d p1d(unscale_(it->x()), unscale_(it->y()));
		Vec2d p2d(unscale_((it+1)->x()), unscale_((it+1)->y()));
		Linef line(p1d, p2d);

		double length_mm = line.length();
		int num_segments = int(std::ceil(length_mm / resolution_mm));
		Vec2d delta = line.vector();

        if (num_segments == 0) {
            continue;
        }

        for (int i = 0; i < num_segments + 1; i++) {
            Vec2d p = p1d + delta * i / num_segments;

            coordf_t x = p.x();
			coordf_t y = p.y();

			sla::IndexedMesh::hit_result hit_up = mesh.query_ray_hit({x, y, mesh_slice_z}, {0.0, 0.0, 1.0});

			double d = hit_up.distance() - (layer->print_z - layer->slice_z);

			double max_up = min_z;
			double min_down = -(height - min_z);
			double half_width = path.width / 2.0;
			if (path.role() == erIroning) {
				max_up = height;
				min_down = -(height + 0.1);
			}

            if (is_perimeter(path.role()) && hit_up.is_hit()) {
				const Vec3d &normal = hit_up.normal();
                double slope_rad     = slope_from_normal(normal);
                double slope_degrees = slope_rad * 180.0 / M_PI;

                if (d > min_down && minimize_perimeter_height_angle > 0 && minimize_perimeter_height_angle < slope_degrees) {
                    double adjustment = follow_slope_down(slope_rad, half_width);
                    if (adjustment > 0) {
                        throw RuntimeError("ContourZ: got positive adjustment");
                    }
                    d += adjustment;
                    if (d < min_down) {
                        d = min_down;
                    }
                }
            }

            if (d < -height || d > max_up + 0.03) {
                // this point is too far from the mesh edge, probably because this is not a top surface. Do not contour it.
                d = 0;
            }

            if (d < min_down) {
                d = min_down;
            } else if (d > max_up) {
                d = max_up;
            }

            if (is_perimeter(path.role()) && d > 0) {
                // Keep dimensional walls on the nominal layer plane; raising a
                // perimeter produces a visible seam and may conflict with a
                // neighboring wall. Top skin and ironing are allowed to follow
                // the local surface upward, which is the useful Z-contouring
                // fallback for a non-planar patch rejected by the toolhead.
                d = 0;
            }

            // A flat cap over brick courses must share the nominal plane of
            // their half-height return walls. Those walls are already tagged
            // z_contoured and intentionally skipped above; lowering only the
            // neighboring ordinary walls/skin leaves raised ridges and can
            // descend into the previous brick bead. Horizontal surfaces have
            // no staircase to smooth. Keep their complete cap flat, while
            // retaining mesh-following fallback on genuinely sloping faces.
            if (brick_perimeters_enabled(region->region().config()) &&
                hit_up.is_hit() && hit_up.normal().head<2>().squaredNorm() < 1e-12)
                d = 0;

            if (std::abs(d) > EPSILON) {
				was_contoured = true;
			}

            Vec3d new_point = {p.x(), p.y(), d};

            if (contoured_points.size() >= 2 && i != 0) {
                // Normally, if the new point is collinear with the last two points, we do not add
                // it to the list of contoured points. Instead we update the last point to be the
                // new point. This is to avoid creating a large number of very short segments.
                //
                // However, if the new point corresponds to a point in the original path (i == 0),
                // even if it is collinear, we add it anyway. This is to avoid creating a degenerate
                // polygon with only two points, which may cause issues in downstream code.
                double dist = Linef3::distance_to_infinite_squared(new_point, contoured_points[contoured_points.size() - 2],
                                                                   contoured_points[contoured_points.size() - 1]);
                if (dist < EPSILON * EPSILON) {
                    contoured_points[contoured_points.size() - 1] = new_point;
                    continue;
                }
            }

            contoured_points.push_back(new_point);
        }
    }

    // No contour, no ownership change. Test the unchanged source path
    // before committing any candidate XYZ points to the layer.
    if (!was_contoured || footprint_guard.intersects(path)) {
		return false;
	}

	Polyline3 polyline;
	for (const Vec3d &point : contoured_points) {
		polyline.append(Point3(scale_(point.x()), scale_(point.y()), scale_(point.z())));
	}

	path.polyline = std::move(polyline);
	path.z_contoured = true;
    path.contour_z_generated = true;
	return true;
}

static void collect_contour_paths(ExtrusionEntity &entity, std::vector<ExtrusionPath *> &paths, bool fitting = false)
{
    if (fitting && dynamic_cast<const ExtrusionPathSloped *>(&entity))
        throw RuntimeError("ExtrusionPathSloped not implemented");
    if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) paths.push_back(path);
    else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity))
        for (auto &path : loop->paths) paths.push_back(&path);
    else if (auto *multi = dynamic_cast<ExtrusionMultiPath *>(&entity))
        for (auto &path : multi->paths) paths.push_back(&path);
    else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity))
        for (auto *child : collection->entities) collect_contour_paths(*child, paths, fitting);
    else if (fitting)
        throw RuntimeError("ContourZ: ExtrusionEntity type not implemented: " + std::string(typeid(entity).name()));
}

// Called only from the sequential curved-object contouring pass. The ordinary
// layer is a transaction: a raised contour must not strand a later native
// wall below it, nor may a depressed contour intersect an earlier bead.
static bool contour_layer_clear(const Layer &layer, const std::vector<ExtrusionPath *> &paths,
                                const std::vector<ExtrusionPath> &original, const Layer::ContourProgress &progress)
{
    const auto check_cancel = [&layer] {
        if (layer.object()->print()->canceled()) throw CanceledException();
    };
    const auto gantry = load_nonplanar_gantry_geometry(layer.object()->print()->config());
    if (gantry.empty()) return false;
    const NonplanarSelfClearance prepared(gantry);
    if (prepared.bounds().empty()) return false;
    const auto points_at = [](const ExtrusionPath &path, double nominal_z) {
        std::vector<Vec3d> points;
        for (const Point3 &point : path.polyline.points)
            points.emplace_back(unscale<double>(point.x()), unscale<double>(point.y()),
                nominal_z + (path.z_contoured ? unscale<double>(point.z()) : 0.));
        return points;
    };
    std::vector<PrintedToolpathObstacle> obstacles;
    std::vector<bool> changed_obstacles;
    const auto add_path = [&](const ExtrusionPath &path, double z, bool changed = false) {
        check_cancel();
        if (path.is_force_no_extrusion()) return;
        const auto points = points_at(path, z);
        for (size_t i = 1; i < points.size(); ++i) {
            obstacles.push_back(make_printed_toolpath_obstacle({points[i-1], points[i]}, path.width));
            changed_obstacles.push_back(changed);
        }
    };
    for (size_t i = 0; i < paths.size(); ++i)
        if (paths[i]->contour_z_generated && !original[i].contour_z_generated)
            add_path(original[i], layer.print_z);
    for (size_t i = 0; i < paths.size(); ++i)
        add_path(*paths[i], layer.print_z, paths[i]->contour_z_generated && !original[i].contour_z_generated);
    if (layer.lower_layer) {
        std::vector<ExtrusionPath *> previous;
        for (LayerRegion *region : layer.lower_layer->regions()) {
            collect_contour_paths(region->perimeters, previous);
            collect_contour_paths(region->fills, previous);
        }
        for (const ExtrusionPath *path : previous) add_path(*path, layer.lower_layer->print_z);
    }
    constexpr double cell_size = 5.;
    const auto cell = [](coord_t coordinate) { return int(std::floor(unscale<double>(coordinate) / cell_size)); };
    struct Cell {
        std::vector<size_t> all;
        std::vector<size_t> changed;
    };
    std::map<std::pair<int, int>, Cell> grid;
    double top_z = 0.;
    for (size_t i = 0; i < obstacles.size(); ++i) {
        if (i % 256 == 0) check_cancel();
        const auto &obstacle = obstacles[i];
        if (obstacle.empty()) continue;
        top_z = std::max(top_z, obstacle.top_z);
        for (int x = cell(obstacle.bbox.min.x()); x <= cell(obstacle.bbox.max.x()); ++x)
            for (int y = cell(obstacle.bbox.min.y()); y <= cell(obstacle.bbox.max.y()); ++y) {
                Cell &bucket = grid[{x, y}];
                bucket.all.push_back(i);
                if (changed_obstacles[i]) bucket.changed.push_back(i);
            }
    }
    // A native wall only needs checking against new contours. Do not sort
    // thousands of unrelated wall segments for every move along that wall.
    // This transaction only needs a yes/no result, not an obstacle index.
    std::vector<size_t> seen(obstacles.size(), 0);
    std::vector<const PrintedToolpathObstacle *> candidates;
    size_t query = 0;
    for (size_t p = 0; p < paths.size(); ++p) {
        if (progress && p % 32 == 0) progress(Layer::ContourStage::Check, p + 1, paths.size());
        const ExtrusionPath *path = paths[p];
        const bool changed = path->contour_z_generated && !original[p].contour_z_generated;
        check_cancel();
        if (path->is_force_no_extrusion()) continue;
        const auto points = points_at(*path, layer.print_z);
        for (size_t i = 1; i < points.size(); ++i) {
            const Vec3d &a = points[i-1], &b = points[i];
            const double low = std::min(a.z(), b.z());
            const double reach = prepared.maximum_xy_reach(std::max(0., top_z - low + EPSILON)) + 4. * SCALING_FACTOR;
            const int x0 = int(std::floor((std::min(a.x(), b.x()) - reach) / cell_size));
            const int x1 = int(std::floor((std::max(a.x(), b.x()) + reach) / cell_size));
            const int y0 = int(std::floor((std::min(a.y(), b.y()) - reach) / cell_size));
            const int y1 = int(std::floor((std::max(a.y(), b.y()) + reach) / cell_size));
            candidates.clear();
            ++query;
            for (int x = x0; x <= x1; ++x)
                for (int y = y0; y <= y1; ++y)
                    if (const auto it = grid.find({x, y}); it != grid.end()) {
                        for (size_t id : changed ? it->second.all : it->second.changed) {
                            if (seen[id] == query) continue;
                            seen[id] = query;
                            if (!obstacles[id].is_below(low)) candidates.push_back(&obstacles[id]);
                        }
                    }
            if (check_nonplanar_deposition_clearance(a, b, gantry, candidates, path->height)) return false;
        }
    }
    return true;
}

void Layer::make_contour_z(const sla::IndexedMesh &mesh,
                           bool rejected_nonplanar_fallback, const ContourProgress &progress)
{
    const auto footprint = nonplanar_top_footprint(*object());
    struct Job { LayerRegion *region; ExtrusionPath *path; };
    std::vector<Job> jobs;
    std::vector<ExtrusionPath *> group;
    const auto queue = [&](LayerRegion *region, ExtrusionEntityCollection &entities, std::initializer_list<ExtrusionRole> roles) {
        group.clear();
        for (ExtrusionEntity *entity : entities.entities)
            if (contains(roles, entity->role()))
                collect_contour_paths(*entity, group, true);
        for (ExtrusionPath *path : group) jobs.push_back({region, path});
    };
    const bool guarded = footprint && !footprint->empty();
    std::vector<ExtrusionPath *> paths;
    std::vector<ExtrusionPath> original;
    if (guarded) {
        for (LayerRegion *region : regions()) {
            collect_contour_paths(region->perimeters, paths);
            collect_contour_paths(region->fills, paths);
        }
        for (const ExtrusionPath *path : paths) original.push_back(*path);
    }
    bool keep_contours = false;
    const ScopeGuard rollback([&] {
        if (guarded && !keep_contours)
            for (size_t i = 0; i < paths.size(); ++i)
                if (paths[i]->contour_z_generated && !original[i].contour_z_generated)
                    *paths[i] = std::move(original[i]);
    });
	for (LayerRegion *region : this->regions()) {
        const PrintRegionConfig &config = region->region().config();
        const bool hybrid = config.top_surface_z_mode.value ==
            TopSurfaceZMode::NonplanarWithZContouringFallback;
        const bool compatible_walls =
            config.perimeter_layering.value == PerimeterLayeringMode::Standard ||
            ((rejected_nonplanar_fallback || config.nonplanar_layers.value) &&
             config.perimeter_layering.value == PerimeterLayeringMode::Brick);
        if (!config.zaa_enabled || !compatible_walls ||
            (rejected_nonplanar_fallback ? !hybrid :
             (hybrid || nonplanar_perimeters_enabled(config))))
            continue;

        queue(region, region->fills, {erTopSolidInfill, erIroning, erPerimeter, erExternalPerimeter, erMixed});
        queue(region, region->perimeters, {erPerimeter, erExternalPerimeter, erMixed});
    }

    // The outer pass processes guarded layers in order. Fit independent
    // centerlines within this layer concurrently, then validate and commit
    // them together in their original order. Each worker has a bounded cache.
    constexpr size_t batch = 32;
    const size_t workers = guarded ? std::clamp<size_t>((jobs.size() + 255) / 256, 1, 4) : 1;
    std::optional<AABBTreeLines::LinesDistancer<Line>> edges;
    if (guarded && jobs.size() >= 128)
        edges.emplace(to_lines(*footprint));
    std::atomic<size_t> next{0};
    size_t completed = 0;
    std::mutex progress_mutex;
    const auto fit = [&](size_t) {
        ContourFootprintGuard guard(footprint.get(), edges ? &*edges : nullptr);
        for (;;) {
            const size_t first = next.fetch_add(batch, std::memory_order_relaxed);
            if (first >= jobs.size()) break;
            if (object()->print()->canceled()) throw CanceledException();
            const size_t end = std::min(first + batch, jobs.size());
            for (size_t i = first; i < end; ++i)
                contour_extrusion_path(jobs[i].region, mesh, *jobs[i].path, guard);
            if (progress) {
                std::lock_guard<std::mutex> lock(progress_mutex);
                completed += end - first;
                progress(ContourStage::Fit, completed, jobs.size());
            }
        }
    };
    if (workers == 1) fit(0);
    else tbb::parallel_for(size_t(0), workers, fit);
    if (guarded) {
        bool changed = false;
        for (size_t i = 0; i < paths.size(); ++i)
            changed |= paths[i]->contour_z_generated && !original[i].contour_z_generated;
        keep_contours = !changed || contour_layer_clear(*this, paths, original, progress);
        if (!keep_contours) {
            // Restore walls as a unit so loops and brick returns keep their native
            // joints. An unrelated wall conflict need not flatten the top skin.
            bool have_skin = false;
            for (size_t i = 0; i < paths.size(); ++i) {
                if (!paths[i]->contour_z_generated || original[i].contour_z_generated) continue;
                if (paths[i]->role() == erTopSolidInfill) have_skin = true;
                else *paths[i] = original[i];
            }
            // Never reintroduce a raised obstacle beside a native wall. Keep
            // only the downward part of the projection and reduce adjacent
            // lines together. Verify the entire layer after each adjustment.
            for (int attempt = 0; have_skin && !keep_contours && attempt < 3; ++attempt) {
                have_skin = false;
                for (size_t i = 0; i < paths.size(); ++i) {
                    if (!paths[i]->contour_z_generated || original[i].contour_z_generated) continue;
                    bool lowered = false;
                    for (Point3 &point : paths[i]->polyline.points) {
                        point.z() = std::min<coord_t>(0, point.z() / 2);
                        lowered |= point.z() <= -scaled<coord_t>(0.001);
                    }
                    if (lowered) have_skin = true;
                    else *paths[i] = original[i];
                }
                if (have_skin) keep_contours = contour_layer_clear(*this, paths, original, progress);
            }
        }
        if (!keep_contours)
            BOOST_LOG_TRIVIAL(info) << "Restored ordinary contours to native planar geometry for curved-job clearance at Z=" << print_z;
    }
}
} // namespace Slic3r
