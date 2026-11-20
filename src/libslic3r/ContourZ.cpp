#include "Exception.hpp"
#include "ClipperUtils.hpp"
#include "NonplanarTopSlice.hpp"
#include "NonplanarGantryGeometry.hpp"
#include "SequentialGantryGeometry.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "ExPolygon.hpp"
#include "Layer.hpp"
#include "Line.hpp"
#include "Point.hpp"
#include "Print.hpp"
#include "PrintBase.hpp"
#include "Utils.hpp"
#include "SLA/IndexedMesh.hpp"
#include "libslic3r.h"
#include <Eigen/Core>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <math.h>
#include <string>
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
    explicit ContourFootprintGuard(const ExPolygons *footprint) : m_footprint(footprint) {}

    bool intersects(const ExtrusionPath &path)
    {
        if (m_footprint == nullptr || m_footprint->empty()) return false;
        if (std::isfinite(path.width))
            for (const auto &entry : m_buffers)
                if (entry.first == path.width)
                    return !intersection_pl(Polylines{path.polyline.to_polyline()}, entry.second).empty();
        ExPolygons buffered = offset_ex(*m_footprint, float(scale_(path.width)));
        const bool intersects = !intersection_pl(Polylines{path.polyline.to_polyline()}, buffered).empty();
        // Preserve the uncached predicate for nonfinite widths or a full
        // cache; neither case may accidentally reuse another width's guard.
        if (std::isfinite(path.width) && m_buffers.size() < 8)
            m_buffers.emplace_back(path.width, std::move(buffered));
        return intersects;
    }

private:
    const ExPolygons *m_footprint;
    std::vector<std::pair<float, ExPolygons>> m_buffers;
};
}

static void contour_extrusion_entity(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionEntity *extr,
                                     ContourFootprintGuard &footprint_guard);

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
    if (footprint_guard.intersects(path)) return false;
	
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

    if (!was_contoured) {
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

static void contour_extrusion_multipath(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionMultiPath &multipath,
                                      ContourFootprintGuard &footprint_guard)
{
	for (ExtrusionPath &path : multipath.paths) {
		contour_extrusion_path(region, mesh, path, footprint_guard);
	}
}

static void contour_extrusion_loop(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionLoop &loop,
                                 ContourFootprintGuard &footprint_guard)
{
	for (ExtrusionPath &path : loop.paths) {
		contour_extrusion_path(region, mesh, path, footprint_guard);
	}
}

static void contour_extrusion_entitiy_collection(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionEntityCollection &collection,
                                               ContourFootprintGuard &footprint_guard)
{
	for (ExtrusionEntity *entity : collection.entities) {
		contour_extrusion_entity(region, mesh, entity, footprint_guard);
	}
}

static void contour_extrusion_entity(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionEntity *extr,
                                    ContourFootprintGuard &footprint_guard)
{
	const ExtrusionPathSloped *sloped = dynamic_cast<const ExtrusionPathSloped*>(extr);
	if (sloped != nullptr) {
		throw RuntimeError("ExtrusionPathSloped not implemented");
		return;
	}

	ExtrusionMultiPath *multipath = dynamic_cast<ExtrusionMultiPath*>(extr);
	if (multipath != nullptr) {
		contour_extrusion_multipath(region, mesh, *multipath, footprint_guard);
		return;
	}

	ExtrusionPath *path = dynamic_cast<ExtrusionPath*>(extr);
	if (path != nullptr) {
		contour_extrusion_path(region, mesh, *path, footprint_guard);
		return;
	}

	ExtrusionLoop *loop = dynamic_cast<ExtrusionLoop*>(extr);
	if (loop != nullptr) {
		contour_extrusion_loop(region, mesh, *loop, footprint_guard);
		return;
	}

	const ExtrusionLoopSloped *loop_sloped = dynamic_cast<const ExtrusionLoopSloped*>(extr);
	if (loop_sloped != nullptr) {
		throw RuntimeError("ExtrusionLoopSloped not implemented");
		return;
	}

	ExtrusionEntityCollection *collection = dynamic_cast<ExtrusionEntityCollection*>(extr);
	if (collection != nullptr) {
		contour_extrusion_entitiy_collection(region, mesh, *collection, footprint_guard);
		return;
	}

	throw RuntimeError("ContourZ: ExtrusionEntity type not implemented: " + std::string(typeid(*extr).name()));
	return;
}

static void handle_extrusion_collection(LayerRegion *region, const sla::IndexedMesh &mesh, ExtrusionEntityCollection &collection,
                                       std::initializer_list<ExtrusionRole> roles, ContourFootprintGuard &footprint_guard) {
    for (ExtrusionEntity* extr : collection.entities) {
        if (!contains(roles, extr->role())) {
			continue;
		}

		contour_extrusion_entity(region, mesh, extr, footprint_guard);
    }
}

static void collect_contour_paths(ExtrusionEntity &entity, std::vector<ExtrusionPath *> &paths)
{
    if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) paths.push_back(path);
    else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity))
        for (auto &path : loop->paths) paths.push_back(&path);
    else if (auto *multi = dynamic_cast<ExtrusionMultiPath *>(&entity))
        for (auto &path : multi->paths) paths.push_back(&path);
    else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity))
        for (auto *child : collection->entities) collect_contour_paths(*child, paths);
}

// Called only from the sequential curved-object contouring pass. The ordinary
// layer is a transaction: a raised contour must not strand a later native
// wall below it, nor may a depressed contour intersect an earlier bead.
static bool contour_layer_clear(const Layer &layer, const std::vector<ExtrusionPath *> &paths,
                                const std::vector<ExtrusionPath> &original)
{
    const auto check_cancel = [&layer] {
        if (layer.object()->print()->canceled()) throw CanceledException();
    };
    const auto gantry = load_nonplanar_gantry_geometry(layer.object()->print()->config());
    if (gantry.empty()) return false;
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
    std::map<std::pair<int, int>, std::vector<size_t>> grid;
    double top_z = 0.;
    for (size_t i = 0; i < obstacles.size(); ++i) {
        if (i % 256 == 0) check_cancel();
        const auto &obstacle = obstacles[i];
        if (obstacle.empty()) continue;
        top_z = std::max(top_z, obstacle.top_z);
        for (int x = cell(obstacle.bbox.min.x()); x <= cell(obstacle.bbox.max.x()); ++x)
            for (int y = cell(obstacle.bbox.min.y()); y <= cell(obstacle.bbox.max.y()); ++y)
                grid[{x, y}].push_back(i);
    }
    for (size_t p = 0; p < paths.size(); ++p) {
        const ExtrusionPath *path = paths[p];
        const bool changed = path->contour_z_generated && !original[p].contour_z_generated;
        check_cancel();
        if (path->is_force_no_extrusion()) continue;
        const auto points = points_at(*path, layer.print_z);
        for (size_t i = 1; i < points.size(); ++i) {
            const Vec3d &a = points[i-1], &b = points[i];
            const double reach = gantry.maximum_xy_reach(std::max(0., top_z - std::min(a.z(), b.z())));
            const int x0 = int(std::floor((std::min(a.x(), b.x()) - reach) / cell_size));
            const int x1 = int(std::floor((std::max(a.x(), b.x()) + reach) / cell_size));
            const int y0 = int(std::floor((std::min(a.y(), b.y()) - reach) / cell_size));
            const int y1 = int(std::floor((std::max(a.y(), b.y()) + reach) / cell_size));
            std::vector<size_t> ids;
            for (int x = x0; x <= x1; ++x)
                for (int y = y0; y <= y1; ++y)
                    if (const auto it = grid.find({x, y}); it != grid.end())
                        ids.insert(ids.end(), it->second.begin(), it->second.end());
            std::sort(ids.begin(), ids.end());
            ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
            std::vector<const PrintedToolpathObstacle *> candidates;
            // Native brick/shell courses retain their own ordering proof.
            // Only new contours can introduce a conflict for those paths.
            for (size_t id : ids)
                if (changed || changed_obstacles[id]) candidates.push_back(&obstacles[id]);
            if (check_nonplanar_deposition_clearance(a, b, gantry, candidates, path->height)) return false;
        }
    }
    return true;
}

void Layer::make_contour_z(const sla::IndexedMesh &mesh,
                           bool rejected_nonplanar_fallback)
{
    const auto footprint = nonplanar_top_footprint(*object());
    ContourFootprintGuard footprint_guard(footprint.get());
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

        handle_extrusion_collection(region, mesh, region->fills, {erTopSolidInfill, erIroning, erPerimeter, erExternalPerimeter, erMixed}, footprint_guard);
        handle_extrusion_collection(region, mesh, region->perimeters, {erPerimeter, erExternalPerimeter, erMixed}, footprint_guard);
    }
    if (guarded) {
        bool changed = false;
        for (size_t i = 0; i < paths.size(); ++i)
            changed |= paths[i]->contour_z_generated && !original[i].contour_z_generated;
        keep_contours = !changed || contour_layer_clear(*this, paths, original);
        if (!keep_contours)
            BOOST_LOG_TRIVIAL(info) << "Restored ordinary contours to native planar geometry for curved-job clearance at Z=" << print_z;
    }
}
} // namespace Slic3r
