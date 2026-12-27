#include "NonplanarGantryGeometry.hpp"
#include "BoundingBox.hpp"
#include "ClipperUtils.hpp"
#include "Config.hpp"
#include "ExPolygon.hpp"
#include "Geometry/ConvexHull.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "SequentialGantryGeometry.hpp"
#include "TriangleMesh.hpp"
#include "Utils.hpp"
#include "libslic3r.h"
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <ctime>
#include <exception>
#include <limits>
#include <mutex>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Slic3r {

std::vector<NonplanarCorridorBand> nonplanar_corridor_bands(const SequentialGantryGeometry &geometry)
{
    // Every corridor sweep is convex_hull(shape) + [from,to]. If a single
    // hull encloses all vertices, adding that same translation segment
    // preserves containment for every direction.
    const auto encloses = [](const Polygon &hull, const Polygons &shapes) {
        return hull.points.size() >= 3 && std::all_of(shapes.begin(), shapes.end(), [&](const Polygon &shape) {
            return &hull == &shape || std::all_of(shape.points.begin(), shape.points.end(),
                [&](const Point &p) { return hull.contains(p); });
        });
    };
    std::vector<NonplanarCorridorBand> bands(geometry.slices.size());
    for (size_t i = 0; i < geometry.slices.size(); ++i) {
        auto &upper = bands[i];
        upper.height = geometry.slices[i].height;
        // The corridor takes an endpoint hull, not a detailed collision
        // sweep. An interior vertex remains interior after translation at
        // either endpoint. Reduce the slab once, retaining contour order.
        for (const Polygon &shape : geometry.slices[i].polygons) {
            Polygon hull = Geometry::convex_hull(shape.points);
            if (hull.points.size() < 3) hull = shape;
            upper.hulls.push_back(std::move(hull));
        }
        // A nozzle bore produces nested contours. Their convex projections
        // add nothing to the outer sweep, but disjoint shrouds must remain
        // separate. This does not touch the detailed motion geometry.
        if (upper.hulls.size() > 1) {
            auto outer = std::max_element(upper.hulls.begin(), upper.hulls.end(),
                [](const Polygon &a, const Polygon &b) { return a.area() < b.area(); });
            if (encloses(*outer, upper.hulls)) {
                if (outer != upper.hulls.begin()) std::iter_swap(upper.hulls.begin(), outer);
                upper.hulls.resize(1);
            }
        }
        if (i == 0 || upper.hulls.size() != 1) continue;
        auto &lower = bands[i - 1];
        if (upper.height < lower.height) continue;
        if (encloses(upper.hulls.front(), lower.hulls)) lower.ceiling = upper.height;
    }
    return bands;
}

double nonplanar_clearance_cone_tangent(const SequentialGantryGeometry &geometry, double tip_radius, double maximum_descent)
{
    if (!std::isfinite(tip_radius) || tip_radius < 0. || std::isnan(maximum_descent) || maximum_descent < 0.) return 0.;
    double tangent = 1.; // A 45-degree cone is the widest candidate slope used here.
    for (const SequentialGantrySlice &slice : geometry.slices) {
        if (slice.is_box) continue;
        if (!std::isfinite(slice.height) || slice.height < 0.) return 0.;
        if (slice.height > maximum_descent + EPSILON) continue;
        for (const Polygon &polygon : slice.polygons)
            for (const Point &point : polygon.points) {
                const double outside_tip = unscale<double>(point.cast<double>().norm()) - tip_radius;
                if (outside_tip > 0.)
                    tangent = std::min(tangent, slice.height / outside_tip);
            }
    }
    return tangent;
}
namespace {
std::vector<Vec3d> clip_z(const std::vector<Vec3d> &polygon, double z, bool above)
{
    std::vector<Vec3d> result;
    if (polygon.empty()) return result;
    Vec3d previous = polygon.back();
    bool previous_inside = above ? previous.z() >= z : previous.z() <= z;
    for (const Vec3d &current : polygon) {
        const bool inside = above ? current.z() >= z : current.z() <= z;
        if (inside != previous_inside) {
            const double fraction = (z - previous.z()) / (current.z() - previous.z());
            result.push_back(previous + fraction * (current - previous));
        }
        if (inside) result.push_back(current);
        previous = current;
        previous_inside = inside;
    }
    return result;
}
}

SequentialGantryGeometry process_nonplanar_gantry_mesh(const TriangleMesh &mesh)
{
    SequentialGantryGeometry geometry;
    if (mesh.empty()) return geometry;
    BoundingBoxf3 box;
    for (const Vec3f &vertex : mesh.its.vertices) {
        if (!vertex.allFinite()) return geometry;
        box.merge(vertex.cast<double>());
    }
    for (const Vec3i32 &triangle : mesh.its.indices)
        for (int index : triangle)
            if (index < 0 || size_t(index) >= mesh.its.vertices.size()) return geometry;
    if (!box.defined || !box.min.allFinite() || !box.max.allFinite()) return geometry;
    const double height = box.max.z() - box.min.z();
    if (height <= EPSILON || height > 4000.) return geometry;
    std::vector<double> levels{0.};
    while (levels.back() < height) {
        const double current = levels.back();
        const double step = current < 0.5 ? 0.025 : current < 2. ? 0.05 : current < 10. ? 0.25 : 1.;
        levels.push_back(std::min(height, current + step));
        if (levels.size() > 5000) return {};
    }
    std::vector<double> midpoints;
    midpoints.reserve(levels.size() - 1);
    for (size_t i = 1; i < levels.size(); ++i)
        midpoints.push_back(box.min.z() + 0.5 * (levels[i - 1] + levels[i]));
    const auto interiors = mesh.slice(midpoints);
    std::vector<Polygons> footprints(midpoints.size());
    for (size_t i = 0; i < interiors.size(); ++i)
        footprints[i] = to_polygons(interiors[i]);
    for (const Vec3i32 &indices : mesh.its.indices) {
        std::vector<Vec3d> triangle;
        triangle.reserve(3);
        double low = height, high = 0.;
        for (int index : indices) {
            Vec3d vertex = mesh.its.vertices[size_t(index)].cast<double>();
            vertex.z() -= box.min.z();
            if (!vertex.allFinite()) return {};
            low = std::min(low, vertex.z());
            high = std::max(high, vertex.z());
            triangle.push_back(vertex);
        }
        auto first = std::upper_bound(levels.begin(), levels.end(), low);
        size_t band = first == levels.begin() ? 0 : size_t(first - levels.begin() - 1);
        band = std::min(band, footprints.size() - 1);
        for (; band < footprints.size() && levels[band] <= high; ++band) {
            auto clipped = clip_z(clip_z(triangle, levels[band], true), levels[band + 1], false);
            Polygon projection;
            for (const Vec3d &point : clipped)
                projection.points.push_back(Point::new_scale(point.x(), point.y()));
            if (projection.points.size() < 3 || std::abs(projection.area()) <= 1.) continue;
            if (projection.area() < 0.) projection.reverse();
            footprints[band].push_back(std::move(projection));
        }
    }
    for (size_t band = 0; band < footprints.size(); ++band) {
        Polygons polygons = to_polygons(union_ex(footprints[band]));
        polygons.erase(std::remove_if(polygons.begin(), polygons.end(), [](const Polygon &polygon) {
            return polygon.points.size() < 3 || std::abs(polygon.area()) <= 1.;
        }), polygons.end());
        if (!polygons.empty()) geometry.slices.push_back({levels[band], false, std::move(polygons)});
    }
    // Like the existing STL import convention, lowest mesh Z is the tip;
    // vertical translation is irrelevant. The XY nozzle origin must lie in
    // that actual lowest slab. Never invent a disk for a misplaced model.
    if (geometry.slices.empty() || geometry.slices.front().height > EPSILON ||
        std::none_of(geometry.slices.front().polygons.begin(), geometry.slices.front().polygons.end(),
                     [](const Polygon &polygon) { return polygon.contains(Point(0, 0)); }))
        geometry.slices.clear();
    return geometry;
}

SequentialGantryGeometry process_nonplanar_gantry_model(const std::string &serialized_path)
{
    SequentialGantryGeometry geometry;
    try {
        boost::filesystem::path path(serialized_path);
        if (!path.is_absolute() && !boost::filesystem::exists(path))
            path = boost::filesystem::path(resources_dir()) / path;
        geometry.model_path = path.string();
        if (serialized_path.empty() || !boost::filesystem::is_regular_file(path)) return geometry;
        struct Cached {
            std::time_t stamp;
            uintmax_t bytes;
            SequentialGantryGeometry geometry;
        };
        static std::mutex mutex;
        static std::unordered_map<std::string, Cached> cache;
        const auto stamp = boost::filesystem::last_write_time(path);
        const auto bytes = boost::filesystem::file_size(path);
        {
            std::lock_guard<std::mutex> lock(mutex);
            const auto found = cache.find(path.string());
            if (found != cache.end() && found->second.stamp == stamp && found->second.bytes == bytes)
                return found->second.geometry;
        }
        TriangleMesh mesh;
        if (!mesh.ReadSTLFile(path.string().c_str(), true)) return geometry;
        geometry = process_nonplanar_gantry_mesh(mesh);
        geometry.model_path = path.string();
        {
            std::lock_guard<std::mutex> lock(mutex);
            if (cache.size() >= 16) cache.clear();
            cache[path.string()] = {stamp, bytes, geometry};
        }
    } catch (const std::exception &) {
        geometry.slices.clear();
    }
    return geometry;
}

SequentialGantryGeometry load_nonplanar_gantry_geometry(const ConfigBase &config)
{
    const auto *custom = config.option<ConfigOptionString>("sequential_print_gantry_geometry");
    if (custom && !custom->value.empty()) return load_sequential_gantry_geometry(config);
    const auto *model = config.option<ConfigOptionString>("sequential_print_gantry_model");
    const bool bundled = !model || model->value.empty() || model->value.compare(0, 8, "builtin:") == 0;
    if (!bundled) return process_nonplanar_gantry_model(model->value);
    const SequentialGantryGeometry registered = load_sequential_gantry_geometry(config);
    if (registered.model_path.empty()) return {};
    SequentialGantryGeometry geometry = process_nonplanar_gantry_model(registered.model_path);
    if (!geometry.validation_error().empty()) return geometry;
    // Curated upper envelopes may include rods/lids absent from the STL.
    // Keep them all, replacing only the coarse registry tip with real mesh.
    for (const auto &slice : registered.slices)
        if (slice.height > EPSILON) geometry.slices.push_back(slice);
    std::stable_sort(geometry.slices.begin(), geometry.slices.end(),
                     [](const auto &a, const auto &b) { return a.height < b.height; });
    return geometry;
}
}
