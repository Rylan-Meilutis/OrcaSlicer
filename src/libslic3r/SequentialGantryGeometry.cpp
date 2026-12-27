#include "SequentialGantryGeometry.hpp"
#include "NonplanarCollision.hpp"
#include "NonplanarSelfClearance.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Surface.hpp"
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <boost/log/trivial.hpp>
#include <exception>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <algorithm>
#include <array>
#include <cmath>
#include <ctime>
#include <limits>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>

#include <boost/filesystem.hpp>
#include <boost/nowide/fstream.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <boost/regex.hpp>

#include "Config.hpp"
#include "ClipperUtils.hpp"
#include "Geometry/ConvexHull.hpp"
#include "TriangleMesh.hpp"
#include "libslic3r.h"
#include "Utils.hpp"

namespace fs = boost::filesystem;
namespace pt = boost::property_tree;

namespace Slic3r {

NonplanarCollision::NonplanarCollision(const Vec3d &from, const Vec3d &to,
    const SequentialGantryGeometry &gantry, size_t band, const PrintedToolpathObstacle &hit)
    : from(from), to(to), obstacle(hit.footprint()), obstacle_top(hit.top_z)
{
    if (band < gantry.slices.size()) {
        head_band = gantry.slices[band].polygons;
        band_height = gantry.slices[band].height;
    }
}

namespace {

Polygon parse_polygon(std::string serialized)
{
    std::replace(serialized.begin(), serialized.end(), ';', ' ');
    std::replace(serialized.begin(), serialized.end(), ',', ' ');
    std::stringstream stream(serialized);
    Polygon polygon;
    for (double x = 0., y = 0.; stream >> x >> y;)
        polygon.points.emplace_back(Point::new_scale(x, y));
    return polygon;
}

fs::path resolve_geometry_path(const std::string &serialized)
{
    fs::path path(serialized);
    if (!path.is_absolute() && !fs::exists(path))
        path = fs::path(resources_dir()) / path;
    return path;
}

void normalize_geometry(SequentialGantryGeometry &geometry, bool preserve_holes = false)
{
    for (SequentialGantrySlice &slice : geometry.slices) {
        slice.polygons.erase(std::remove_if(slice.polygons.begin(), slice.polygons.end(),
            [](const Polygon &polygon) {
                return polygon.points.size() < 3 || std::abs(polygon.area()) <= 1.;
            }), slice.polygons.end());
        for (Polygon &polygon : slice.polygons)
            if (!preserve_holes && polygon.area() < 0.)
                polygon.reverse();
    }
    geometry.slices.erase(std::remove_if(geometry.slices.begin(), geometry.slices.end(),
        [](const SequentialGantrySlice &slice) { return slice.polygons.empty(); }),
        geometry.slices.end());
    std::stable_sort(geometry.slices.begin(), geometry.slices.end(),
        [](const SequentialGantrySlice &left, const SequentialGantrySlice &right) {
            return left.height < right.height;
        });
}

SequentialGantryGeometry parse_geometry(const pt::ptree &entry, const fs::path &model_directory)
{
    SequentialGantryGeometry geometry;
    if (const auto filename = entry.get_optional<std::string>("gantry_model_filename"))
        geometry.model_path = (model_directory / *filename).string();

    const auto slices = entry.get_child_optional("slices");
    if (!slices)
        return geometry;

    for (const auto &item : *slices) {
        SequentialGantrySlice slice;
        slice.height = item.second.get<double>("height");
        slice.is_box = item.second.get<std::string>("type", "convex") == "box";
        if (const auto polygons = item.second.get_child_optional("polygons")) {
            for (const auto &polygon : *polygons) {
                Polygon parsed = parse_polygon(polygon.second.data());
                if (parsed.points.size() >= 3)
                    slice.polygons.emplace_back(std::move(parsed));
            }
        }
        if (!slice.polygons.empty())
            geometry.slices.emplace_back(std::move(slice));
    }
    normalize_geometry(geometry);
    return geometry;
}

SequentialGantryGeometry load_custom_geometry(const std::string &custom)
{
    if (custom.empty())
        return {};

    pt::ptree root;
    fs::path model_directory;
    const size_t first = custom.find_first_not_of(" \t\r\n");
    if (first != std::string::npos && custom[first] == '{') {
        std::stringstream stream(custom);
        pt::read_json(stream, root);
    } else {
        fs::path path = resolve_geometry_path(custom);
        boost::nowide::ifstream input(path.string());
        pt::read_json(input, root);
        model_directory = path.parent_path();
    }
    SequentialGantryGeometry geometry = parse_geometry(root, model_directory);
    if (geometry.slices.empty() && !geometry.model_path.empty())
        geometry = process_sequential_gantry_model(geometry.model_path);
    return geometry;
}

} // namespace

Vec2d SequentialGantryGeometry::clearance_reach() const
{
    Vec2d reach = Vec2d::Zero();
    for (const auto &slice : slices) {
        if (slice.is_box)
            continue;
        for (const auto &polygon : slice.polygons)
            for (const Point &point : polygon.points)
                reach = reach.cwiseMax(point.cast<double>().cwiseAbs() * SCALING_FACTOR);
    }
    return reach;
}

Polygon sequential_clearance_hull(const Polygon &footprint, const Vec2d &half_extent)
{
    Points points;
    points.reserve(footprint.points.size() * 4);
    const coord_t x = scale_(half_extent.x()), y = scale_(half_extent.y());
    for (const Point &point : footprint.points)
        for (int sx : {-1, 1})
            for (int sy : {-1, 1})
                points.emplace_back(point.x() + sx * x, point.y() + sy * y);
    return Geometry::convex_hull(points);
}

double SequentialGantryGeometry::conservative_clearance_radius() const
{
    double radius = 0.;
    for (const SequentialGantrySlice &slice : slices) {
        if (slice.is_box)
            continue;
        for (const Polygon &polygon : slice.polygons)
            for (const Point &point : polygon.points)
                radius = std::max(radius, unscale_(point.cast<double>().norm()));
    }
    return radius;
}

double SequentialGantryGeometry::maximum_xy_reach(double maximum_height) const
{
    double radius = 0.;
    for (const SequentialGantrySlice &slice : slices) {
        if (slice.height > maximum_height)
            continue;
        for (const Polygon &polygon : slice.polygons)
            for (const Point &point : polygon.points)
                radius = std::max(radius, unscale_(point.cast<double>().norm()));
    }
    return radius;
}

void SequentialGantryGeometry::set_nozzle_tip_diameter(double diameter)
{
    if (diameter <= 0.)
        return;

    const Polygon nozzle_tip = make_circle(scale_(0.5 * diameter), scale_(0.02));
    bool replaced = false;
    for (SequentialGantrySlice &slice : slices) {
        if (std::abs(slice.height) > EPSILON)
            continue;
        // Bundled sequential-arrangement data intentionally uses a very
        // conservative whole-toolhead footprint at the deposition plane.
        // Non-planar clearance needs the physical nozzle tip there; the
        // original higher slices still model the heater block and gantry.
        slice.is_box = false;
        slice.polygons = {nozzle_tip};
        replaced = true;
    }
    if (!replaced)
        slices.insert(slices.begin(), {0., false, {nozzle_tip}});
}

double SequentialGantryGeometry::first_box_height() const
{
    double height = std::numeric_limits<double>::max();
    for (const SequentialGantrySlice &slice : slices)
        if (slice.is_box)
            height = std::min(height, slice.height);
    return height == std::numeric_limits<double>::max() ? 0. : height;
}

std::string SequentialGantryGeometry::validation_error() const
{
    if (slices.empty())
        return "gantry geometry contains no usable collision slices";
    double previous_height = -EPSILON;
    for (const SequentialGantrySlice &slice : slices) {
        if (!std::isfinite(slice.height) || slice.height < 0.)
            return "gantry slice heights must be finite and non-negative";
        if (slice.height + EPSILON < previous_height)
            return "gantry slices must be ordered by height";
        previous_height = slice.height;
        if (slice.polygons.empty())
            return "gantry slice contains no polygons";
        for (const Polygon &polygon : slice.polygons) {
            if (polygon.points.size() < 3 || std::abs(polygon.area()) <= 1.)
                return "gantry slice contains a degenerate polygon";
        }
    }
    return {};
}

SequentialGantryGeometry process_sequential_gantry_model(
    const std::string &serialized_path, double band_height)
{
    SequentialGantryGeometry geometry;
    const fs::path path = resolve_geometry_path(serialized_path);
    geometry.model_path = path.string();
    if (serialized_path.empty() || !fs::exists(path) || !fs::is_regular_file(path))
        return geometry;

    band_height = std::clamp(band_height, 0.25, 5.);
    struct CachedGeometry {
        std::time_t stamp {};
        double band_height {};
        SequentialGantryGeometry geometry;
    };
    static std::mutex cache_mutex;
    static std::unordered_map<std::string, CachedGeometry> cache;
    const std::time_t stamp = fs::last_write_time(path);
    {
        std::lock_guard<std::mutex> lock(cache_mutex);
        const auto found = cache.find(path.string());
        if (found != cache.end() && found->second.stamp == stamp &&
            std::abs(found->second.band_height - band_height) <= EPSILON)
            return found->second.geometry;
    }

    TriangleMesh mesh;
    if (!mesh.ReadSTLFile(path.string().c_str(), true) || mesh.empty())
        return geometry;
    const BoundingBoxf3 bbox = mesh.bounding_box();
    if (!bbox.defined || !std::isfinite(bbox.min.z()) || !std::isfinite(bbox.max.z()) ||
        bbox.max.z() - bbox.min.z() <= EPSILON)
        return geometry;

    const double minimum_z = bbox.min.z();
    const double height = bbox.max.z() - minimum_z;
    const size_t band_count = size_t(std::ceil(height / band_height));
    if (band_count == 0 || band_count > 4000)
        return geometry;

    std::vector<double> sample_z;
    sample_z.reserve(band_count);
    for (size_t band = 0; band < band_count; ++band)
        sample_z.emplace_back(minimum_z + std::min(
            height - 1e-4, (double(band) + 0.5) * band_height));
    const std::vector<ExPolygons> center_slices = mesh.slice(sample_z);
    std::vector<Polygons> band_polygons(band_count);
    for (size_t band = 0; band < center_slices.size(); ++band)
        band_polygons[band] = to_polygons(center_slices[band]);

    // A centre cross-section supplies the interior. Adding every triangle's
    // XY projection supplies the swept boundary of the entire slab, including
    // sloped or curved portions between sample planes.
    for (const Vec3i32 &indices : mesh.its.indices) {
        Polygon projection;
        projection.points.reserve(3);
        double triangle_min_z = std::numeric_limits<double>::max();
        double triangle_max_z = std::numeric_limits<double>::lowest();
        for (int vertex = 0; vertex < 3; ++vertex) {
            const Vec3f &point = mesh.its.vertices[size_t(indices[vertex])];
            projection.points.emplace_back(scale_(point.x()), scale_(point.y()));
            triangle_min_z = std::min(triangle_min_z, double(point.z()));
            triangle_max_z = std::max(triangle_max_z, double(point.z()));
        }
        if (std::abs(projection.area()) <= 1.)
            continue;
        if (projection.area() < 0.)
            projection.reverse();
        const size_t first_band = std::min(band_count - 1, size_t(std::max(
            0., std::floor((triangle_min_z - minimum_z) / band_height))));
        const size_t last_band = std::min(band_count - 1, size_t(std::max(
            0., std::floor((triangle_max_z - minimum_z) / band_height))));
        for (size_t band = first_band; band <= last_band; ++band)
            band_polygons[band].push_back(projection);
    }

    geometry.slices.reserve(band_count);
    for (size_t band = 0; band < band_count; ++band) {
        ExPolygons merged = union_ex(band_polygons[band]);
        Polygons polygons = to_polygons(merged);
        if (polygons.empty())
            continue;
        const double lower = double(band) * band_height;
        // Keep the first body band just above the physical nozzle slice. It
        // conservatively represents the complete 0..band_height slab.
        const double slice_height = band == 0 ? std::min(0.1, 0.1 * band_height) : lower;
        geometry.slices.push_back({slice_height, false, std::move(polygons)});
    }
    normalize_geometry(geometry, true);
    // The collision transforms assume the nozzle axis is XY origin. Reject a
    // misplaced model instead of silently producing plausible-looking but
    // unsafe toolpaths. The lowest slab must surround that axis because its
    // lowest Z is defined as the nozzle tip.
    const Point nozzle_axis(0, 0);
    if (!geometry.slices.empty() && std::none_of(
            geometry.slices.front().polygons.begin(),
            geometry.slices.front().polygons.end(),
            [&nozzle_axis](const Polygon &polygon) {
                return polygon.contains(nozzle_axis);
            })) {
        BOOST_LOG_TRIVIAL(warning) << "Gantry model '" << path.string()
                                   << "' is not nozzle-centred at XY origin";
        geometry.slices.clear();
    }
    if (!geometry.validation_error().empty())
        geometry.slices.clear();
    {
        std::lock_guard<std::mutex> lock(cache_mutex);
        cache[path.string()] = {stamp, band_height, geometry};
    }
    return geometry;
}

SequentialGantryGeometry load_sequential_gantry_geometry(const ConfigBase &config)
{
    try {
        if (config.has("sequential_print_gantry_geometry")) {
            const auto *custom_option = config.option<ConfigOptionString>("sequential_print_gantry_geometry");
            const std::string custom = custom_option == nullptr ? std::string() : custom_option->value;
            if (!custom.empty()) {
                SequentialGantryGeometry geometry = load_custom_geometry(custom);
                if (config.has("sequential_print_gantry_model")) {
                    const auto *model_option = config.option<ConfigOptionString>("sequential_print_gantry_model");
                    const std::string model = model_option == nullptr ? std::string() : model_option->value;
                    if (!model.empty())
                        geometry.model_path = model;
                }
                if (geometry.validation_error().empty())
                    return geometry;
                BOOST_LOG_TRIVIAL(warning) << "Ignoring invalid custom gantry geometry: "
                                           << geometry.validation_error();
                return {};
            }
        }

        // An explicitly supplied STL is a user override. Profiles which leave
        // it empty continue to use the curated bundled envelope below.
        if (config.has("sequential_print_gantry_model")) {
            const auto *model_option = config.option<ConfigOptionString>("sequential_print_gantry_model");
            const std::string model = model_option == nullptr ? std::string() : model_option->value;
            if (!model.empty()) {
                if (model.compare(0, 8, "builtin:") == 0) {
                    const fs::path directory = fs::path(resources_dir()) / "data" / "printer_gantries";
                    boost::nowide::ifstream input((directory / "geometries.json").string());
                    pt::ptree root;
                    pt::read_json(input, root);
                    for (const auto &entry : root.get_child("printers"))
                        if (entry.second.get<std::string>("gantry_model_filename", "") == model.substr(8)) {
                            auto geometry = parse_geometry(entry.second, directory);
                            return geometry.validation_error().empty() ? geometry : SequentialGantryGeometry{};
                        }
                    return {};
                }
                SequentialGantryGeometry geometry = process_sequential_gantry_model(model);
                if (geometry.validation_error().empty())
                    return geometry;
                BOOST_LOG_TRIVIAL(warning) << "Unable to process custom gantry model '"
                                           << model << "': " << geometry.validation_error();
                return {};
            }
        }

        const fs::path directory = fs::path(resources_dir()) / "data" / "printer_gantries";
        boost::nowide::ifstream input((directory / "geometries.json").string());
        if (input) {
            pt::ptree root;
            pt::read_json(input, root);
            const auto *notes_option = config.option<ConfigOptionString>("printer_notes");
            const std::string notes = notes_option == nullptr ? std::string() : notes_option->value;
            if (const auto printers = root.get_child_optional("printers")) {
                for (const auto &printer : *printers) {
                    const boost::regex matcher(printer.second.get<std::string>("printer_notes_regex"));
                    if (boost::regex_match(notes, matcher)) {
                        SequentialGantryGeometry geometry = parse_geometry(printer.second, directory);
                        if (geometry.validation_error().empty())
                            return geometry;
                        BOOST_LOG_TRIVIAL(warning) << "Ignoring invalid bundled gantry geometry: "
                                                   << geometry.validation_error();
                        return {};
                    }
                }
            }
        }

    } catch (const std::exception &error) {
        // Invalid optional geometry must not make an otherwise valid machine
        // profile unusable; callers retain the legacy clearance fallback.
        BOOST_LOG_TRIVIAL(warning) << "Unable to load gantry collision geometry: "
                                   << error.what();
    }
    return {};
}

ToolheadClearanceFallback make_nonplanar_clearance_cone(const ConfigBase &config)
{
    ToolheadClearanceFallback fallback;
    if (const auto *diameters = config.option<ConfigOptionFloats>("nozzle_diameter");
        diameters != nullptr && !diameters->values.empty())
        fallback.radius = 0.5 * *std::max_element(diameters->values.begin(), diameters->values.end());
    if (const auto *height = config.option<ConfigOptionFloat>("extruder_clearance_height_to_rod"))
        fallback.height = std::max(0., height->value);
    if (const auto *angle = config.option<ConfigOptionFloat>("nonplanar_toolhead_clearance_angle"))
        fallback.angle_degrees = std::clamp(angle->value, 0., 89.);
    return fallback;
}

namespace {

// Returns the portion of the move for which a horizontal toolhead slice at
// height_offset is strictly below the obstacle top. Touching the deposition
// plane is expected and is therefore not considered a collision.
bool collision_interval(double start_z, double end_z, double height_offset,
                        double obstacle_top_z, double epsilon,
                        double &from, double &to)
{
    from = 0.;
    to   = 1.;
    const double limit_z = obstacle_top_z - epsilon - height_offset;
    const double dz = end_z - start_z;
    if (std::abs(dz) < EPSILON)
        return start_z < limit_z;

    const double crossing = (limit_z - start_z) / dz;
    if (dz > 0.)
        to = std::min(1., crossing);
    else
        from = std::max(0., crossing);
    return from < to && to > 0. && from < 1.;
}

Point segment_point(const Vec3d &start, const Vec3d &end, double t)
{
    return Point::new_scale(start.x() + (end.x() - start.x()) * t,
                            start.y() + (end.y() - start.y()) * t);
}

Polygon swept_polygon(const Polygon &shape, const Point &from, const Point &to)
{
    Points points;
    points.reserve(2 * shape.points.size());
    for (const Point &point : shape.points) {
        points.emplace_back(point + from);
        points.emplace_back(point + to);
    }
    return Geometry::convex_hull(std::move(points));
}

Polygons swept_band(const Polygons &shapes, const Point &from, const Point &to)
{
    // Sweeping a filled region is the union of its endpoint regions and the
    // swept boundary edges. Unlike an endpoint convex hull, this preserves
    // concavities and holes which remain open throughout the move. Keep signed
    // endpoint contours together; hole boundaries sweep occupied strips too.
    Polygons pieces;
    for (const Polygon &shape : shapes) {
        Polygon first = shape;
        first.translate(from);
        pieces.push_back(std::move(first));
        if (from == to)
            continue;
        Polygon last = shape;
        last.translate(to);
        pieces.push_back(std::move(last));
        for (const Line &edge : shape.lines()) {
            Polygon strip = Geometry::convex_hull(Points{
                edge.a + from, edge.b + from, edge.a + to, edge.b + to});
            if (strip.points.size() >= 3 && std::abs(strip.area()) > 0.)
                pieces.push_back(std::move(strip));
        }
    }
    return union_(pieces);
}

bool overlaps_obstacle(Polygon swept, const PrintedToolpathObstacle &obstacle,
                       double xy_clearance)
{
    BoundingBox swept_bbox = get_extents(swept.points);
    if (xy_clearance > 0.)
        swept_bbox.offset(scale_(xy_clearance));
    if (obstacle.bbox.defined && !swept_bbox.overlap(obstacle.bbox))
        return false;

    Polygons envelope;
    if (xy_clearance > 0.)
        envelope = offset(swept, float(scale_(xy_clearance)), jtRound);
    else
        envelope.emplace_back(std::move(swept));
    // Discard remote vertices only outside the complete query envelope's
    // bounding box. The final Boolean and its fill rule remain unchanged.
    return !intersection_clipped(envelope, obstacle.footprint()).empty();
}

bool segment_bbox_overlaps(const Point &a, const Point &b, const BoundingBox &box)
{
    return std::min(a.x(), b.x()) <= box.max.x() && std::max(a.x(), b.x()) >= box.min.x() &&
           std::min(a.y(), b.y()) <= box.max.y() && std::max(a.y(), b.y()) >= box.min.y();
}

bool swept_polygon_overlaps_centerline(const Polygon &swept,
                                       const PrintedToolpathObstacle &obstacle,
                                       double xy_clearance, bool check_containment = true)
{
    if (obstacle.centerline.points.size() < 2 || obstacle.line_width <= 0.)
        return false;

    const coord_t clearance = scale_(0.5 * obstacle.line_width + xy_clearance);
    const double clearance_squared = double(clearance) * double(clearance);
    BoundingBox swept_bbox = get_extents(swept.points);
    swept_bbox.offset(clearance);
    // Long native walls frequently overlap a tiny sweep only in their
    // aggregate bbox. Walk the stored vertices directly; constructing two
    // line arrays and a heap-allocated point pair per segment dominates that
    // case. Closed sweep, open bead, same inclusive bbox and line predicates.
    const auto &points = obstacle.centerline.points;
    for (size_t i = 1; i < points.size(); ++i) {
        const Line printed(points[i - 1], points[i]);
        if (!segment_bbox_overlaps(printed.a, printed.b, swept_bbox))
            continue;
        if (check_containment && (swept.contains(printed.a) || swept.contains(printed.b)))
            return true;
        for (size_t j = 0; j < swept.points.size(); ++j) {
            const Line edge(j == 0 ? swept.points.back() : swept.points[j - 1], swept.points[j]);
            Point intersection_point;
            if (edge.intersection(printed, &intersection_point) ||
                std::min({edge.distance_to_squared(printed.a),
                          edge.distance_to_squared(printed.b),
                          printed.distance_to_squared(edge.a),
                          printed.distance_to_squared(edge.b)}) <= clearance_squared)
                return true;
        }
    }
    return false;
}

BoundingBox swept_bbox(const BoundingBox &shape_bbox, const Point &from, const Point &to, double xy_clearance)
{
    BoundingBox swept;
    swept.merge(shape_bbox.min + from);
    swept.merge(shape_bbox.max + from);
    swept.merge(shape_bbox.min + to);
    swept.merge(shape_bbox.max + to);
    if (xy_clearance > 0.)
        swept.offset(scale_(xy_clearance));
    return swept;
}

bool swept_bbox_overlaps(const Polygon &shape, const Point &from, const Point &to,
                         const PrintedToolpathObstacle &obstacle, double xy_clearance)
{
    return !obstacle.bbox.defined || swept_bbox(get_extents(shape.points), from, to, xy_clearance).overlap(obstacle.bbox);
}

template<class Obstacles> const PrintedToolpathObstacle &obstacle_at(
    const Obstacles &obstacles, size_t index)
{
    if constexpr (std::is_pointer_v<typename Obstacles::value_type>)
        return *obstacles[index];
    else
        return obstacles[index];
}

double conservative_obstacle_top(const PrintedToolpathObstacle &obstacle)
{
    double top = obstacle.top_z;
    for (double z : obstacle.centerline_z)
        if (std::isfinite(z))
            top = std::max(top, z);
    return top;
}

// For a straight travel and a straight deposited bead, both XY positions and
// heights are affine in their respective parameters (t,s). Clip the unit
// parameter square by bead_z(s) > tool_z(t)+slice_height. Its affine image is
// exactly the set of relative XY positions where material is above this slice.
// This retains the actual slope, rather than raising the downhill endpoint to
// the segment's maximum Z. At most five vertices are needed per bead segment.
bool sloped_bead_overlaps_slice(const Vec3d &start, const Vec3d &end,
    const SequentialGantrySlice &slice, const BoundingBox &band_bounds, const PrintedToolpathObstacle &obstacle,
    double vertical_epsilon, double xy_clearance)
{
    const double reach = scale_(0.5 * obstacle.line_width + xy_clearance) + 2.;
    const double reach_squared = reach * reach;
    const Vec2d travel_min = start.head<2>().cwiseMin(end.head<2>()) / SCALING_FACTOR;
    const Vec2d travel_max = start.head<2>().cwiseMax(end.head<2>()) / SCALING_FACTOR;
    for (size_t segment = 1; segment < obstacle.centerline.points.size(); ++segment) {
        // The full parameter square lies below the contact plane when
        // even the higher bead endpoint is below the lowest tool pose.
        if (vertical_epsilon >= 0. && std::isfinite(vertical_epsilon) &&
            std::min(start.z(), end.z()) + slice.height + vertical_epsilon >
                std::max(obstacle.centerline_z[segment - 1], obstacle.centerline_z[segment]) + EPSILON)
            continue;
        // The obstacle's aggregate bbox may span an entire contour. Reject
        // remote individual segments before constructing their affine contact
        // polygon. The complete relative-XY rectangle contains every clipped
        // parameter value, including descending moves. Extra grid units retain
        // rounding/contact equality in the unchanged narrowphase below.
        if (band_bounds.defined && std::isfinite(reach) && reach >= 0.) {
            bool separated = false;
            for (int axis = 0; axis < 2; ++axis) {
                const double low = double(std::min(obstacle.centerline.points[segment - 1][axis],
                                                  obstacle.centerline.points[segment][axis])) - travel_max[axis];
                const double high = double(std::max(obstacle.centerline.points[segment - 1][axis],
                                                   obstacle.centerline.points[segment][axis])) - travel_min[axis];
                if (low > double(band_bounds.max[axis]) + reach + 2. ||
                    high < double(band_bounds.min[axis]) - reach - 2.) {
                    separated = true;
                    break;
                }
            }
            if (separated) continue;
        }
        const double z0 = obstacle.centerline_z[segment - 1];
        const double dz = obstacle.centerline_z[segment] - z0;
        const auto above = [&](const Vec2d &parameter) {
            return z0 + parameter.y() * dz - start.z() -
                parameter.x() * (end.z() - start.z()) - slice.height - vertical_epsilon;
        };
        const std::array<Vec2d, 4> square{{{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}}};
        if (std::none_of(square.begin(), square.end(), [&](const Vec2d &p) { return above(p) > 0.; }))
            continue;
        Points relative;
        relative.reserve(6);
        const Vec2d bead_start = obstacle.centerline.points[segment - 1].cast<double>() * SCALING_FACTOR;
        const Vec2d bead_end = obstacle.centerline.points[segment].cast<double>() * SCALING_FACTOR;
        const auto append = [&](const Vec2d &parameter) {
            relative.emplace_back(Point::new_scale(bead_start + parameter.y() * (bead_end - bead_start) -
                start.head<2>() - parameter.x() * (end.head<2>() - start.head<2>())));
        };
        for (size_t i = 0; i < square.size(); ++i) {
            const Vec2d &a = square[i], &b = square[(i + 1) % square.size()];
            const double da = above(a), db = above(b);
            if (da >= 0.)
                append(a);
            if ((da < 0.) != (db < 0.))
                append(a + (da / (da - db)) * (b - a));
        }
        Polygon envelope = Geometry::convex_hull(relative);
        if (envelope.points.empty())
            envelope.points = std::move(relative);
        if (envelope.points.empty())
            continue;
        // Conversion to integer XY truncates each coordinate by less than one
        // grid unit. Two units bound the resulting Euclidean error; this does
        // not change the vertical contact tolerance or the physical geometry.
        if (std::any_of(envelope.points.begin(), envelope.points.end(), [&](const Point &p) {
                int winding = 0;
                for (const Polygon &shape : slice.polygons)
                    if (shape.contains(p)) winding += shape.area() < 0. ? -1 : 1;
                return winding != 0;
            }))
            return true;
        const BoundingBox envelope_bounds = get_extents(envelope.points);
        for (const Polygon &shape : slice.polygons) {
            if (envelope.points.size() >= 3 && std::any_of(shape.points.begin(), shape.points.end(),
                    [&](const Point &p) { return envelope_bounds.contains(p) && envelope.contains(p); }))
                return true;
            for (size_t i = 0; i < envelope.points.size(); ++i) {
                const Line relative_edge(envelope.points[i], envelope.points[(i + 1) % envelope.points.size()]);
                for (size_t j = 0; j < shape.points.size(); ++j) {
                    const Line edge(shape.points[j], shape.points[j + 1 < shape.points.size() ? j + 1 : 0]);
                    // Axis separation is a lower bound on segment distance.
                    // Keep equality (round-bead contact) and all uncertain
                    // bounds in the unchanged exact predicate below.
                    bool separated = false;
                    if (std::isfinite(reach) && reach >= 0.)
                        for (int axis = 0; axis < 2; ++axis) {
                            const double gap = std::max(
                                double(std::min(edge.a[axis], edge.b[axis])) -
                                    double(std::max(relative_edge.a[axis], relative_edge.b[axis])),
                                double(std::min(relative_edge.a[axis], relative_edge.b[axis])) -
                                    double(std::max(edge.a[axis], edge.b[axis])));
                            if (gap > reach) { separated = true; break; }
                        }
                    if (separated)
                        continue;
                    Point crossing;
                    if (edge.intersection(relative_edge, &crossing) ||
                        std::min({edge.distance_to_squared(relative_edge.a), edge.distance_to_squared(relative_edge.b),
                                  relative_edge.distance_to_squared(edge.a), relative_edge.distance_to_squared(edge.b)}) <= reach_squared)
                        return true;
                }
            }
        }
    }
    return false;
}

template<class Obstacles>
ToolheadCollision check_toolhead_clearance_impl(
    const Vec3d                              &start,
    const Vec3d                              &end,
    const SequentialGantryGeometry           &gantry,
    const Obstacles                          &obstacles,
    const ToolheadClearanceFallback          &fallback,
    double                                    vertical_epsilon,
    double                                    xy_clearance,
    double                                    nozzle_contact = -1.)
{
    if (obstacles.empty()) return {};
    if (!gantry.empty()) {
        // Public callers may supply unsorted geometry. Prove ordering once per
        // query before bounding each obstacle's reachable band prefix; retain
        // the original order and indices in every exact collision result.
        bool ordered_heights = start.allFinite() && end.allFinite() &&
            std::isfinite(vertical_epsilon) && vertical_epsilon >= 0.;
        double previous_height = -std::numeric_limits<double>::infinity();
        for (const auto &slice : gantry.slices) {
            if (!std::isfinite(slice.height) || slice.height < previous_height) {
                ordered_heights = false;
                break;
            }
            previous_height = slice.height;
        }
        const double minimum_z = std::min(start.z(), end.z());
        // Most nozzle bands are convex. Classify lazily, once per reached band
        // rather than once per printed obstacle, and retain their cheap sweep.
        std::vector<int> convex_bands(gantry.slices.size(), -1);
        struct BandBounds { BoundingBox local, full_sweep; };
        std::vector<BandBounds> band_bounds;
        // Nearby beads on the same layer usually clip a travel to exactly
        // the same interval. A concave toolhead band's signed polygon union
        // is expensive; reuse the last one per band for this move only.
        // Compare both clipped endpoints because a taller obstacle may see
        // more of a rising leg (or the opposite end of a descending leg).
        struct BandSweep {
            Point from{0, 0}, to{0, 0};
            Polygons polygons;
        };
        std::vector<BandSweep> sweeps;
        const auto sweep_for = [&](size_t i, const Point &from, const Point &to) -> const Polygons & {
            if (sweeps.size() <= i) sweeps.resize(i + 1);
            auto &sweep = sweeps[i];
            if (sweep.polygons.empty() || sweep.from != from || sweep.to != to)
                sweep = {from, to, swept_band(gantry.slices[i].polygons, from, to)};
            return sweep.polygons;
        };
        const auto bounds_for = [&](size_t i) -> BandBounds & {
            if (band_bounds.size() <= i) band_bounds.resize(i + 1);
            auto &bounds = band_bounds[i];
            if (!bounds.local.defined) bounds.local = get_extents(gantry.slices[i].polygons);
            return bounds;
        };
        for (size_t obstacle_idx = 0; obstacle_idx < obstacles.size(); ++obstacle_idx) {
            const PrintedToolpathObstacle &obstacle = obstacle_at(obstacles, obstacle_idx);
            if (obstacle.empty())
                continue;
            if (!std::isfinite(obstacle.top_z) || !std::isfinite(obstacle.line_width))
                return {ToolheadCollisionType::GantryGeometry, obstacle_idx, 0};
            const double conservative_top = conservative_obstacle_top(obstacle);
            const bool sloped = std::isfinite(obstacle.line_width) && obstacle.line_width > 0. &&
                obstacle.centerline.points.size() >= 2 && start.allFinite() && end.allFinite() &&
                std::isfinite(xy_clearance) &&
                obstacle.centerline_z.size() == obstacle.centerline.points.size() &&
                !obstacle.centerline_z.empty() &&
                std::all_of(obstacle.centerline_z.begin(), obstacle.centerline_z.end(),
                    [](double z) { return std::isfinite(z); }) &&
                *std::max_element(obstacle.centerline_z.begin(), obstacle.centerline_z.end()) == obstacle.top_z;
            const size_t band_count = ordered_heights ? size_t(std::partition_point(
                gantry.slices.begin(), gantry.slices.end(), [&](const SequentialGantrySlice &slice) {
                    return minimum_z + slice.height <= conservative_top + EPSILON;
                }) - gantry.slices.begin()) : gantry.slices.size();
            for (size_t slice_idx = 0; slice_idx < band_count; ++slice_idx) {
                const SequentialGantrySlice &slice = gantry.slices[slice_idx];
                const double slice_epsilon = nozzle_contact >= 0. && slice.height <= EPSILON ?
                    std::max(vertical_epsilon, nozzle_contact) : vertical_epsilon;
                if (sloped) {
                    // Reject only complete conservative envelopes. The exact
                    // affine bead test below remains responsible for contact.
                    if (slice_epsilon >= 0. && std::isfinite(slice_epsilon) &&
                        minimum_z + slice.height + slice_epsilon > conservative_top + EPSILON)
                        continue;
                    auto &bounds = bounds_for(slice_idx);
                    if (xy_clearance >= 0. && obstacle.bbox.defined) {
                        // Unlike clipped planar travel, every sloped broadphase
                        // uses the same complete move. Keep two units for the
                        // relative-XY rounding and one for the bead's bbox.
                        const double margin = xy_clearance + 3. * SCALING_FACTOR;
                        if (!bounds.full_sweep.defined && bounds.local.defined)
                            bounds.full_sweep = swept_bbox(bounds.local, segment_point(start, end, 0.),
                                                           segment_point(start, end, 1.), margin);
                        if (bounds.full_sweep.defined && !bounds.full_sweep.overlap(obstacle.bbox)) continue;
                        if (slice.polygons.size() != 1 || !bounds.full_sweep.defined) {
                            const Point from_xy = segment_point(start, end, 0.);
                            const Point to_xy = segment_point(start, end, 1.);
                            if (std::none_of(slice.polygons.begin(), slice.polygons.end(), [&](const Polygon &polygon) {
                                    return swept_bbox_overlaps(polygon, from_xy, to_xy, obstacle, margin);
                                }))
                                continue;
                        }
                    }
                    if (sloped_bead_overlaps_slice(start, end, slice, bounds.local, obstacle, slice_epsilon, xy_clearance))
                        return {ToolheadCollisionType::GantryGeometry, obstacle_idx, slice_idx};
                    continue;
                }
                double from = 0., to = 0.;
                if (!collision_interval(start.z(), end.z(), slice.height,
                                        conservative_top, slice_epsilon, from, to))
                    continue;
                const Point from_xy = segment_point(start, end, std::max(0., from));
                const Point to_xy   = segment_point(start, end, std::min(1., to));
                if (convex_bands[slice_idx] < 0)
                    convex_bands[slice_idx] = std::all_of(slice.polygons.begin(), slice.polygons.end(),
                        [](const Polygon &polygon) { return polygon.area() > 0. && polygon_is_convex(polygon); });
                if (!convex_bands[slice_idx]) {
                    if (std::none_of(slice.polygons.begin(), slice.polygons.end(), [&](const Polygon &polygon) {
                            return swept_bbox_overlaps(polygon, from_xy, to_xy, obstacle, xy_clearance);
                        }))
                        continue;
                    const auto &points = obstacle.centerline.points;
                    if (points.size() >= 2 && obstacle.line_width > 0.) {
                        // A long perimeter may surround, but never approach,
                        // a small sweep. Avoid constructing an exact polygon
                        // union until at least one bead can reach its bounds.
                        BoundingBox reach = bounds_for(slice_idx).local;
                        reach.min += from_xy.cwiseMin(to_xy);
                        reach.max += from_xy.cwiseMax(to_xy);
                        reach.offset(scale_(0.5 * obstacle.line_width + std::abs(xy_clearance)) + 3);
                        if (std::adjacent_find(points.begin(), points.end(), [&](const Point &a, const Point &b) {
                                return segment_bbox_overlaps(a, b, reach);
                            }) == points.end())
                            continue;
                        const Polygons &envelope = sweep_for(slice_idx, from_xy, to_xy);
                        // Retain the analytic round-bead distance test, rather
                        // than replacing its capsule with a tessellated offset.
                        // Containment must consider holes as part of the band;
                        // distance to any contour boundary remains occupied.
                        if (std::any_of(points.begin(), points.end(),
                                [&](const Point &point) { return reach.contains(point) && contains(envelope, point); }) ||
                            std::any_of(envelope.begin(), envelope.end(), [&](const Polygon &polygon) {
                                return swept_polygon_overlaps_centerline(polygon, obstacle, xy_clearance, false);
                            }))
                            return {ToolheadCollisionType::GantryGeometry, obstacle_idx, slice_idx};
                        continue;
                    }
                    const Polygons &envelope = sweep_for(slice_idx, from_xy, to_xy);
                    Polygons expanded;
                    if (xy_clearance > 0.) expanded = offset(envelope, float(scale_(xy_clearance)), jtRound);
                    if (!intersection_clipped(xy_clearance > 0. ? expanded : envelope, obstacle.footprint()).empty())
                        return {ToolheadCollisionType::GantryGeometry, obstacle_idx, slice_idx};
                    continue;
                }
                for (const Polygon &polygon : slice.polygons)
                    if (swept_bbox_overlaps(polygon, from_xy, to_xy, obstacle,
                                            xy_clearance)) {
                        const Polygon swept = swept_polygon(polygon, from_xy, to_xy);
                        const bool overlaps = obstacle.centerline.points.size() >= 2 && obstacle.line_width > 0. ?
                            swept_polygon_overlaps_centerline(swept, obstacle, xy_clearance) :
                            overlaps_obstacle(swept, obstacle, xy_clearance);
                        if (overlaps)
                            return {ToolheadCollisionType::GantryGeometry, obstacle_idx, slice_idx};
                    }
            }
        }
        return {};
    }

    if (fallback.radius <= 0. || fallback.height <= 0.)
        return {};

    const double angle = std::clamp(fallback.angle_degrees, 0., 89.) * PI / 180.;
    for (size_t obstacle_idx = 0; obstacle_idx < obstacles.size(); ++obstacle_idx) {
        const PrintedToolpathObstacle &obstacle = obstacle_at(obstacles, obstacle_idx);
        if (obstacle.empty())
            continue;
        if (!std::isfinite(obstacle.top_z) || !std::isfinite(obstacle.line_width))
            return {ToolheadCollisionType::FallbackEnvelope, obstacle_idx, size_t(-1)};
        const double conservative_top = conservative_obstacle_top(obstacle);
        double from = 0., to = 0.;
        if (!collision_interval(start.z(), end.z(), 0., conservative_top,
                                vertical_epsilon, from, to))
            continue;

        from = std::max(0., from);
        to   = std::min(1., to);
        const double z_from = start.z() + (end.z() - start.z()) * from;
        const double z_to   = start.z() + (end.z() - start.z()) * to;
        const double relative_height = std::clamp(
            conservative_top - std::min(z_from, z_to), 0., fallback.height);
        const double radius = fallback.radius + relative_height * std::tan(angle) + xy_clearance;
        BoundingBox centerline_bbox(Points{segment_point(start, end, from),
                                           segment_point(start, end, to)});
        centerline_bbox.offset(scale_(radius));
        if (obstacle.bbox.defined && !centerline_bbox.overlap(obstacle.bbox))
            continue;
        Polyline centerline({segment_point(start, end, from), segment_point(start, end, to)});
        if (obstacle.centerline.points.size() >= 2 && obstacle.line_width > 0.) {
            const Line move(centerline.points.front(), centerline.points.back());
            const double collision_distance = scale_(radius + 0.5 * obstacle.line_width);
            const double collision_distance_squared = collision_distance * collision_distance;
            for (const Line &printed : obstacle.centerline.lines()) {
                Point intersection_point;
                if (move.intersection(printed, &intersection_point) ||
                    std::min({move.distance_to_squared(printed.a),
                              move.distance_to_squared(printed.b),
                              printed.distance_to_squared(move.a),
                              printed.distance_to_squared(move.b)}) < collision_distance_squared)
                    return {ToolheadCollisionType::FallbackEnvelope, obstacle_idx, size_t(-1)};
            }
            continue;
        }
        const Polygons envelope = offset(centerline, float(scale_(radius)), jtRound,
                                         DefaultLineMiterLimit, Slic3r::etOpenRound);
        if (!intersection(envelope, obstacle.footprint()).empty())
            return {ToolheadCollisionType::FallbackEnvelope, obstacle_idx, size_t(-1)};
    }
    return {};
}

template<class Obstacles>
ToolheadCollision check_toolpath_clearance_impl(
    const std::vector<Vec3d>                  &points,
    const SequentialGantryGeometry            &gantry,
    const Obstacles                            &obstacles,
    const ToolheadClearanceFallback           &fallback,
    double                                     vertical_epsilon,
    double                                     xy_clearance)
{
    if (points.size() < 2)
        return {};
    for (size_t idx = 1; idx < points.size(); ++idx) {
        ToolheadCollision collision = check_toolhead_clearance_impl(
            points[idx - 1], points[idx], gantry, obstacles, fallback,
            vertical_epsilon, xy_clearance);
        if (collision)
            return collision;
    }
    return {};
}

} // namespace

ToolheadCollision check_nonplanar_deposition_clearance(
    const Vec3d &start, const Vec3d &end, const SequentialGantryGeometry &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles, double layer_height)
{
    if (gantry.empty() || !start.allFinite() || !end.allFinite() || !std::isfinite(layer_height) || layer_height <= 0.)
        return {ToolheadCollisionType::GantryGeometry, 0, 0};
    return check_toolhead_clearance_impl(start, end, gantry, obstacles, {}, 1e-4, 0.,
        std::min(0.04, layer_height));
}

ToolheadCollision check_nonplanar_deposition_clearance(
    const Vec3d &start, const Vec3d &end, const SequentialGantryGeometry &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles, double layer_height)
{
    if (gantry.empty() || !start.allFinite() || !end.allFinite() || !std::isfinite(layer_height) || layer_height <= 0.)
        return {ToolheadCollisionType::GantryGeometry, 0, 0};
    return check_toolhead_clearance_impl(start, end, gantry, obstacles, {}, 1e-4, 0.,
        std::min(0.04, layer_height));
}

ToolheadCollision check_toolpath_self_clearance(
    const std::vector<Vec3d> &points, double line_width,
    const SequentialGantryGeometry &gantry, double layer_height,
    size_t *collision_segment, const std::function<void()> &throw_if_canceled)
{
    return NonplanarSelfClearance(gantry).check(points, line_width, layer_height, collision_segment, throw_if_canceled);
}

NonplanarSelfClearance::NonplanarSelfClearance(const SequentialGantryGeometry &geometry) : gantry(geometry)
{
    // Leave arithmetic headroom for bead inflation, toolhead translation and
    // relative-coordinate envelopes before any conversion to scaled integers.
    // This is a representation limit, not a printer-size restriction.
    const coord_t coordinate_limit = std::numeric_limits<coord_t>::max() / 16;
    for (const auto &slice : gantry.slices)
        for (const Polygon &polygon : slice.polygons)
            for (const Point &point : polygon.points)
                if (point.x() <= -coordinate_limit || point.x() >= coordinate_limit ||
                    point.y() <= -coordinate_limit || point.y() >= coordinate_limit)
                    return;
    if (!gantry.validation_error().empty()) return;
    band_bounds.reserve(gantry.slices.size());
    cumulative_reach.reserve(gantry.slices.size());
    double radius = 0.;
    for (const auto &slice : gantry.slices) {
        BoundingBox bounds;
        for (const Polygon &polygon : slice.polygons) {
            bounds.merge(get_extents(polygon.points));
            for (const Point &point : polygon.points)
                radius = std::max(radius, unscale_(point.cast<double>().norm()));
        }
        band_bounds.push_back(bounds);
        cumulative_reach.push_back(radius);
    }
    // Validation tolerates a tiny height inversion; binary search cannot.
    if (!std::is_sorted(gantry.slices.begin(), gantry.slices.end(),
                        [](const auto &a, const auto &b) { return a.height < b.height; }))
        cumulative_reach.clear();
}

double NonplanarSelfClearance::maximum_xy_reach(double height) const
{
    if (cumulative_reach.empty() || !std::isfinite(height)) return gantry.maximum_xy_reach(height);
    const auto end = std::upper_bound(gantry.slices.begin(), gantry.slices.end(), height,
        [](double z, const auto &slice) { return z < slice.height; });
    return end == gantry.slices.begin() ? 0. : cumulative_reach[size_t(end - gantry.slices.begin()) - 1];
}

ToolheadCollision NonplanarSelfClearance::check(
    const std::vector<Vec3d> &points, double line_width, double layer_height,
    size_t *collision_segment, const std::function<void()> &throw_if_canceled) const
{
    if (collision_segment != nullptr) *collision_segment = 0;
    const double coordinate_limit_mm = unscale_(double(std::numeric_limits<coord_t>::max() / 16));
    if (band_bounds.empty() || !std::isfinite(line_width) || line_width <= 0. ||
        0.5 * line_width >= coordinate_limit_mm ||
        !std::isfinite(layer_height) || layer_height <= 0. ||
        std::any_of(points.begin(), points.end(), [coordinate_limit_mm](const Vec3d &p) {
            return !p.allFinite() || std::abs(p.x()) >= coordinate_limit_mm || std::abs(p.y()) >= coordinate_limit_mm;
        }))
        return {ToolheadCollisionType::GantryGeometry, 0, 0};
    if (points.size() < 2) return {};
    double prefix_top = points.front().z();
    std::vector<PrintedToolpathObstacle> prefix;
    std::vector<const PrintedToolpathObstacle *> candidates;
    for (size_t end = 1; end < points.size(); ++end) {
        if (throw_if_canceled) throw_if_canceled();
        // A validated gantry has no negative-height bands. Keeping this bound
        // exact also avoids constructing thousands of obstacles on flat paths.
        const bool descending = points[end].z() < points[end - 1].z();
        if (descending || (end > 1 && prefix_top > std::min(points[end - 1].z(), points[end].z()))) {
            // For a descending affine segment, obstacle_z(s) > nozzle_z(t)
            // plus any nonnegative band/contact allowance implies s < t.
            // Testing its full sloped bead therefore includes exactly its
            // already deposited part, never future material farther downhill.
            const size_t prefix_count = descending ? end : end - 1;
            while (prefix.size() < prefix_count) {
                const size_t first = prefix.size();
                prefix.push_back(make_printed_toolpath_obstacle({points[first], points[first + 1]}, line_width));
            }
            const double minimum_z = std::min(points[end - 1].z(), points[end].z());
            BoundingBox query;
            const Point from = segment_point(points[end - 1], points[end], 0.);
            const Point to = segment_point(points[end - 1], points[end], 1.);
            for (size_t band = 0; band < gantry.slices.size(); ++band) {
                if (minimum_z + gantry.slices[band].height > prefix_top + EPSILON) continue;
                const BoundingBox &bounds = band_bounds[band];
                query.merge(bounds.min + from);
                query.merge(bounds.max + from);
                query.merge(bounds.min + to);
                query.merge(bounds.max + to);
            }
            // Bead bboxes already include half the deposited width. Match
            // the exact sloped check's conservative integer-rounding guard.
            if (query.defined) query.offset(3);
            candidates.clear();
            for (const auto &bead : prefix) {
                if (minimum_z > bead.top_z + EPSILON) continue;
                if (!query.defined || (bead.bbox.defined && !query.overlap(bead.bbox))) continue;
                candidates.push_back(&bead);
            }
            auto collision = check_nonplanar_deposition_clearance(
                points[end - 1], points[end], gantry, candidates, layer_height);
            if (collision) {
                // A synthetic invalid-geometry result has no candidate to map.
                // Keep segment zero so callers reject the whole path rather
                // than attempting a local repair with an invented index.
                if (collision.obstacle_index >= candidates.size())
                    return {collision.type, 0, collision.slice_index};
                collision.obstacle_index = size_t(candidates[collision.obstacle_index] - prefix.data());
                if (collision_segment != nullptr) *collision_segment = end;
                return collision;
            }
        }
        prefix_top = std::max(prefix_top, points[end].z());
    }
    return {};
}

ToolheadCollision check_toolhead_clearance(
    const Vec3d                              &start,
    const Vec3d                              &end,
    const SequentialGantryGeometry           &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles,
    const ToolheadClearanceFallback          &fallback,
    double                                    vertical_epsilon,
    double                                    xy_clearance)
{
    return check_toolhead_clearance_impl(start, end, gantry, obstacles, fallback,
                                         vertical_epsilon, xy_clearance);
}

ToolheadCollision check_nonplanar_departure_clearance(
    const Vec3d &start, const Vec3d &end, const Vec3d &validated_endpoint,
    const SequentialGantryGeometry &gantry, const std::vector<PrintedToolpathObstacle> &obstacles,
    double layer_height)
{
    if (!start.allFinite() || !end.allFinite() || !validated_endpoint.allFinite())
        return {ToolheadCollisionType::GantryGeometry, 0, 0};
    if ((start - validated_endpoint).norm() <= 1e-6 &&
        (start.head<2>() - end.head<2>()).norm() <= 1e-6 && end.z() > start.z())
        return check_nonplanar_deposition_clearance(start, end, gantry, obstacles, layer_height);
    return check_toolhead_clearance(start, end, gantry, obstacles);
}

ToolheadCollision check_nonplanar_departure_clearance(
    const Vec3d &start, const Vec3d &end, const Vec3d &validated_endpoint,
    const SequentialGantryGeometry &gantry, const std::vector<const PrintedToolpathObstacle *> &obstacles,
    double layer_height)
{
    if (!start.allFinite() || !end.allFinite() || !validated_endpoint.allFinite())
        return {ToolheadCollisionType::GantryGeometry, 0, 0};
    if ((start - validated_endpoint).norm() <= 1e-6 &&
        (start.head<2>() - end.head<2>()).norm() <= 1e-6 && end.z() > start.z())
        return check_nonplanar_deposition_clearance(start, end, gantry, obstacles, layer_height);
    return check_toolhead_clearance(start, end, gantry, obstacles);
}

ToolheadCollision check_toolhead_clearance(
    const Vec3d                              &start,
    const Vec3d                              &end,
    const SequentialGantryGeometry           &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles,
    const ToolheadClearanceFallback          &fallback,
    double                                    vertical_epsilon,
    double                                    xy_clearance)
{
    return check_toolhead_clearance_impl(start, end, gantry, obstacles, fallback,
                                         vertical_epsilon, xy_clearance);
}

ToolheadCollision check_toolpath_clearance(
    const std::vector<Vec3d>                  &points,
    const SequentialGantryGeometry            &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles,
    const ToolheadClearanceFallback           &fallback,
    double                                     vertical_epsilon,
    double                                     xy_clearance)
{
    return check_toolpath_clearance_impl(points, gantry, obstacles, fallback,
                                         vertical_epsilon, xy_clearance);
}

ToolheadCollision check_toolpath_clearance(
    const std::vector<Vec3d>              &points,
    const SequentialGantryGeometry        &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles,
    const ToolheadClearanceFallback       &fallback,
    double                                 vertical_epsilon,
    double                                 xy_clearance)
{
    return check_toolpath_clearance_impl(points, gantry, obstacles, fallback,
                                         vertical_epsilon, xy_clearance);
}

PrintedToolpathObstacle make_printed_toolpath_obstacle(
    const std::vector<Vec3d> &points,
    double                    line_width)
{
    PrintedToolpathObstacle obstacle;
    if (!std::isfinite(line_width) ||
        std::any_of(points.begin(), points.end(), [](const Vec3d &point) { return !point.allFinite(); }))
        throw std::invalid_argument("Non-finite printed toolpath geometry");
    if (points.size() < 2 || line_width <= 0.)
        return obstacle;

    obstacle.centerline.points.reserve(points.size());
    obstacle.top_z = -std::numeric_limits<double>::max();
    for (const Vec3d &point : points) {
        obstacle.centerline.points.emplace_back(Point::new_scale(point.x(), point.y()));
        obstacle.top_z = std::max(obstacle.top_z, point.z());
    }
    obstacle.line_width = line_width;
    if (std::any_of(points.begin(), points.end(), [&](const Vec3d &p) { return p.z() != points.front().z(); })) {
        obstacle.centerline_z.reserve(points.size());
        for (const Vec3d &point : points)
            obstacle.centerline_z.push_back(point.z());
    }
    // A straight axis-aligned centerline has zero area, but its deposited bead
    // does not. offset() preserves the defined flag, so include the boundary
    // before inflating by the positive bead width.
    obstacle.bbox = get_extents<true>(obstacle.centerline.points);
    obstacle.bbox.offset(scale_(0.5 * line_width));
    return obstacle;
}

const Polygons &PrintedToolpathObstacle::footprint() const
{
    if (polygons.empty() && centerline.points.size() >= 2 && line_width > 0.)
        polygons = offset_polyline_raw(centerline, float(scale_(0.5 * line_width)), jtRound,
                                       DefaultLineMiterLimit, Slic3r::etOpenRound);
    return polygons;
}

void NonplanarObstacleHistory::append_layer(const std::vector<PrintedToolpathObstacle> &obstacles)
{
    if (!layers.empty() && layers.back().end > obstacles.size()) clear();
    const size_t first = layers.empty() ? 0 : layers.back().end;
    if (first == obstacles.size()) return;
    size_t peak = layers.empty() ? first : layers.back().peak;
    // The first uncertain layer and everything after it stay searchable.
    // In particular a malformed height trace must not supply a low peak.
    for (size_t i = first; i < obstacles.size(); ++i) {
        if (!obstacles[i].is_below(std::numeric_limits<double>::max())) return;
        if (obstacles[i].top_z > obstacles[peak].top_z) peak = i;
    }
    layers.push_back({peak, obstacles.size()});
}

size_t NonplanarObstacleHistory::first_candidate(const std::vector<PrintedToolpathObstacle> &obstacles, double z) const
{
    if (layers.empty() || layers.back().end > obstacles.size()) return 0;
    const auto first = std::lower_bound(layers.begin(), layers.end(), z, [&](const LayerPeak &layer, double height) {
        return obstacles[layer.peak].is_below(height);
    });
    return first == layers.begin() ? 0 : (first - 1)->end;
}

bool PrintedToolpathObstacle::is_below(double minimum_z, double margin) const
{
    if (!std::isfinite(minimum_z) || !std::isfinite(margin) || margin < 0. ||
        !std::isfinite(top_z) || !std::isfinite(line_width) || line_width < 0. ||
        !bbox.defined || empty())
        return false;
    if (!centerline_z.empty() &&
        (centerline_z.size() != centerline.points.size() ||
         !std::all_of(centerline_z.begin(), centerline_z.end(), [](double z) { return std::isfinite(z); }) ||
         *std::max_element(centerline_z.begin(), centerline_z.end()) != top_z))
        return false;
    return top_z + margin < minimum_z;
}

Polygon swept_toolhead_polygon(const Polygon &shape, const Point &from, const Point &to)
{
    return swept_polygon(shape, from, to);
}

ToolheadObstacleBroadphase::ToolheadObstacleBroadphase(const SequentialGantryGeometry &gantry)
{
    const coord_t limit = std::numeric_limits<coord_t>::max() / 16;
    for (const auto &slice : gantry.slices)
        for (const Polygon &polygon : slice.polygons)
            for (const Point &p : polygon.points)
                if (p.x() <= -limit || p.x() >= limit || p.y() <= -limit || p.y() >= limit) return;
    if (gantry.empty() || !gantry.validation_error().empty()) return;
    m_lowest_band = std::numeric_limits<double>::max();
    for (const auto &slice : gantry.slices) {
        m_bands.push_back({slice.height, get_extents(slice.polygons)});
        m_lowest_band = std::min(m_lowest_band, slice.height);
    }
    // validation_error permits a sub-EPSILON inversion. This auxiliary
    // index must be sorted exactly; slice identities remain unchanged.
    std::sort(m_bands.begin(), m_bands.end(), [](const Band &a, const Band &b) { return a.height < b.height; });
    m_valid = true;
}

void ToolheadObstacleBroadphase::select(const Vec3d &start, const Vec3d &end,
    const std::vector<PrintedToolpathObstacle> &obstacles,
    std::vector<const PrintedToolpathObstacle *> &candidates, std::vector<size_t> &indices)
{
    candidates.clear();
    indices.clear();
    // A smaller vector violates append-only use. Retain everything rather than
    // accidentally reusing stale bounds; the caller can construct a new filter.
    if (obstacles.size() < m_obstacles.size()) m_valid = false;
    const double limit = unscale_(double(std::numeric_limits<coord_t>::max() / 16));
    if (!m_valid || !start.allFinite() || !end.allFinite() ||
        start.head<2>().cwiseAbs().maxCoeff() >= limit || end.head<2>().cwiseAbs().maxCoeff() >= limit) {
        for (size_t i = 0; i < obstacles.size(); ++i) { candidates.push_back(&obstacles[i]); indices.push_back(i); }
        return;
    }
    for (size_t i = m_obstacles.size(); i < obstacles.size(); ++i) {
        const auto &obstacle = obstacles[i];
        bool valid = std::isfinite(obstacle.top_z) && std::isfinite(obstacle.line_width) && obstacle.line_width >= 0. &&
            obstacle.bbox.defined;
        if (!obstacle.centerline_z.empty())
            valid = valid && obstacle.centerline_z.size() == obstacle.centerline.points.size() &&
                std::all_of(obstacle.centerline_z.begin(), obstacle.centerline_z.end(), [](double z) { return std::isfinite(z); }) &&
                *std::max_element(obstacle.centerline_z.begin(), obstacle.centerline_z.end()) == obstacle.top_z;
        m_obstacles.push_back({obstacle.bbox});
        if (valid) {
            m_top = std::max(m_top, obstacle.top_z);
            m_by_height.emplace(obstacle.top_z, i);
        } else {
            m_invalid_obstacles.push_back(i);
        }
    }
    const double minimum_z = std::min(start.z(), end.z());
    const Point from = segment_point(start, end, 0.), to = segment_point(start, end, 1.);
    indices = m_invalid_obstacles;
    if (minimum_z + m_lowest_band <= m_top + EPSILON) {
        // Process the obstacle index in ascending Z, growing the projected
        // rectangle only when a taller obstacle reaches the next head band.
        // A single high point must not force every lower bead to be tested
        // against the full carriage width. Include rounding in each band
        // once, not once per merge.
        size_t next_band = 0;
        BoundingBox query;
        for (auto it = m_by_height.lower_bound(minimum_z + m_lowest_band - EPSILON);
             it != m_by_height.end(); ++it) {
            while (next_band < m_bands.size() && minimum_z + m_bands[next_band].height <= it->first + EPSILON) {
                BoundingBox band = m_bands[next_band++].bounds;
                band.offset(3);
                query.merge(band.min + from);
                query.merge(band.max + from);
                query.merge(band.min + to);
                query.merge(band.max + to);
            }
            if (query.defined && query.overlap(m_obstacles[it->second].bounds)) indices.push_back(it->second);
        }
    }
    // Height lookup visits only eligible obstacles. Restore source order after
    // XY pruning so exact predicates still report the same first collision.
    std::sort(indices.begin(), indices.end());
    for (size_t i : indices) candidates.push_back(&obstacles[i]);
}

} // namespace Slic3r
