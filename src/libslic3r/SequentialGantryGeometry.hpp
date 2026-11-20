#pragma once

#include <string>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#include "BoundingBox.hpp"
#include "Polygon.hpp"
#include "Point.hpp"
#include "Polyline.hpp"

namespace Slic3r {

class ConfigBase;

struct SequentialGantrySlice
{
    double   height = 0.;
    bool     is_box = false;
    Polygons polygons;
};

struct SequentialGantryGeometry
{
    std::string                        model_path;
    std::vector<SequentialGantrySlice> slices;

    bool empty() const { return slices.empty(); }
    double conservative_clearance_radius() const;
    // Axis-wise nozzle-to-head reach. Rod/lid boxes are checked separately.
    Vec2d clearance_reach() const;
    double maximum_xy_reach(double maximum_height = std::numeric_limits<double>::max()) const;
    void set_nozzle_tip_diameter(double diameter);
    double first_box_height() const;
    // Empty means the geometry is suitable for collision planning. The
    // diagnostic is intentionally human readable so profile editors can
    // report why a newly supplied model was rejected.
    std::string validation_error() const;
};

// Expand a convex footprint by a rectangle in machine space.
Polygon sequential_clearance_hull(const Polygon &footprint, const Vec2d &half_extent);

// Conservative sweep of a nozzle-centred toolhead band along an XY move.
// Returns a convex endpoint hull; concave inputs are conservatively filled.
// Collision checks separately retain concave bands and mesh hole contours.
Polygon swept_toolhead_polygon(const Polygon &shape, const Point &from, const Point &to);

// Converts a nozzle-centred STL into conservative horizontal collision bands.
// The model's lowest Z is treated as the nozzle tip. Each generated footprint
// encloses the complete mesh slab above its height, so using it for non-planar
// checks cannot miss geometry between sampled planes.
SequentialGantryGeometry process_sequential_gantry_model(
    const std::string &model_path, double band_height = 1.);

// Loads a custom machine definition when configured, otherwise matches the
// printer notes against the bundled Prusa-style geometry catalog.
SequentialGantryGeometry load_sequential_gantry_geometry(const ConfigBase &config);

// A conservative 2.5D representation of material which has already been
// printed. Its exact footprint is constructed lazily from the centerline, then
// treated as occupied from the bed through top_z. This is intentionally
// independent of Layer so it may also describe paths already emitted on the
// current non-planar layer.
struct PrintedToolpathObstacle
{
    double   top_z = 0.;
    mutable Polygons polygons;
    BoundingBox bbox;
    Polyline centerline;
    // Optional linear bead-top heights at each centerline point. Empty means
    // only the conservative constant top_z envelope is known.
    std::vector<double> centerline_z;
    double   line_width = 0.;

    PrintedToolpathObstacle() = default;
    PrintedToolpathObstacle(double top_z, Polygons polygons) :
        top_z(top_z), polygons(std::move(polygons)), bbox(get_extents(this->polygons)) {}

    bool empty() const { return polygons.empty() && centerline.points.size() < 2; }
    const Polygons &footprint() const;
    // Broadphase rejection only: uncertain or inconsistent height bounds stay
    // in the exact check. minimum_z includes the toolhead's lowest band.
    bool is_below(double minimum_z, double margin = 1e-4) const;
};

struct ToolheadClearanceFallback
{
    // Radius at the nozzle tip and maximum height of the modeled toolhead.
    double radius = 0.;
    double height = 0.;
    // Outward toolhead angle measured from vertical. Zero models a cylinder.
    double angle_degrees = 0.;
};

// Broadphase for one append-only obstacle list. Existing obstacle geometry and
// metadata must remain immutable (lazy footprint materialization is allowed).
// The exact collision predicates remain authoritative; returned indices retain
// source ordering and refer to the original obstacle vector, not its addresses.
// Intended for geometry-based checks with nonnegative vertical/contact
// tolerances and zero additional XY clearance; a
// fallback envelope or a widened clearance requires an unfiltered exact check.
class ToolheadObstacleBroadphase
{
public:
    explicit ToolheadObstacleBroadphase(const SequentialGantryGeometry &gantry);
    void select(const Vec3d &start, const Vec3d &end,
                const std::vector<PrintedToolpathObstacle> &obstacles,
                std::vector<const PrintedToolpathObstacle *> &candidates,
                std::vector<size_t> &indices);
private:
    struct Band { double height; BoundingBox bounds; };
    struct Obstacle { BoundingBox bounds; };
    std::vector<Band> m_bands;
    std::vector<Obstacle> m_obstacles;
    // Ordered by conservative top, not insertion height: curved paths may
    // descend and subsequent queries may revisit lower layers.
    std::multimap<double, size_t> m_by_height;
    std::vector<size_t> m_invalid_obstacles;
    double m_top = -std::numeric_limits<double>::infinity();
    double m_lowest_band = 0.;
    bool m_valid = false;
};

// Builds the rotationally symmetric non-planar fallback used when a printer
// has no detailed gantry geometry. The cone starts at the physical nozzle tip;
// the much larger sequential-print clearance radius is intentionally not used.
ToolheadClearanceFallback make_nonplanar_clearance_cone(const ConfigBase &config);

enum class ToolheadCollisionType
{
    None,
    GantryGeometry,
    FallbackEnvelope
};

struct ToolheadCollision
{
    ToolheadCollisionType type = ToolheadCollisionType::None;
    size_t obstacle_index = size_t(-1);
    size_t slice_index = size_t(-1);

    explicit operator bool() const { return type != ToolheadCollisionType::None; }
};

// Tests the complete swept toolhead envelope for a linear XYZ move. Material
// exactly level with the nozzle is allowed; material above the nozzle or a
// gantry slice is a collision. When detailed gantry slices are unavailable,
// fallback is used as a conservative conical envelope.
ToolheadCollision check_toolhead_clearance(
    const Vec3d                         &start,
    const Vec3d                         &end,
    const SequentialGantryGeometry      &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles,
    const ToolheadClearanceFallback     &fallback = {},
    double                               vertical_epsilon = 1e-4,
    double                               xy_clearance = 0.);

ToolheadCollision check_toolhead_clearance(
    const Vec3d                              &start,
    const Vec3d                              &end,
    const SequentialGantryGeometry           &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles,
    const ToolheadClearanceFallback          &fallback = {},
    double                                    vertical_epsilon = 1e-4,
    double                                    xy_clearance = 0.);

// Deposition allows at most 0.04 mm of contact at the height-zero nozzle tip,
// bounded further by the deposited layer height. Every upper gantry band keeps
// the strict 1e-4 mm tolerance. This allowance must never be used for travel.
ToolheadCollision check_nonplanar_deposition_clearance(
    const Vec3d &start, const Vec3d &end, const SequentialGantryGeometry &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles, double layer_height);
ToolheadCollision check_nonplanar_deposition_clearance(
    const Vec3d &start, const Vec3d &end, const SequentialGantryGeometry &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles, double layer_height);

// Check each segment against the already deposited prefix of this same path,
// including the earlier portion of the current descending segment.
// collision_segment is the failing endpoint index (1..N-1), or zero for invalid
// geometry. obstacle_index identifies the obstructing segment's starting index
// (which may be collision_segment-1 for a self-obstructing descent).
// Flat/rising paths avoid constructing prefix obstacles when height alone
// proves that no earlier bead can intersect any nonnegative toolhead band.
ToolheadCollision check_toolpath_self_clearance(
    const std::vector<Vec3d> &points, double line_width,
    const SequentialGantryGeometry &gantry, double layer_height,
    size_t *collision_segment = nullptr,
    const std::function<void()> &throw_if_canceled = {});

// Only a vertical upward departure from an already validated extrusion
// endpoint may retain its bounded tip contact while separating from the bead.
// All other moves use strict travel clearance, including lateral escapes.
ToolheadCollision check_nonplanar_departure_clearance(
    const Vec3d &start, const Vec3d &end, const Vec3d &validated_endpoint,
    const SequentialGantryGeometry &gantry, const std::vector<PrintedToolpathObstacle> &obstacles,
    double layer_height);
ToolheadCollision check_nonplanar_departure_clearance(
    const Vec3d &start, const Vec3d &end, const Vec3d &validated_endpoint,
    const SequentialGantryGeometry &gantry, const std::vector<const PrintedToolpathObstacle *> &obstacles,
    double layer_height);

// Convenience helpers for validating and then recording an ordered extrusion
// path. Points are absolute machine-space positions. The recorded obstacle is
// deliberately conservative: the whole XY footprint is occupied through the
// highest Z reached by the path.
ToolheadCollision check_toolpath_clearance(
    const std::vector<Vec3d>             &points,
    const SequentialGantryGeometry       &gantry,
    const std::vector<PrintedToolpathObstacle> &obstacles,
    const ToolheadClearanceFallback      &fallback = {},
    double                                vertical_epsilon = 1e-4,
    double                                xy_clearance = 0.);

ToolheadCollision check_toolpath_clearance(
    const std::vector<Vec3d>              &points,
    const SequentialGantryGeometry        &gantry,
    const std::vector<const PrintedToolpathObstacle *> &obstacles,
    const ToolheadClearanceFallback       &fallback = {},
    double                                 vertical_epsilon = 1e-4,
    double                                 xy_clearance = 0.);

PrintedToolpathObstacle make_printed_toolpath_obstacle(
    const std::vector<Vec3d> &points,
    double                    line_width);

} // namespace Slic3r
