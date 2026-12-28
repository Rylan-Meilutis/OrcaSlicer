#include "Flow.hpp"
#include "CutPlaneSegmentation.hpp"
#include "Config.hpp"
#include "ExPolygon.hpp"
#include "ExtrusionEntity.hpp"
#include "Exception.hpp"
#include "Layer.hpp"
#include "BrickCourseRamps.hpp"
#include "SequentialGantryGeometry.hpp"
#include "AABBTreeLines.hpp"
#include "BridgeDetector.hpp"
#include "ClipperUtils.hpp"
#include "Geometry.hpp"
#include "Line.hpp"
#include "PerimeterGenerator.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "NonplanarTopSlice.hpp"
#include "Surface.hpp"
#include "BoundingBox.hpp"
#include "SVG.hpp"
#include "Algorithm/RegionExpansion.hpp"
#include "Fill/Fill.hpp"
#include "libslic3r.h"
#include "Utils.hpp"

#include <cmath>
#include <array>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <algorithm>
#include <cstdint>
#include <optional>
#include <iterator>
#include <stdexcept>
#include <math.h>
#include <cassert>
#include <string>
#include <map>
#include <limits>
#include <set>
#include <unordered_map>
#include <tbb/parallel_for.h>

#include <boost/log/trivial.hpp>
#include <boost/algorithm/clamp.hpp>
#include <utility>
#include <vector>
#include "ExtrusionEntityCollection.hpp"
#include "MultiMaterialSegmentation.hpp"
#include "SurfaceCollection.hpp"

namespace Slic3r {

namespace {

bool path_is_fully_buried(const ExtrusionPath &path,
                          const ExPolygons &upper_coverage)
{
    if (upper_coverage.empty()) return false;
    const Polygons footprint = path.polygons_covered_by_width(
        float(SCALED_EPSILON));
    return !footprint.empty() && diff_ex(
        footprint, upper_coverage, ApplySafetyOffset::No).empty();
}

bool path_is_stagger_wall(const ExtrusionPath &path, int inset_idx,
                          bool inner_only)
{
    const bool alternating_inner = inset_idx > 0 && inset_idx % 2 == 1 &&
        path.role() == erPerimeter;
    const bool outer = !inner_only && inset_idx == 0 &&
        (path.role() == erExternalPerimeter || path.role() == erPerimeter);
    return (alternating_inner || outer) && path.polyline.points.size() >= 2;
}

bool path_is_stagger_candidate(const ExtrusionPath &path, int inset_idx,
                               bool inner_only)
{
    return path_is_stagger_wall(path, inset_idx, inner_only) &&
           !path.z_contoured;
}

// One invocation of make_perimeters() owns these immutable input masks.
// Arachne may split a course into hundreds of paths, often of equal width.
// Keep a bounded set of exact offsets, never quantizing a variable width.
struct StaggerCoverage {
    const ExPolygons &current;
    const ExPolygons &upper;
    const ExPolygons &lower_staggered;
    const ExPolygons &lower;
    bool parallel_inner = false;

    struct Inset {
        std::optional<coord_t> clearance;
        ExPolygons area;
    };
    std::array<Inset, 4> insets{};
    size_t next_inset = 0;
    std::optional<ExPolygons> upper_change{}, lower_change{};

    const ExPolygons &safe_centerlines(coord_t clearance)
    {
        for (const Inset &inset : insets)
            if (inset.clearance == clearance)
                return inset.area;
        Inset &inset = insets[next_inset];
        next_inset = (next_inset + 1) % insets.size();
        inset.area = shrink_ex(upper, clearance);
        inset.clearance = clearance;
        return inset.area;
    }

    bool outer_boundary_unchanged(const ExtrusionPath &path, bool above)
    {
        const ExPolygons &a = above ? current : lower;
        const ExPolygons &b = above ? upper : current;
        if (a.empty() || b.empty()) return false;
        const Polygons footprint = path.polygons_covered_by_width(float(SCALED_EPSILON));
        if (footprint.empty()) return false;
        auto &changed = above ? upper_change : lower_change;
        if (!changed) changed = xor_ex(a, b, ApplySafetyOffset::No);
        return changed->empty() || intersection_ex(footprint, *changed, ApplySafetyOffset::No).empty();
    }
};

bool path_can_be_staggered(const ExtrusionPath &path, int inset_idx,
                           bool inner_only, StaggerCoverage &coverage)
{
    if (!path_is_stagger_candidate(path, inset_idx, inner_only))
        return false;

    if (!inner_only && inset_idx == 0) {
        // An external bead intentionally straddles the model contour, so the
        // inner-wall "whole bead is inside the next slice" test can never
        // accept it. Instead require the slice boundary to be unchanged in
        // the complete bead corridor. This admits vertical structural walls
        // while rejecting top edges and sloped walls where either slice gains
        // or loses material beside the path.
        return coverage.outer_boundary_unchanged(path, true);
    }

    // Raising an inner wall is safe only when its complete deposited bead is
    // buried by the next model layer. Checking the centerline alone lets the
    // outside half of a bead emerge on sloped walls and beside top surfaces,
    // which makes the brick pattern visible and changes the model envelope.
    return path_is_fully_buried(path, coverage.upper);
}

void stagger_path(ExtrusionPath &path, int inset_idx, coord_t z_offset)
{
    path.inset_idx = inset_idx;
    for (Point3 &point : path.polyline.points)
        point.z() += z_offset;
    path.z_contoured = true;
    path.staggered_perimeter = true;
}

void set_staggered_transition_height(ExtrusionPath &path, coord_t z_offset,
                                     bool entering_course)
{
    const double original_height = std::max(0.01, double(path.height));
    const double offset = unscale<double>(z_offset);
    const double transition_height = entering_course ?
        original_height + offset : std::max(0.01, original_height - offset);
    path.mm3_per_mm *= transition_height / original_height;
    path.height = float(transition_height);
    // The short exit bead returns the course to the nominal layer grid. It is
    // ordinary inner-wall geometry, not a raised brick bead; keeping the brick
    // preview tag here made the final exposed perimeter look bricked even
    // though this half-height course is the required realignment layer.
    path.staggered_perimeter = entering_course;
    path.staggered_transition = true;
    path.z_contoured = true;
}

void adjust_outer_course(ExtrusionPath &path, coord_t z_offset, StaggerCoverage &coverage)
{
    path.inset_idx = 0;
    // Outer beads straddle the slice boundary. Reuse the same boundary
    // stability test that authorized the previous course, not the eroded
    // interior used for inner walls. Otherwise every outer course gets
    // entry flow and its final exposed course never gets half-height flow.
    const bool lower_course_present = !path.nonplanar_surface &&
        path_is_stagger_wall(path, 0, false) && coverage.outer_boundary_unchanged(path, false);
    if (path.staggered_perimeter && !lower_course_present)
        set_staggered_transition_height(path, z_offset, true);
    else if (!path.z_contoured && lower_course_present)
        set_staggered_transition_height(path, z_offset, false);
}

void add_staggered_course_transitions(
    ExtrusionPaths &result, ExtrusionPath &source, int inherited_inset_idx, coord_t z_offset,
    bool inner_only, StaggerCoverage &coverage)
{
    const int inset_idx = source.inset_idx >= 0 ? source.inset_idx : inherited_inset_idx;
    if (!inner_only && inset_idx == 0) {
        adjust_outer_course(source, z_offset, coverage);
        result.emplace_back(std::move(source));
        return;
    }
    const ExPolygons &lower_staggered_coverage = coverage.lower_staggered;
    if (!path_is_stagger_wall(source, inset_idx, inner_only) ||
        source.nonplanar_surface ||
        lower_staggered_coverage.empty()) {
        source.inset_idx = inset_idx;
        // With no lower brick course, every newly raised path is the entrance
        // bead and must span the otherwise missing half layer below it.
        if (source.staggered_perimeter)
            set_staggered_transition_height(source, z_offset, true);
        result.emplace_back(std::move(source));
        return;
    }

    Polylines subject;
    subject.emplace_back(source.polyline.to_polyline());
    Polylines fragments = intersection_pl(subject, lower_staggered_coverage);
    const bool intersects_lower = !fragments.empty();
    append(fragments, diff_pl(subject, lower_staggered_coverage));
    if (fragments.size() <= 1) {
        source.inset_idx = inset_idx;
        if (source.staggered_perimeter && !intersects_lower)
            set_staggered_transition_height(source, z_offset, true);
        else if (!source.staggered_perimeter && intersects_lower)
            set_staggered_transition_height(source, z_offset, false);
        result.emplace_back(std::move(source));
        return;
    }
    restore_source_path_order(subject.front(), fragments);

    const size_t start = result.size();
    for (const Polyline &fragment : fragments) {
        if (fragment.points.size() < 2)
            continue;
        result.emplace_back(Polyline3(fragment), source);
        ExtrusionPath &path = result.back();
        path.inset_idx = inset_idx;
        const Point &sample = fragment.points[fragment.points.size() / 2];
        // This split operates on a constant-height course, before endpoint
        // ramps are added. Polyline3(fragment) otherwise resets a raised brick
        // to Z=0 while leaving its brick role/flow intact.
        for (Point3 &point : path.polyline.points)
            point.z() = source.polyline.points.front().z();
        const bool lower_course_present = std::any_of(
            lower_staggered_coverage.begin(), lower_staggered_coverage.end(),
            [&sample](const ExPolygon &polygon) { return polygon.contains(sample); });
        if (path.staggered_perimeter && !lower_course_present)
            set_staggered_transition_height(path, z_offset, true);
        else if (!path.staggered_perimeter && lower_course_present)
            set_staggered_transition_height(path, z_offset, false);
    }
    if (start == result.size()) result.emplace_back(std::move(source));
}

void ramp_staggered_endpoint(ExtrusionPath &path, bool at_start,
                             coord_t z_offset)
{
    Points3 &points = path.polyline.points;
    if (!path.staggered_perimeter || points.size() < 2 || z_offset <= 0)
        return;
    if (std::none_of(points.begin(), points.end(), [z_offset](const Point3 &point) {
            return point.z() >= z_offset;
        }))
        return;

    // This path contains a deliberate Brick-course entry/exit ramp. Keep that
    // provenance even if a later course-boundary pass classifies the bead as
    // an ordinary (non-raised) wall for preview purposes. Otherwise G-code
    // mistakes the variable Z for a non-planar finishing surface and enables
    // toolhead-clearance lifts for every subsequent path on the layer.
    path.staggered_transition = true;

    if (!at_start)
        path.polyline.reverse();
    const Point3 start = points.front();
    const Point3 next = points[1];
    const double segment_length =
        (next.to_point() - start.to_point()).cast<double>().norm();
    if (segment_length > 1.) {
        const double ramp_length = std::min(
            segment_length * 0.9, double(scale_(std::max(0.1f, path.width))));
        const auto interpolate = [&start, &next, segment_length](double distance,
                                                                coord_t z) {
            const double ratio = distance / segment_length;
            return Point3(
                coord_t(std::llround(double(start.x()) +
                    (double(next.x()) - double(start.x())) * ratio)),
                coord_t(std::llround(double(start.y()) +
                    (double(next.y()) - double(start.y())) * ratio)), z);
        };
        const coord_t base_z = start.z() - z_offset;
        points.front().z() = base_z;
        // Explicit half-height point makes the transition visible to the
        // motion planner and prevents an abrupt Z-only jump at the boundary
        // between nominal and brick-offset fragments.
        points.insert(points.begin() + 1,
                      interpolate(0.5 * ramp_length, base_z + z_offset / 2));
        if (ramp_length < segment_length * 0.9)
            points.insert(points.begin() + 2,
                          interpolate(ramp_length, base_z + z_offset));
        path.polyline.fitting_result.clear();
    }
    if (!at_start)
        path.polyline.reverse();
}

void append_staggered_course(ExtrusionPaths &paths, ExtrusionPath &source,
                             int inherited_inset_idx, coord_t z_offset,
                             bool inner_only, StaggerCoverage &coverage)
{
    const int inset_idx = source.inset_idx >= 0 ? source.inset_idx : inherited_inset_idx;
    // Move complete courses straight to the result. Only the two actual
    // clipping stages may need to construct paths with new points.
    auto emit = [&](ExtrusionPath &path) {
        add_staggered_course_transitions(paths, path, inset_idx, z_offset, inner_only, coverage);
    };
    if (!path_is_stagger_candidate(source, inset_idx, inner_only) || coverage.upper.empty())
        return emit(source);
    if (path_can_be_staggered(source, inset_idx, inner_only, coverage)) {
        stagger_path(source, inset_idx, z_offset);
        return emit(source);
    }

    // Clip the centerline against coverage inset by the bead radius. This
    // partitions a path that crosses a top-surface boundary without allowing
    // any raised bead fragment to protrude beyond the next layer. Intersected
    // and subtracted fragments are restored to source order before extrusion.
    const coord_t clearance = scale_(0.5 * source.width) + coord_t(SCALED_EPSILON);
    const ExPolygons &safe_centerline_area = coverage.safe_centerlines(clearance);
    if (safe_centerline_area.empty())
        return emit(source);

    Polylines subject;
    subject.emplace_back(source.polyline.to_polyline());
    Polylines fragments = intersection_pl(subject, safe_centerline_area);
    append(fragments, diff_pl(subject, safe_centerline_area));
    if (fragments.size() <= 1)
        return emit(source);
    restore_source_path_order(subject.front(), fragments);

    const size_t start = paths.size();
    for (const Polyline &fragment : fragments) {
        if (fragment.points.size() < 2)
            continue;
        ExtrusionPath path(Polyline3(fragment), source);
        path.inset_idx = inset_idx;
        if (path_can_be_staggered(path, inset_idx, inner_only, coverage))
            stagger_path(path, inset_idx, z_offset);
        emit(path);
    }
    if (paths.size() == start) emit(source);
}

coord_t entity_max_relative_z(const ExtrusionEntity &entity)
{
    const auto path_max_z = [](const ExtrusionPath &path) {
        coord_t maximum = 0;
        for (const Point3 &point : path.polyline.points)
            maximum = std::max(maximum, point.z());
        return maximum;
    };
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        return path_max_z(*path);
    if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        coord_t maximum = 0;
        for (const ExtrusionPath &path : multipath->paths)
            maximum = std::max(maximum, path_max_z(path));
        return maximum;
    }
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        coord_t maximum = 0;
        for (const ExtrusionPath &path : loop->paths)
            maximum = std::max(maximum, path_max_z(path));
        return maximum;
    }
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        coord_t maximum = 0;
        for (const ExtrusionEntity *child : collection->entities)
            maximum = std::max(maximum, entity_max_relative_z(*child));
        return maximum;
    }
    return 0;
}

void start_closed_course_at_lowest_path(ExtrusionPaths &paths)
{
    if (paths.size() < 2)
        return;
    const auto minimum_z = [](const ExtrusionPath &path) {
        coord_t minimum = std::numeric_limits<coord_t>::max();
        for (const Point3 &point : path.polyline.points)
            minimum = std::min(minimum, point.z());
        return minimum;
    };
    const auto first = std::min_element(paths.begin(), paths.end(),
        [&minimum_z](const ExtrusionPath &left, const ExtrusionPath &right) {
            const coord_t left_z = minimum_z(left);
            const coord_t right_z = minimum_z(right);
            if (left_z != right_z)
                return left_z < right_z;
            // At the same Z, start in the conventional wall. This keeps the
            // seam and prime on supported geometry before entering a raised
            // interlocking segment.
            return !left.staggered_perimeter && right.staggered_perimeter;
        });
    std::rotate(paths.begin(), first, paths.end());
}

void interlock_inner_wall_path(ExtrusionPath &path, int inset_idx,
                               double depth, double wavelength,
                               double resolution, int layer_id)
{
    if (path.polyline.points.size() < 2 || depth <= EPSILON ||
        wavelength <= EPSILON || resolution <= EPSILON)
        return;

    double total_length = 0.;
    for (const Line3 &line : path.polyline.lines())
        total_length += (line.b.to_point() - line.a.to_point()).cast<double>().norm() *
                        SCALING_FACTOR;
    if (total_length <= 2. * resolution)
        return;

    const double phase = (layer_id & 1) ? M_PI : 0.;
    const double transition_length = std::min(0.5 * wavelength, 0.25 * total_length);
    Points3 sampled;
    sampled.reserve(size_t(std::ceil(total_length / resolution)) + 2);
    sampled.emplace_back(path.polyline.points.front().x(),
                         path.polyline.points.front().y(), coord_t(0));

    double distance = 0.;
    for (const Line3 &line : path.polyline.lines()) {
        const Vec2d delta = (line.b.to_point() - line.a.to_point()).cast<double>();
        const double length = delta.norm() * SCALING_FACTOR;
        const size_t segments = std::max<size_t>(1, size_t(std::ceil(length / resolution)));
        for (size_t segment = 1; segment <= segments; ++segment) {
            const double t = double(segment) / double(segments);
            const Vec2d xy = line.a.to_point().cast<double>() + t * delta;
            const double along = distance + t * length;
            const double edge_distance = std::min(along, total_length - along);
            const double u = transition_length <= EPSILON ? 1. :
                std::clamp(edge_distance / transition_length, 0., 1.);
            const double envelope = u * u * (3. - 2. * u);
            // Keep the entire course at or below its nominal plane. This
            // creates alternating interlock without entering the next layer's
            // motion envelope or requiring a cross-layer dependency reorder.
            const double wave = 0.5 + 0.5 * std::sin(
                2. * M_PI * along / wavelength + phase);
            sampled.emplace_back(coord_t(std::llround(xy.x())),
                                 coord_t(std::llround(xy.y())),
                                 coord_t(-scale_(envelope * depth * wave)));
        }
        distance += length;
    }
    sampled.back().z() = 0;
    path.polyline.points = std::move(sampled);
    path.polyline.remove_duplicate_points();
    path.polyline.fitting_result.clear();
    path.inset_idx = inset_idx;
    path.z_contoured = true;
    path.nonplanar_interlocking_wall = true;
}

void apply_nonplanar_interlocking_walls(ExtrusionEntity &entity,
                                        int inherited_inset_idx,
                                        double depth, double wavelength,
                                        double resolution, int layer_id,
                                        const ExPolygons &upper_coverage)
{
    const int inset_idx = entity.inset_idx >= 0 ? entity.inset_idx : inherited_inset_idx;
    if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) {
        if (path_is_stagger_candidate(*path, inset_idx, true) && path_is_fully_buried(*path, upper_coverage))
            interlock_inner_wall_path(*path, inset_idx, depth, wavelength,
                                      resolution, layer_id);
    } else if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(&entity)) {
        for (ExtrusionPath &path : multipath->paths)
            apply_nonplanar_interlocking_walls(path, inset_idx, depth, wavelength,
                                               resolution, layer_id, upper_coverage);
    } else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity)) {
        for (ExtrusionPath &path : loop->paths)
            apply_nonplanar_interlocking_walls(path, inset_idx, depth, wavelength,
                                               resolution, layer_id, upper_coverage);
    } else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity)) {
        for (ExtrusionEntity *child : collection->entities)
            apply_nonplanar_interlocking_walls(*child, inset_idx, depth, wavelength,
                                               resolution, layer_id, upper_coverage);
    }
}

// A curved cut can split one Arachne course into hundreds of widths.
// Classify independent inner paths with private offset caches, then join
// in source order before choosing a seam or smoothing across boundaries.
ExtrusionPaths staggered_courses(ExtrusionPaths &source, int inset_idx, coord_t z_offset, bool inner_only,
                                 StaggerCoverage &coverage)
{
    ExtrusionPaths result;
    if (!coverage.parallel_inner || source.size() < 64 || inset_idx <= 0 || inset_idx % 2 == 0) {
        result.reserve(source.size());
        for (ExtrusionPath &path : source)
            append_staggered_course(result, path, inset_idx, z_offset, inner_only, coverage);
        return result;
    }

    std::array<ExtrusionPaths, 4> batches;
    const size_t workers = std::min(batches.size(), source.size() / 32);
    tbb::parallel_for(size_t(0), workers, [&](size_t worker) {
        StaggerCoverage local{coverage.current, coverage.upper, coverage.lower_staggered, coverage.lower};
        const size_t first = source.size() * worker / workers;
        const size_t last = source.size() * (worker + 1) / workers;
        auto &batch = batches[worker];
        batch.reserve(last - first);
        for (size_t i = first; i < last; ++i)
            append_staggered_course(batch, source[i], inset_idx, z_offset, inner_only, local);
    });
    size_t count = 0;
    for (const auto &batch : batches) count += batch.size();
    result.reserve(count);
    for (auto &batch : batches)
        result.insert(result.end(), std::make_move_iterator(batch.begin()), std::make_move_iterator(batch.end()));
    return result;
}

void apply_staggered_perimeters(ExtrusionEntity &entity, int inherited_inset_idx,
                                coord_t z_offset, bool inner_only,
                                StaggerCoverage &coverage)
{
    const int inset_idx = entity.inset_idx >= 0 ? entity.inset_idx : inherited_inset_idx;
    if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) {
        if (path_can_be_staggered(*path, inset_idx, inner_only, coverage)) {
            stagger_path(*path, inset_idx, z_offset);
            if (!inner_only && inset_idx == 0) {
                adjust_outer_course(*path, z_offset, coverage);
                return;
            }
            const bool continues_lower_course = !intersection_pl(
                Polylines{path->polyline.to_polyline()}, coverage.lower_staggered).empty();
            if (!continues_lower_course)
                set_staggered_transition_height(*path, z_offset, true);
        } else if (!inner_only && inset_idx == 0) {
            adjust_outer_course(*path, z_offset, coverage);
        } else if (path_is_stagger_candidate(*path, inset_idx, inner_only) &&
                   !intersection_pl(Polylines{path->polyline.to_polyline()},
                                    coverage.lower_staggered).empty()) {
            path->inset_idx = inset_idx;
            set_staggered_transition_height(*path, z_offset, false);
        }
    } else if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(&entity)) {
        // Arachne may split one wall into ordinary and overhang paths. Do not
        // let one exposed segment disable brick staggering for every buried
        // segment in the same multipath. G-code already supports a different
        // Z on consecutive Polyline3 paths and emits the connecting Z move.
        ExtrusionPaths paths = staggered_courses(multipath->paths, inset_idx, z_offset, inner_only, coverage);
        detail::smooth_staggered_transitions(paths, z_offset, false);
        multipath->paths = std::move(paths);
    } else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity)) {
        // The same loop may contain independently classified overhang and
        // perimeter sections. Raise only the buried ordinary sections; the
        // exposed portions stay at nominal Z and retain the model envelope.
        ExtrusionPaths paths = staggered_courses(loop->paths, inset_idx, z_offset, inner_only, coverage);
        // A closed course has no geometric beginning, so choose its lowest
        // supported fragment as the emission start. This retains one
        // continuous loop while preventing a seam prime at the raised height
        // followed by a descent through an already deposited brick bead.
        start_closed_course_at_lowest_path(paths);
        detail::smooth_staggered_transitions(paths, z_offset, true);
        loop->paths = std::move(paths);
    } else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity)) {
        for (ExtrusionEntity *child : collection->entities)
            apply_staggered_perimeters(*child, inset_idx, z_offset, inner_only, coverage);
        // Resolve the physical Z dependency before applying the configured
        // wall order: lower courses must exist before a neighboring raised
        // wall is deposited. Stable ordering preserves the user's inner /
        // outer wall order among entities at the same relative height.
        std::stable_sort(collection->entities.begin(), collection->entities.end(),
            [](const ExtrusionEntity *left, const ExtrusionEntity *right) {
                return entity_max_relative_z(*left) < entity_max_relative_z(*right);
            });
    }
}

coord_t entity_min_relative_z(const ExtrusionEntity &entity)
{
    const auto path_min_z = [](const ExtrusionPath &path) {
        coord_t minimum = 0;
        for (const Point3 &point : path.polyline.points)
            minimum = std::min(minimum, point.z());
        return minimum;
    };
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        return path_min_z(*path);
    coord_t minimum = 0;
    if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
        for (const ExtrusionPath &path : multipath->paths)
            minimum = std::min(minimum, path_min_z(path));
    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
        for (const ExtrusionPath &path : loop->paths)
            minimum = std::min(minimum, path_min_z(path));
    } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        for (const ExtrusionEntity *child : collection->entities)
            minimum = std::min(minimum, entity_min_relative_z(*child));
    }
    return minimum;
}

bool smooth_outer_loop_is_eligible(const ExtrusionLoop &loop,
                                   const ExPolygons &changed_footprint)
{
    if (loop.paths.empty())
        return false;
    Polylines centerlines;
    for (const ExtrusionPath &path : loop.paths) {
        if (path.role() != erExternalPerimeter || path.z_contoured ||
            path.polyline.points.size() < 2)
            return false;
        centerlines.emplace_back(path.polyline.to_polyline());
    }
    if (changed_footprint.empty())
        return true;
    const coord_t clearance = scale_(0.5 * loop.paths.front().width) +
        coord_t(SCALED_EPSILON);
    return intersection_pl(centerlines, offset_ex(changed_footprint, clearance)).empty();
}

ExtrusionEntitiesPtr smooth_outer_wall_courses(
    const ExtrusionLoop &source, double layer_height, double target_height)
{
    // Choose the evenly dividing course height closest to the request. Merely
    // rounding layer_height / target_height selects one pass for e.g.
    // 0.20 / 0.14, even though two 0.10 mm courses are the closer result.
    const double ratio = layer_height / target_height;
    const int lower_passes = std::max(1, int(std::floor(ratio)));
    const int upper_passes = std::max(1, int(std::ceil(ratio)));
    const int passes =
        std::abs(layer_height / lower_passes - target_height) <=
                std::abs(layer_height / upper_passes - target_height) ?
            lower_passes : upper_passes;
    if (passes < 2)
        return {};
    const double course_height = layer_height / double(passes);
    ExtrusionEntitiesPtr courses;
    courses.reserve(size_t(passes));
    for (int pass = 0; pass < passes; ++pass) {
        auto *loop = static_cast<ExtrusionLoop *>(source.clone());
        const coord_t relative_z = scale_(
            -layer_height + (double(pass) + 1.) * course_height);
        for (ExtrusionPath &path : loop->paths) {
            for (Point3 &point : path.polyline.points)
                point.z() += relative_z;
            path.height = float(course_height);
            path.mm3_per_mm /= double(passes);
            path.z_contoured = true;
            path.nonplanar_clearance_validated = true;
            path.smooth_outer_wall = true;
            path.set_reverse();
        }
        courses.emplace_back(loop);
    }
    return courses;
}

void apply_smooth_outer_wall_courses(ExtrusionEntityCollection &collection,
                                     double layer_height, double target_height,
                                     const ExPolygons &changed_footprint)
{
    for (size_t idx = 0; idx < collection.entities.size(); ++idx) {
        ExtrusionEntity *entity = collection.entities[idx];
        if (auto *nested = dynamic_cast<ExtrusionEntityCollection *>(entity)) {
            apply_smooth_outer_wall_courses(
                *nested, layer_height, target_height, changed_footprint);
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity);
                   loop != nullptr &&
                   smooth_outer_loop_is_eligible(*loop, changed_footprint)) {
            ExtrusionEntitiesPtr courses = smooth_outer_wall_courses(
                *loop, layer_height, target_height);
            if (!courses.empty()) {
                delete entity;
                collection.entities.erase(collection.entities.begin() + idx);
                collection.entities.insert(collection.entities.begin() + idx,
                    courses.begin(), courses.end());
                idx += courses.size() - 1;
            }
        }
    }
    // Independent sub-courses must be deposited before any neighboring path
    // at the owning layer's nominal Z. This dependency takes precedence over
    // the selected wall sequence; stable ordering preserves that sequence for
    // entities sharing the same minimum Z.
    std::stable_sort(collection.entities.begin(), collection.entities.end(),
        [](const ExtrusionEntity *left, const ExtrusionEntity *right) {
            return entity_min_relative_z(*left) < entity_min_relative_z(*right);
        });
}

} // namespace

void detail::smooth_staggered_transitions(ExtrusionPaths &paths, coord_t z_offset, bool closed)
{
    if (paths.size() < 2 || z_offset <= 0)
        return;
    const size_t count = paths.size();
    std::vector<bool> raised(count), enter(count, false), leave(count, false), planned(count, false);
    for (size_t i = 0; i < count; ++i)
        raised[i] = paths[i].staggered_perimeter && std::any_of(
            paths[i].polyline.points.begin(), paths[i].polyline.points.end(),
            [](const Point3 &point) { return point.z() > 0; });
    const auto connected = [&paths](size_t a, size_t b) {
        return !paths[a].polyline.points.empty() && !paths[b].polyline.points.empty() &&
            paths[a].last_point() == paths[b].first_point();
    };
    for (size_t i = 0; i < (closed ? count : count - 1); ++i) {
        const size_t next = (i + 1) % count;
        if (raised[i] != raised[next] && connected(i, next)) {
            leave[i] = raised[i];
            enter[next] = raised[next];
        }
    }
    // Start a closed traversal in an unraised fragment so a connected raised
    // run crossing the vector seam is planned once, with both ends together.
    const auto ordinary = std::find(raised.begin(), raised.end(), false);
    if (ordinary == raised.end())
        return;
    const size_t origin = closed ? size_t(ordinary - raised.begin()) : 0;
    const auto index = [origin, count](size_t position) { return (origin + position) % count; };
    for (size_t begin = 0; begin < count;) {
        if (!raised[index(begin)]) { ++begin; continue; }
        size_t end = begin + 1;
        while (end < count && raised[index(end)] && connected(index(end - 1), index(end))) ++end;
        const size_t first = index(begin), last = index(end - 1);
        double length = 0.;
        const coord_t top = paths[first].first_point3().z();
        bool flat = top >= z_offset;
        for (size_t i = begin; i < end; ++i) {
            for (const Point3 &point : paths[index(i)].polyline.points) flat &= point.z() == top;
            for (const Line3 &line : paths[index(i)].polyline.lines())
                length += (line.b.to_point() - line.a.to_point()).cast<double>().norm();
        }
        // Match the existing local brick seam's 1:2 rise/run qualification.
        // Width remains the preferred run, not a cap tied to one tiny edge.
        const double minimum = 2. * double(z_offset);
        const unsigned ends = unsigned(enter[first]) + unsigned(leave[last]);
        if (flat && ends && length >= ends * minimum) {
            double start_run = enter[first] ? std::max(minimum, double(scale_(std::max(.1f, paths[first].width)))) : 0.;
            double end_run = leave[last] ? std::max(minimum, double(scale_(std::max(.1f, paths[last].width)))) : 0.;
            const double extra = start_run + end_run - ends * minimum;
            if (extra > 0. && start_run + end_run > length) {
                const double fraction = (length - ends * minimum) / extra;
                if (enter[first]) start_run = minimum + (start_run - minimum) * fraction;
                if (leave[last]) end_run = minimum + (end_run - minimum) * fraction;
            }
            const auto height = [=](double along) {
                double ratio = 1.;
                if (start_run > 0.) ratio = std::min(ratio, along / start_run);
                if (end_run > 0.) ratio = std::min(ratio, (length - along) / end_run);
                return top - z_offset + coord_t(std::llround(z_offset * std::clamp(ratio, 0., 1.)));
            };
            std::array<double, 4> breaks{start_run * .5, start_run, length - end_run, length - end_run * .5};
            std::sort(breaks.begin(), breaks.end());
            double along = 0.;
            for (size_t i = begin; i < end; ++i) {
                ExtrusionPath &path = paths[index(i)];
                Points3 sampled;
                sampled.reserve(path.polyline.points.size() + breaks.size());
                sampled.emplace_back(path.first_point(), height(along));
                for (const Line3 &line : path.polyline.lines()) {
                    const double segment = (line.b.to_point() - line.a.to_point()).cast<double>().norm();
                    for (double split : breaks) {
                        if (split <= along || split >= along + segment) continue;
                        const double ratio = (split - along) / segment;
                        const Point xy = line.a.to_point() + Point(
                            coord_t(std::llround((line.b.x() - line.a.x()) * ratio)),
                            coord_t(std::llround((line.b.y() - line.a.y()) * ratio)));
                        const Point3 point(xy, height(split));
                        if (sampled.back() != point) sampled.push_back(point);
                    }
                    along += segment;
                    const Point3 point(line.b.to_point(), height(along));
                    if (sampled.back() != point) sampled.push_back(point);
                }
                path.polyline.points = std::move(sampled);
                path.polyline.fitting_result.clear();
                path.staggered_transition = true;
                planned[index(i)] = true;
            }
        }
        begin = end;
    }
    // Intentionally retain the legacy geometry for whole runs too short to
    // fit the slope bound. Locally flattening them would invalidate the next
    // layer's independently inferred entry/exit schedule. Their emitted
    // vertical material remains explicitly unresolved by analysis, not omitted.
    for (size_t i = 0; i < (closed ? count : count - 1); ++i) {
        const size_t next = (i + 1) % count;
        if (leave[i] && !planned[i]) ramp_staggered_endpoint(paths[i], false, z_offset);
        if (enter[next] && !planned[next]) ramp_staggered_endpoint(paths[next], true, z_offset);
    }
}

void detail::reconcile_short_brick_ramps(const std::vector<BrickLayer> &layers, const std::function<void()> &cancel,
                                         const SequentialGantryGeometry *gantry,
                                         const std::vector<std::vector<const ExtrusionPath *>> *layer_bridges)
{
    Lines steep;
    struct Zone { size_t first, last, offset; };
    std::vector<Zone> zones;
    double bead_radius = 0., max_offset = 0.;
    const auto native = [](const ExtrusionPath &p) {
        return p.role() == erPerimeter && (p.staggered_perimeter || p.staggered_transition) &&
            p.z_contoured && !p.nonplanar_surface && !p.nonplanar_shell && !p.nonplanar_schedule_owned &&
            !p.contour_z_generated && !p.is_force_no_extrusion() && p.np_flow.empty() && p.height > 0.;
    };
    assert(!layer_bridges || (gantry && layer_bridges->size() == layers.size()));
    for (size_t li = 0; li < layers.size(); ++li) {
        const BrickLayer &layer = layers[li];
        cancel();
        if (layer_bridges) {
            const auto &bridges = (*layer_bridges)[li];
            if (bridges.empty() || gantry->empty()) continue;
            // A bridge must retain its wall anchors. Moving it ahead
            // of those walls, or allowing a nozzle to graze their raised tops,
            // is not a clearance fix. Retire only the conflicting brick offsets.
            std::vector<PrintedToolpathObstacle> raised;
            const auto xyz = [](const Point3 &p) -> Vec3d { return p.cast<double>() * SCALING_FACTOR; };
            for_each_extrusion_path(*layer.walls, [&](const ExtrusionPath &p) {
                if (!native(p)) return;
                for (const Line3 &line : p.polyline.lines())
                    if (std::max(line.a.z(), line.b.z()) > 0)
                        raised.push_back(make_printed_toolpath_obstacle({xyz(line.a), xyz(line.b)}, p.width));
            });
            if (raised.empty()) continue;
            ToolheadObstacleBroadphase index(*gantry);
            std::vector<const PrintedToolpathObstacle *> candidates, one(1);
            std::vector<size_t> indices;
            const size_t start = steep.size();
            for (const ExtrusionPath *bridge : bridges) {
                cancel();
                for (const Line3 &line : bridge->polyline.lines()) {
                    const Vec3d a = xyz(line.a), b = xyz(line.b);
                    index.select(a, b, raised, candidates, indices);
                    for (size_t i : indices) {
                        one[0] = &raised[i];
                        if (!check_nonplanar_deposition_clearance(a, b, *gantry, one, bridge->height)) continue;
                        // A long wall can graze one short bridge anchor. Do not
                        // flatten its entire length or the rest of the layer.
                        const auto &hit = raised[i];
                        const double reach = gantry->maximum_xy_reach(hit.top_z + .001) + .5 * hit.line_width;
                        BoundingBox area = get_extents<true>(Points{line.a.to_point(), line.b.to_point()});
                        area.offset(scaled<coord_t>(reach + .002));
                        Line wall(hit.centerline.first_point(), hit.centerline.last_point());
                        if (!wall.clip_with_bbox(area)) continue;
                        if (wall.a == wall.b) ++wall.b.x();
                        steep.push_back(wall);
                        bead_radius = std::max(bead_radius, scaled<double>(.5 * hit.line_width));
                        max_offset = std::max(max_offset, scaled<double>(hit.top_z));
                    }
                }
            }
            if (steep.size() != start) {
                // Include the adjacent courses; overlapping repairs need one
                // common taper so their Z offsets agree at every junction.
                const size_t first = li == 0 ? 0 : li - 1, last = std::min(li + 1, layers.size() - 1);
                if (zones.empty() || first > zones.back().last + 1)
                    zones.push_back({first, last, start});
                else
                    zones.back().last = last;
            }
            continue;
        }
        bool has_closing = false, has_ramp = false;
        for_each_extrusion_path(*layer.walls, [&](const ExtrusionPath &p) {
            if (!native(p)) return;
            has_closing |= p.staggered_transition && !p.staggered_perimeter && p.height < layer.height - EPSILON;
            for (const auto &line : p.polyline.lines()) {
                const double dz = std::abs(double(line.b.z()) - line.a.z());
                has_ramp |= p.staggered_perimeter && dz > 0.;
                const Line xy = line.to_line();
                if (dz <= 0.5 * xy.length() + 1.) continue;
                // A single rounded XY point can still carry a Z jump.
                steep.emplace_back(xy.a, xy.a == xy.b ? Point(xy.a.x() + 1, xy.a.y()) : xy.b);
                bead_radius = std::max(bead_radius, scaled<double>(.5 * p.width));
                max_offset = std::max({max_offset, std::abs(double(line.a.z())), std::abs(double(line.b.z()))});
            }
        });
        if ((!has_closing && !has_ramp) || !gantry || gantry->empty()) continue;

        // Arachne can terminate a widening strand exactly on a turning wall.
        // They are distinct extrusion owners but share a physical junction.
        // Reordering whole owners is insufficient if the second one contains
        // both closing and raised courses. Associate their actual common XY
        // vertices, then repair only segment pairs which the toolhead hits.
        using Owner = size_t;
        std::unordered_map<Point, std::vector<Owner>, PointHash> at_vertex;
        std::set<std::pair<Owner, Owner>> joins;
        std::vector<std::pair<Owner, const ExtrusionPath *>> rising_or_closing;
        std::vector<PrintedToolpathObstacle> raised;
        std::vector<Owner> owners;
        size_t next_owner = 0;
        const auto xyz = [](const Point3 &p) -> Vec3d { return p.cast<double>() * SCALING_FACTOR; };
        const auto visit = [&](const ExtrusionEntity *entity, auto &&self) -> void {
            if (const auto *group = dynamic_cast<const ExtrusionEntityCollection *>(entity)) {
                for (const auto *child : group->entities) self(child, self);
                return;
            }
            const Owner owner = next_owner++;
            for_each_extrusion_path(*entity, [&](const ExtrusionPath &p) {
                if (p.role() != erPerimeter || p.size() < 2) return;
                for (const Point3 &point : p.polyline.points) {
                    const Point key(coord_t(std::llround(unscale_(double(point.x())) * 1000.)),
                                    coord_t(std::llround(unscale_(double(point.y())) * 1000.)));
                    auto &linked = at_vertex[key];
                    if (std::find(linked.begin(), linked.end(), owner) != linked.end()) continue;
                    for (Owner other : linked) { joins.emplace(owner, other); joins.emplace(other, owner); }
                    linked.push_back(owner);
                }
                if (!native(p)) return;
                if (!p.staggered_perimeter && p.height < layer.height - EPSILON) rising_or_closing.emplace_back(owner, &p);
                if (!p.staggered_perimeter) return;
                bool rising = false;
                for (const Line3 &line : p.polyline.lines()) {
                    if (std::max(line.a.z(), line.b.z()) <= 0) continue;
                    rising |= line.a.z() != line.b.z();
                    raised.push_back(make_printed_toolpath_obstacle({xyz(line.a), xyz(line.b)}, p.width));
                    owners.push_back(owner);
                }
                if (rising) rising_or_closing.emplace_back(owner, &p);
            });
        };
        visit(layer.walls, visit);
        if ((joins.empty() && !has_ramp) || raised.empty()) continue;
        ToolheadObstacleBroadphase index(*gantry);
        std::vector<const PrintedToolpathObstacle *> candidates, single(1);
        std::vector<size_t> indices;
        // An uphill ramp within one wall is scheduled by uphill_brick_courses.
        // Different walls cannot interleave their height bands, and the low
        // end of one ramp can hit a neighbouring crest without the centrelines
        // sharing a vertex. Test only the varying sections of these ramps.
        for (const auto &[owner, p] : rising_or_closing)
            for (const Line3 &line : p->polyline.lines()) {
                if (p->staggered_perimeter && line.a.z() == line.b.z()) continue;
                const Vec3d a = xyz(line.a), b = xyz(line.b);
                index.select(a, b, raised, candidates, indices);
                for (size_t i : indices) {
                    if (p->staggered_perimeter ? owner == owners[i] : !joins.count({owner, owners[i]})) continue;
                    single.front() = &raised[i];
                    if (!check_nonplanar_deposition_clearance(a, b, *gantry, single, p->height)) continue;
                    Line low = line.to_line();
                    Line high(raised[i].centerline.first_point(), raised[i].centerline.last_point());
                    BoundingBox low_bounds = get_extents<true>(Points{low.a, low.b}), high_bounds = raised[i].bbox;
                    const double reach = scaled<double>(gantry->maximum_xy_reach(raised[i].top_z + .001));
                    low_bounds.offset(coord_t(reach + .5 * scaled<double>(raised[i].line_width)));
                    high_bounds.offset(coord_t(reach));
                    const auto add = [&](Line edge, const BoundingBox &box) {
                        if (edge.clip_with_bbox(box)) {
                            if (edge.a == edge.b) ++edge.b.x();
                            steep.push_back(edge);
                        }
                    };
                    add(low, high_bounds);
                    add(high, low_bounds);
                    bead_radius = std::max(bead_radius, .5 * scaled<double>(std::max(raised[i].line_width, double(p->width))));
                    max_offset = std::max(max_offset, scaled<double>(raised[i].top_z));
                }
            }
    }
    if (steep.empty()) return;
    // A bridge can hit an already tapered wall. Size the second taper
    // for the full vertical stagger, including the next closing course.
    if (layer_bridges) {
        for (const auto &layer : layers) {
            cancel();
            for_each_extrusion_path(*layer.walls, [&](const ExtrusionPath &p) {
                if (native(p))
                    for (const Point3 &v : p.polyline.points) {
                        const double bottom = v.z() - scaled<double>(p.height - layer.height);
                        max_offset = std::max({max_offset, std::abs(double(v.z())), std::abs(bottom)});
                    }
            });
        }
    }
    // For a bridge the problem is local in Z as well as XY. Keep the
    // full stack for unpaired geometric defects and when a local restart
    // could need more than the ordinary half-layer brick transition.
    if (!layer_bridges || std::any_of(layers.begin(), layers.end(), [max_offset](const BrickLayer &layer) {
            return unscale_(max_offset) > 0.5 * layer.height + EPSILON;
        }))
        zones = {{0, layers.size() - 1, 0}};
    AABBTreeLines::LinesDistancer<Line> problems;
    bool adjust_top = true, adjust_bottom = true;
    const double core = std::max(2. * bead_radius, 2. * max_offset);
    double fade = std::max(core, 4. * max_offset);
    if (gantry && !gantry->empty()) {
        // Fading two flat adjacent courses independently over a single bead
        // can create a new ramp steeper than the nozzle shoulder can traverse.
        // Distance to the repair is 1-Lipschitz: choose the fade so its rise
        // over the shoulder's reach (plus the neighbour's bead and sampling
        // margin) fits below the first band. Do not propagate a local repair
        // arbitrarily far for degenerate bands; the writer still checks every
        // deposited segment against the full toolhead.
        double rise = .04; // maximum deposition contact at the nozzle tip
        for (const auto &slice : gantry->slices)
            if (slice.height > EPSILON)
                rise = std::min(rise, slice.height);
        const double reach = scaled<double>(gantry->maximum_xy_reach(unscale_(max_offset) + .001)) +
            bead_radius + .5 * core;
        if (rise > .001)
            fade = std::max(fade, std::min((layer_bridges ? 14. : 10.) * core, unscale_(max_offset) * reach / (rise - .001)));
    }
    const auto weight = [core, fade](double distance) { return std::clamp((distance - core) / fade, 0., 1.); };
    // The same XY field applies to *both* surfaces of the native bead: if its
    // original top is nominal_z + d and its height is h + e, its bottom is
    // nominal_z - h + d - e. Scaling d and e together keeps neighbouring
    // courses matched, including the entry and final realignment thickness.
    const auto repair = [&](const ExtrusionPath &p, double h) {
        ExtrusionPaths pieces;
        if (!native(p) || p.size() < 2) return pieces;
        bool changed = false;
        const auto segment = [&](const Point3 &a, const Point3 &b, double da, double db, auto &&self) -> void {
            const double length = (b.to_point() - a.to_point()).cast<double>().norm();
            // Distance to the problem set is 1-Lipschitz. Prune long lines
            // proved wholly inside or outside, but catch crossings whose two
            // endpoints are both far from a small local repair.
            const bool inside = std::max(da, db) + .5 * length <= core;
            const double extra = scaled<double>(p.height - h);
            const double min_distance = .5 * (da + db - length);
            const bool outside = min_distance >= core + fade ||
                (layer_bridges && max_offset * weight(min_distance) >=
                    std::max({std::abs(double(a.z())), std::abs(double(b.z())), std::abs(a.z() - extra), std::abs(b.z() - extra)}));
            if (!inside && !outside && length > .25 * core) {
                const Point3 mid = Line3(a, b).midpoint();
                const double dm = problems.distance_from_lines<false>(mid.to_point());
                self(a, mid, da, dm, self);
                self(mid, b, dm, db, self);
                return;
            }
            const double wa = weight(da), wb = weight(db);
            // Intersect taper limits instead of multiplying an existing ramp: each
            // surface must stay below both masks without compounding their slopes.
            const auto constrain = [&](double z, double w) {
                if (!layer_bridges) return z * w;
                if (w >= 1.) return z;
                return std::clamp(z, -max_offset * w, max_offset * w);
            };
            const double a_top = adjust_top ? constrain(a.z(), wa) : a.z();
            const double b_top = adjust_top ? constrain(b.z(), wb) : b.z();
            const Point3 first(a.to_point(), coord_t(std::llround(a_top)));
            const Point3 last(b.to_point(), coord_t(std::llround(b_top)));
            if (first == last) return;
            const double a_bottom = adjust_bottom ? constrain(a.z() - extra, wa) : a.z() - extra;
            const double b_bottom = adjust_bottom ? constrain(b.z() - extra, wb) : b.z() - extra;
            const float height = outside ? p.height : layer_bridges ?
                float(h + .5 * unscale_(a_top + b_top - a_bottom - b_bottom)) :
                float(h + .5 * (wa + wb) * (p.height - h));
            changed |= first != a || last != b || height != p.height;
            const bool nominal = first.z() == 0 && last.z() == 0 && height == float(h);
            const bool raised = !nominal && p.staggered_perimeter;
            const bool transition = !nominal && (p.staggered_transition || height != p.height);
            if (!pieces.empty() && pieces.back().height == height && pieces.back().staggered_perimeter == raised &&
                pieces.back().staggered_transition == transition && pieces.back().last_point3() == first)
                pieces.back().polyline.points.emplace_back(last);
            else {
                pieces.emplace_back(Polyline3(Points3{first, last}), p);
                ExtrusionPath &part = pieces.back();
                part.height = height;
                part.mm3_per_mm = p.mm3_per_mm * double(height) / p.height;
                part.staggered_perimeter = raised;
                part.staggered_transition = transition;
                part.z_contoured = !nominal;
            }
        };
        const Points3 &points = p.polyline.points;
        double da = problems.distance_from_lines<false>(points.front().to_point());
        for (size_t i = 1; i < points.size(); ++i) {
            const double db = problems.distance_from_lines<false>(points[i].to_point());
            segment(points[i - 1], points[i], da, db, segment);
            da = db;
        }
        if (!changed) pieces.clear();
        return pieces;
    };
    const auto rewrite = [&](ExtrusionEntity *&entity, double h, auto &&self) -> void {
        if (auto *group = dynamic_cast<ExtrusionEntityCollection *>(entity)) {
            for (auto *&child : group->entities) self(child, h, self);
        } else if (auto *path = dynamic_cast<ExtrusionPath *>(entity)) {
            auto parts = repair(*path, h);
            if (parts.size() == 1) *path = std::move(parts.front());
            else if (!parts.empty()) {
                auto *multi = new ExtrusionMultiPath(*path);
                multi->paths = std::move(parts);
                multi->inset_idx = path->inset_idx;
                delete entity;
                entity = multi;
            }
        } else {
            auto *loop = dynamic_cast<ExtrusionLoop *>(entity);
            auto *multi = dynamic_cast<ExtrusionMultiPath *>(entity);
            if (!loop && !multi) return;
            auto &paths = loop ? loop->paths : multi->paths;
            ExtrusionPaths rewritten;
            for (auto &p : paths) {
                auto parts = repair(p, h);
                if (parts.empty()) rewritten.emplace_back(std::move(p));
                else append(rewritten, std::move(parts));
            }
            paths = std::move(rewritten);
        }
    };
    for (size_t i = 0; i < zones.size(); ++i) {
        const Zone &zone = zones[i];
        const size_t end = i + 1 == zones.size() ? steep.size() : zones[i + 1].offset;
        problems = AABBTreeLines::LinesDistancer<Line>(Lines(steep.begin() + zone.offset, steep.begin() + end));
        // Each modified upper surface is the next layer's lower surface,
        // including the thinning entry and thickening exit of this zone.
        for (size_t li = zone.first; li <= zone.last + 1 && li < layers.size(); ++li) {
            cancel();
            adjust_top = li <= zone.last;
            adjust_bottom = li > zone.first || li == 0;
            const BrickLayer &layer = layers[li];
            for (auto *&entity : layer.walls->entities) rewrite(entity, layer.height, rewrite);
        }
    }
}

ExtrusionPaths detail::uphill_brick_courses(const ExtrusionPaths &paths, const SequentialGantryGeometry &gantry)
{
    bool descends = false, cross_descent = false, varies = false;
    std::optional<coord_t> previous_end;
    for (const ExtrusionPath &path : paths) {
        if (path.size() < 2 || !is_perimeter(path.role()) || path.is_force_no_extrusion() ||
            path.nonplanar_shell || path.nonplanar_surface || path.nonplanar_schedule_owned ||
            path.contour_z_generated || path.smooth_outer_wall || path.nonplanar_interlocking_wall ||
            path.nonplanar_transition || path.nonplanar_infill || path.nonplanar_replacement_remainder ||
            !path.np_flow.empty())
            return {};
        const auto &points = path.polyline.points;
        // Arachne can represent an entire raised plateau and the neighbouring
        // nominal closing course as separate, individually flat paths. Their
        // downstep still has to be ordered, just like one within a polyline.
        if (points.front().z() != 0 && !path.staggered_perimeter) return {};
        if (previous_end && *previous_end > points.front().z()) cross_descent = varies = true;
        previous_end = points.back().z();
        for (size_t i = 1; i < points.size(); ++i) {
            if (points[i].z() == points[i-1].z()) continue;
            // Only native buried brick walls have direction-independent flow.
            if (!path.staggered_perimeter || path.role() != erPerimeter || !path.can_reverse())
                return {};
            descends |= points[i].z() < points[i-1].z();
            varies = true;
        }
    }
    if (!varies || (!descends && paths.size() < 2)) return {};

    // Keep every original segment, width and cross-section. Reversing a
    // downhill ramp is preferable to lowering its crest (which would change
    // the thickness of the next layer) or relaxing the toolhead clearance.
    // Emit flat low sections before ramps and high plateaus after both ramps.
    ExtrusionPaths courses;
    for (const ExtrusionPath &path : paths) {
        const Points3 &points = path.polyline.points;
        const auto direction = [&](size_t i) {
            return (points[i].z() > points[i-1].z()) - (points[i].z() < points[i-1].z());
        };
        for (size_t begin = 0, end; begin + 1 < points.size(); begin = end) {
            const int dz = direction(begin + 1);
            end = begin + 1;
            while (end + 1 < points.size() && direction(end + 1) == dz) ++end;
            if (begin == 0 && end + 1 == points.size())
                courses.push_back(path); // preserve fitting data on unsplit flat paths
            else
                courses.emplace_back(Polyline3(Points3(points.begin() + begin, points.begin() + end + 1)), path);
            if (dz < 0) courses.back().reverse();
        }
    }
    // Two short ramps can converge within the width of one bead. Printing an
    // entire ramp first puts its crest beside the other ramp's low start.
    // Advance neighbouring ramps together in height, retaining their XYZ
    // profiles and cross-sections (including the next layer's support).
    // Isolated ramps need no extra starts. The normal swept clearance checks
    // remain authoritative for both travel and deposition on every fragment.
    std::vector<BoundingBox> bounds;
    std::vector<bool> banded(courses.size(), false);
    double min_height = std::numeric_limits<double>::max();
    coord_t floor = courses.front().first_point3().z(), crest = floor;
    for (const ExtrusionPath &p : courses) {
        bounds.push_back(get_extents<true>(p.polyline.to_polyline().points));
        bounds.back().offset(scaled<coord_t>(0.5 * p.width));
        min_height = std::min(min_height, double(p.height));
        floor = std::min(floor, p.first_point3().z());
        crest = std::max(crest, p.last_point3().z());
    }
    const double rise = unscale_(crest - floor) + .001;
    const double tip_reach = gantry.maximum_xy_reach(rise);
    // Use a common grid so paths with different layer heights stay in step.
    double band_height = std::min(.025, .1 * min_height);
    for (const auto &slice : gantry.slices)
        if (slice.height > EPSILON && slice.height <= rise)
            band_height = std::min(band_height, .5 * slice.height);
    const coord_t band = scaled<coord_t>(std::max(.001, band_height));
    const auto low_first = [](const ExtrusionPath &a, const ExtrusionPath &b) {
        return std::make_pair(a.first_point3().z(), a.last_point3().z()) <
               std::make_pair(b.first_point3().z(), b.last_point3().z());
    };
    bool inverted_neighbours = false;
    if (band > 0)
        for (size_t i = 0; i < courses.size(); ++i) {
            const coord_t lo = courses[i].first_point3().z(), hi = courses[i].last_point3().z();
            if (hi - lo <= band && (!cross_descent || inverted_neighbours)) continue;
            BoundingBox sweep = bounds[i];
            // Obstacle boxes already include their own bead half-width.
            // Bound the moving *machine* around its centerline, not just the
            // moving bead; the first non-tip band can be much wider.
            sweep.offset(scaled<coord_t>(std::max(0., tip_reach - 0.5 * courses[i].width) + .001));
            for (size_t j = 0; j < courses.size(); ++j) {
                if (i == j || courses[j].last_point3().z() <= lo || !sweep.overlap(bounds[j])) continue;
                if (cross_descent && j < i && low_first(courses[i], courses[j]))
                    inverted_neighbours = true;
                if (hi - lo > band && courses[j].first_point3().z() < hi) banded[i] = true;
                if (banded[i] && (!cross_descent || inverted_neighbours)) break;
            }
        }
    if (std::any_of(banded.begin(), banded.end(), [](bool value) { return value; })) {
        ExtrusionPaths sections;
        for (size_t i = 0; i < courses.size(); ++i) {
            ExtrusionPath &p = courses[i];
            if (!banded[i]) {
                sections.emplace_back(std::move(p));
                continue;
            }
            Points3 section{p.first_point3()};
            const coord_t last_z = p.last_point3().z();
            coord_t cut_z = (section.front().z() / band + 1) * band;
            for (const Line3 &line : p.polyline.lines()) {
                while (cut_z <= line.b.z() && cut_z < last_z) {
                    const double t = double(cut_z - line.a.z()) / double(line.b.z() - line.a.z());
                    const Point xy = line.a.to_point() + Point(
                        coord_t(std::llround((line.b.x() - line.a.x()) * t)),
                        coord_t(std::llround((line.b.y() - line.a.y()) * t)));
                    Point3 cut(xy, cut_z);
                    cut_z += band;
                    // Standard machine output rounds XY to microns. Never
                    // introduce a sample that can round into a Z-only move,
                    // regardless of the instance's sub-micron translation.
                    const auto resolvable = [](const Point3 &a, const Point3 &b) {
                        return (a.to_point() - b.to_point()).cwiseAbs().maxCoeff() >= scaled<coord_t>(.001);
                    };
                    // A densely sampled ramp can put several consecutive cuts
                    // within a micron of existing vertices. Snap to that vertex
                    // instead of skipping the height band and printing a crest
                    // before its neighbour has reached the same height.
                    if (!resolvable(cut, section.back()))
                        cut = section.back();
                    else if (!resolvable(cut, line.b))
                        cut = line.b;
                    if (cut != section.back()) section.push_back(cut);
                    if (section.size() < 2) continue;
                    sections.emplace_back(Polyline3(std::move(section)), p);
                    section = {cut};
                }
                if (section.back() != line.b) section.push_back(line.b);
            }
            if (section.size() >= 2) sections.emplace_back(Polyline3(std::move(section)), p);
        }
        courses = std::move(sections);
    } else if (!descends && !inverted_neighbours)
        return {};
    std::stable_sort(courses.begin(), courses.end(), low_first);

    // Tiny height differences can alternate between opposite ends of a wall.
    // Keep the uphill order of *every* pair within toolhead reach and choose
    // the nearest ready course elsewhere. Fixed endpoints make each bounded
    // window independent, including its incoming and outgoing travel.
    constexpr size_t window = 256;
    for (size_t first = 0; first + 3 < courses.size(); first += window) {
        const size_t n = std::min(window, courses.size() - first);
        auto *group = courses.data() + first;
        bounds.clear();
        std::array<size_t, window> pending{}, order{};
        for (size_t i = 0; i < n; ++i) {
            bounds.push_back(get_extents<true>(group[i].polyline.to_polyline().points));
            bounds.back().offset(scaled<coord_t>(tip_reach + .5 * group[i].width + .002));
            for (size_t j = 1; j < i; ++j)
                if (bounds[j].overlap(bounds[i])) ++pending[i];
        }
        const auto travel = [&](size_t a, size_t b) {
            return group[a].last_point().distance_to(group[b].first_point());
        };
        for (size_t k = 1; k + 1 < n; ++k) {
            size_t next = n;
            for (size_t i = 1; i + 1 < n; ++i)
                if (pending[i] == 0 && (next == n || travel(order[k - 1], i) < travel(order[k - 1], next)))
                    next = i;
            // Edges only go forward, so at least the first unscheduled
            // course is ready. Ties retain the original sorted order.
            assert(next < n);
            order[k] = next;
            pending[next] = n;
            for (size_t i = next + 1; i + 1 < n; ++i)
                if (bounds[next].overlap(bounds[i])) --pending[i];
        }
        order[n - 1] = n - 1;
        double before = 0., after = 0.;
        for (size_t i = 1; i < n; ++i) {
            before += travel(i - 1, i);
            after += travel(order[i - 1], order[i]);
        }
        if (after >= before) continue;
        ExtrusionPaths local;
        local.reserve(n);
        for (size_t i = 0; i < n; ++i) local.push_back(std::move(group[order[i]]));
        std::move(local.begin(), local.end(), group);
    }
    return courses;
}

Flow LayerRegion::flow(FlowRole role) const
{
    return this->flow(role, m_layer->height);
}

Flow LayerRegion::flow(FlowRole role, double layer_height) const
{
    const auto *segment = m_layer->object()->cut_segment();
    return m_region->flow(*m_layer->object(), role, layer_height,
                          m_layer->id() == 0 && (!segment || segment->is_root()));
}

Flow LayerRegion::bridging_flow(FlowRole role, bool thick_bridge) const
{
    const PrintRegion       &region         = this->region();
    const PrintRegionConfig &region_config  = region.config();
    const PrintObject       &print_object   = *this->layer()->object();
    Flow bridge_flow;
    // Here this->extruder(role) - 1 may underflow to MAX_INT, but then the get_at() will fall back to zero'th element, so everything is all right.
    auto nozzle_diameter = float(nozzle_diameter_for_filament(print_object.print()->config(), region.extruder(role), print_object.print()->filament_map_assigns_tools()));
    const ConfigOptionFloatOrPercent& bridge_width_opt = region_config.bridge_line_width;
    const double                      bridge_width      = bridge_width_opt.get_abs_value(nozzle_diameter);
    const bool                        has_bridge_width  = bridge_width > 0.;
    const double                      bridge_flow_ratio = region_config.bridge_flow;

    if (thick_bridge) {
        // The old Slic3r way (different from all other slicers): Use rounded extrusions.
        // Get the configured nozzle_diameter for the extruder associated to the flow role requested.
        float thread_diameter = has_bridge_width ? float(bridge_width) : nozzle_diameter;
        if (bridge_flow_ratio > 0.)
            thread_diameter *= float(sqrt(bridge_flow_ratio));
        bridge_flow = Flow::bridging_flow(thread_diameter, nozzle_diameter);
    } else {
        // The same way as other slicers: Use normal extrusions. Apply bridge_flow while maintaining the original spacing.
        Flow base_flow = this->flow(role);
        if (has_bridge_width)
            base_flow = Flow(float(bridge_width), base_flow.height(), nozzle_diameter);
        bridge_flow = base_flow.with_flow_ratio(bridge_flow_ratio);
    }
    return bridge_flow;

}

// Fill in layerm->fill_surfaces by trimming the layerm->slices by the cummulative layerm->fill_surfaces.
void LayerRegion::slices_to_fill_surfaces_clipped()
{
    // Note: this method should be idempotent, but fill_surfaces gets modified 
    // in place. However we're now only using its boundaries (which are invariant)
    // so we're safe. This guarantees idempotence of prepare_infill() also in case
    // that combine_infill() turns some fill_surface into VOID surfaces.
    // Collect polygons per surface type.
    std::array<SurfacesPtr, size_t(stCount)> by_surface;
    for (Surface &surface : this->slices.surfaces)
        by_surface[size_t(surface.surface_type)].emplace_back(&surface);
    // Trim surfaces by the fill_boundaries.
    this->fill_surfaces.surfaces.clear();
    const Polygons fill_boundaries = to_polygons(this->fill_expolygons);
    for (size_t surface_type = 0; surface_type < size_t(stCount); ++ surface_type) {
        const SurfacesPtr &this_surfaces = by_surface[surface_type];
        if (! this_surfaces.empty())
            this->fill_surfaces.append(intersection_ex_by_piece(to_expolygons(this_surfaces), fill_boundaries), SurfaceType(surface_type));
    }
}

void LayerRegion::make_perimeters(const SurfaceCollection &slices, const LayerRegionPtrs &compatible_regions, SurfaceCollection* fill_surfaces, ExPolygons* fill_no_overlap)
{
    this->perimeters.clear();
    this->thin_fills.clear();

    const PrintConfig       &print_config  = this->layer()->object()->print()->config();
    const PrintRegionConfig &region_config = this->region().config();
    const PrintObjectConfig& object_config = this->layer()->object()->config();
    // This needs to be in sync with PrintObject::_slice() slicing_mode_normal_below_layer!
    bool spiral_mode = this->is_spiral_vase_active();

    double model_rotation_rad = 0.0;
    if (region_config.align_infill_direction_to_model) {
        auto m = this->layer()->object()->trafo().matrix();
        model_rotation_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
    }
    PerimeterGenerator g(
        // input:
        &slices,
        &compatible_regions,
        this->layer()->height,
        this->layer()->slice_z,
        this->flow(frPerimeter),
        &region_config,
        &this->layer()->object()->config(),
        &print_config,
        spiral_mode,
        model_rotation_rad,
        
        // output:
        &this->perimeters,
        &this->thin_fills,
        fill_surfaces,
        //BBS
        fill_no_overlap
    );
    if (const auto cut = nonplanar_top_layer_cut(*this->layer()); cut && !cut->empty())
        g.nonplanar_clearance_boundary = offset_ex(*cut,
            float(scale_(std::max(this->flow(frPerimeter).width(), this->flow(frExternalPerimeter).width()))));
    
    if (this->layer()->upper_layer != NULL)
        g.upper_slices = &this->layer()->upper_layer->lslices;

    int region_id = this->region().print_object_region_id();
    if (this->layer()->upper_layer != NULL)
        g.upper_slices_same_region = &this->layer()->upper_layer->get_region(region_id)->slices;

    g.layer_id              = (int)this->layer()->id();
    if (const auto *segment = this->layer()->object()->cut_segment(); segment && !segment->is_root())
        ++g.layer_id; // The first course of a child is not a bed-adhering first layer.
    g.ext_perimeter_flow    = this->flow(frExternalPerimeter);
    // Arc-overhang bottom surfaces replace unsupported wall segments. Keep any
    // remaining bridge perimeter anchors at ordinary perimeter flow: applying
    // thick/overextruded bridge flow to them makes the free edge sag before the
    // arc family can bond to it.
    g.overhang_flow         = region_config.arc_overhang_enabled ?
                                  this->flow(frPerimeter) :
                                  this->bridging_flow(frPerimeter, object_config.thick_bridges);
    g.solid_infill_flow     = this->flow(frSolidInfill);

    // Cumulative sum of polygons over all the regions, less what the lower layer could not print.
    ExPolygons lower_slices;
    if (this->layer()->lower_layer != nullptr) {
        lower_slices   = g.printable_slices(this->layer()->lower_layer->lslices);
        g.lower_slices = &lower_slices;
    }

    if (this->layer()->object()->config().wall_generator.value == PerimeterGeneratorType::Arachne && !spiral_mode)
        g.process_arachne();
    else
        g.process_classic();

    // Staggering splits paths and changes heights, not bead widths. The
    // curved transition's radius probe only needs the unsplit widths. Its
    // subsequent clearance test and the real print still generate every ramp.
    if (brick_perimeters_enabled(region_config) && this->layer()->lower_layer != nullptr &&
        !spiral_mode && !nonplanar_width_probe(*this->layer())) {
        const double offset_ratio = region_config.staggered_perimeter_offset.get_abs_value(1.);
        const coord_t z_offset = scale_(this->layer()->height * offset_ratio);
        if (z_offset > 0) {
            // Brick ownership must stay inside this material/print region.
            // Aggregate object coverage lets a neighboring colour authorize a
            // raised inner-wall fragment on the other side of the region
            // boundary. The fragment then crosses that region's outer wall
            // even though it remains inside the aggregate model silhouette.
            const ExPolygons current_region_coverage = union_ex(
                to_polygons(this->slices.surfaces));
            const ExPolygons lower_region_coverage = union_ex(to_polygons(
                this->layer()->lower_layer->get_region(region_id)->slices.surfaces));
            const ExPolygons upper_coverage =
                this->layer()->upper_layer == nullptr ? ExPolygons{} :
                intersection_ex(lower_region_coverage, union_ex(to_polygons(
                    this->layer()->upper_layer->get_region(region_id)
                        ->slices.surfaces)));
            // A raised entry bead is taller than a normal wall bead. It must
            // be buried above AND supported below; upper coverage alone admits
            // outward overhangs, leaving the thick bead exposed underneath.
            ExPolygons lower_staggered_coverage;
            // Perimeters are generated in parallel across layers, so course
            // continuity must be derived from slice geometry rather than from
            // whether the lower layer's path entities happen to be ready. A
            // previous brick course can exist only where the same buried wall
            // corridor exists in both the current and lower slices. Layer zero
            // is deliberately conventional, making layer one an entry course.
            if (this->layer()->lower_layer->lower_layer != nullptr) {
                const coord_t clearance = scale_(0.5 * this->flow(frPerimeter).width()) +
                    coord_t(SCALED_EPSILON);
                lower_staggered_coverage = intersection_ex(
                    shrink_ex(current_region_coverage, clearance),
                    shrink_ex(lower_region_coverage, clearance));
                // Apply the same support rule to the inferred previous course
                // so an unsupported lower wall cannot create a half-height exit.
                lower_staggered_coverage = intersection_ex(lower_staggered_coverage,
                    shrink_ex(union_ex(to_polygons(this->layer()->lower_layer->lower_layer
                        ->get_region(region_id)->slices.surfaces)), clearance));
            }
            const ExPolygons empty;
            StaggerCoverage coverage{current_region_coverage, upper_coverage, lower_staggered_coverage,
                this->layer()->lower_layer->lower_layer == nullptr ? empty : lower_region_coverage};
            // Bound the extra worker-local offsets on highly detailed layers.
            coverage.parallel_inner = !g.nonplanar_clearance_boundary.empty() &&
                object_config.wall_generator.value == PerimeterGeneratorType::Arachne &&
                region_config.staggered_perimeters_inner_only.value && count_points(upper_coverage) <= 32768;
            apply_staggered_perimeters(this->perimeters, -1, z_offset,
                                       region_config.staggered_perimeters_inner_only.value, coverage);
        }
    }
    if (region_config.perimeter_layering.value ==
            PerimeterLayeringMode::SmoothOuterWall &&
        this->layer()->lower_layer != nullptr && !spiral_mode) {
        const double target_height = region_config.smooth_outer_wall_layer_height.value;
        if (target_height > EPSILON && this->layer()->height > target_height + EPSILON) {
            const ExPolygons changed_footprint = union_ex(
                diff_ex(this->layer()->lslices,
                        this->layer()->lower_layer->lslices,
                        ApplySafetyOffset::No),
                diff_ex(this->layer()->lower_layer->lslices,
                        this->layer()->lslices,
                        ApplySafetyOffset::No));
            apply_smooth_outer_wall_courses(
                this->perimeters, this->layer()->height, target_height,
                changed_footprint);
        }
    }
    if ((region_config.perimeter_layering.value ==
             PerimeterLayeringMode::InterlockingWalls ||
         region_config.perimeter_layering.value ==
             PerimeterLayeringMode::Nonplanar) &&
        this->layer()->lower_layer != nullptr &&
        this->layer()->upper_layer != nullptr && !spiral_mode) {
        const double depth = std::min(
            region_config.interlocking_wall_amplitude.value,
            0.45 * this->layer()->height);
        apply_nonplanar_interlocking_walls(
            this->perimeters, -1, depth,
            region_config.interlocking_wall_wavelength.value,
            region_config.interlocking_wall_resolution.value,
            int(this->layer()->id()), this->layer()->upper_layer->lslices);
    }
}

#if 1

// Extract surfaces of given type from surfaces, extract fill (layer) thickness of one of the surfaces.
static ExPolygons fill_surfaces_extract_expolygons(Surfaces &surfaces, std::initializer_list<SurfaceType> surface_types, double &thickness)
{
    size_t cnt = 0;
    for (const Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end()) {
            ++cnt;
            thickness = surface.thickness;
        }
    if (cnt == 0)
        return {};

    ExPolygons out;
    out.reserve(cnt);
    for (Surface &surface : surfaces)
        if (std::find(surface_types.begin(), surface_types.end(), surface.surface_type) != surface_types.end())
            out.emplace_back(std::move(surface.expolygon));
    return out;
}

struct ExpansionZone
{
    ExPolygons                           expolygons;
    Algorithm::RegionExpansionParameters parameters;
    bool                                 expanded_into = false;
};

// Cache for detecting bridge orientation and merging regions with overlapping expansions.
struct Bridge {
    ExPolygon expolygon;
    uint32_t group_id;
    std::vector<Algorithm::RegionExpansionEx>::const_iterator bridge_expansion_begin;
    std::optional<double> angle{std::nullopt};
};

// Group the bridge surfaces by overlaps.
uint32_t group_id(std::vector<Bridge> &bridges, uint32_t src_id) {
    uint32_t group_id = bridges[src_id].group_id;
    while (group_id != src_id) {
        src_id = group_id;
        group_id = bridges[src_id].group_id;
    }
    bridges[src_id].group_id = group_id;
    return group_id;
};

std::vector<Bridge> get_grouped_bridges(
    ExPolygons&& bridge_expolygons,
    const std::vector<Algorithm::RegionExpansionEx>& bridge_expansions
) {
    using namespace Algorithm;

    std::vector<Bridge> result;
    {
        result.reserve(bridge_expansions.size());
        uint32_t group_id = 0;
        for (ExPolygon& expolygon : bridge_expolygons)
            result.push_back({ std::move(expolygon), group_id ++, bridge_expansions.end() });
    }


    // Detect overlaps of bridge anchors inside their respective shell regions.
    // bridge_expansions are sorted by boundary id and source id.
    for (auto expansion_iterator = bridge_expansions.begin(); expansion_iterator != bridge_expansions.end();) {
        auto boundary_region_begin = expansion_iterator;
        auto boundary_region_end = std::find_if(
            next(expansion_iterator),
            bridge_expansions.end(),
            [&](const RegionExpansionEx& expansion){
                return expansion.boundary_id != expansion_iterator->boundary_id;
            }
        );

        // Cache of bboxes per expansion boundary.
        std::vector<BoundingBox> bounding_boxes;
        bounding_boxes.reserve(std::distance(boundary_region_begin, boundary_region_end));
        std::transform(
            boundary_region_begin,
            boundary_region_end,
            std::back_inserter(bounding_boxes),
            [](const RegionExpansionEx& expansion){
                return get_extents(expansion.expolygon.contour);
            }
        );

        // For each bridge anchor of the current source:
        for (;expansion_iterator != boundary_region_end; ++expansion_iterator) {
            auto candidate_iterator = std::next(expansion_iterator);
            for (;candidate_iterator != boundary_region_end; ++candidate_iterator) {
                const BoundingBox& current_bounding_box{
                    bounding_boxes[expansion_iterator - boundary_region_begin]
                };
                const BoundingBox& candidate_bounding_box{
                    bounding_boxes[candidate_iterator - boundary_region_begin]
                };
                if (
                    expansion_iterator->src_id != candidate_iterator->src_id
                    && current_bounding_box.overlap(candidate_bounding_box)
                    // One may ignore holes, they are irrelevant for intersection test.
                    && !intersection(expansion_iterator->expolygon.contour, candidate_iterator->expolygon.contour).empty()
                ) {
                    // The two bridge regions intersect. Give them the same (lower) group id.
                    uint32_t id  = group_id(result, expansion_iterator->src_id);
                    uint32_t id2 = group_id(result, candidate_iterator->src_id);
                    if (id < id2)
                        result[id2].group_id = id;
                    else
                        result[id].group_id = id2;
                }
            }
        }
    }
    return result;
}

void detect_bridge_directions(
    const Algorithm::WaveSeeds& bridge_anchors,
    std::vector<Bridge>& bridges,
    const std::vector<ExpansionZone>& expansion_zones,
    const Polygons& other_regions_anchors
) {
    if (expansion_zones.empty()) {
        throw std::runtime_error("At least one expansion zone must exist!");
    }
    auto it_bridge_anchor = bridge_anchors.begin();
    for (uint32_t bridge_id = 0; bridge_id < uint32_t(bridges.size()); ++ bridge_id) {
        Bridge &bridge = bridges[bridge_id];
        Polygons anchor_areas = ClipperUtils::clip_clipper_polygons_with_subject_bbox(
            other_regions_anchors, get_extents(bridge.expolygon).inflated(SCALED_EPSILON * 2));
        int32_t last_anchor_id = -1;
        for (; it_bridge_anchor != bridge_anchors.end() && it_bridge_anchor->src == bridge_id; ++ it_bridge_anchor) {
            if (last_anchor_id != int(it_bridge_anchor->boundary)) {
                last_anchor_id = int(it_bridge_anchor->boundary);

                unsigned start_index{};
                unsigned end_index{};
                for (const ExpansionZone& expansion_zone: expansion_zones) {
                    end_index += expansion_zone.expolygons.size();
                    if (last_anchor_id < static_cast<int64_t>(end_index)) {
                        append(anchor_areas, to_polygons(expansion_zone.expolygons[last_anchor_id - start_index]));
                        break;
                    }
                    start_index += expansion_zone.expolygons.size();
                }
            }
        }
        Lines lines{to_lines(diff_pl(to_polylines(bridge.expolygon), expand(anchor_areas, float(SCALED_EPSILON))))};
        auto [bridging_dir, unsupported_dist] = detect_bridging_direction(lines, to_polygons(bridge.expolygon));
        bridge.angle = M_PI + std::atan2(bridging_dir.y(), bridging_dir.x());

        if constexpr (false) {
            coordf_t    stroke_width = scale_(0.06);
            BoundingBox bbox         = get_extents(anchor_areas);
            bbox.merge(get_extents(bridge.expolygon));
            bbox.offset(scale_(1.));
            ::Slic3r::SVG
                svg(debug_out_path(("bridge" + std::to_string(*bridge.angle) + "_" /* + std::to_string(this->layer()->bottom_z())*/).c_str()),
                bbox);
            svg.draw(bridge.expolygon, "cyan");
            svg.draw(lines, "green", stroke_width);
            svg.draw(anchor_areas, "red");
        }
    }
}

Surfaces merge_bridges(
    std::vector<Bridge>& bridges,
    const std::vector<Algorithm::RegionExpansionEx>& bridge_expansions,
    const float closing_radius
) {
    for (auto it = bridge_expansions.begin(); it != bridge_expansions.end(); ) {
        bridges[it->src_id].bridge_expansion_begin = it;
        uint32_t src_id = it->src_id;
        for (++ it; it != bridge_expansions.end() && it->src_id == src_id; ++ it) ;
    }

    Surfaces result;
    for (uint32_t bridge_id = 0; bridge_id < uint32_t(bridges.size()); ++ bridge_id) {
        if (group_id(bridges, bridge_id) == bridge_id) {
            // Head of the group.
            Polygons acc;
            for (uint32_t bridge_id2 = bridge_id; bridge_id2 < uint32_t(bridges.size()); ++ bridge_id2)
                if (group_id(bridges, bridge_id2) == bridge_id) {
                    append(acc, to_polygons(std::move(bridges[bridge_id2].expolygon)));
                    auto it_bridge_expansion = bridges[bridge_id2].bridge_expansion_begin;
                    assert(it_bridge_expansion == bridge_expansions.end() || it_bridge_expansion->src_id == bridge_id2);
                    for (; it_bridge_expansion != bridge_expansions.end() && it_bridge_expansion->src_id == bridge_id2; ++ it_bridge_expansion)
                        append(acc, to_polygons(it_bridge_expansion->expolygon));
                }
            //FIXME try to be smart and pick the best bridging angle for all?
            if (!bridges[bridge_id].angle) {
                assert(false && "Bridge angle must be pre-calculated!");
            }
            Surface templ{ stBottomBridge, {} };
            templ.bridge_angle = bridges[bridge_id].angle ? *bridges[bridge_id].angle : -1;
            //NOTE: The current regularization of the shells can create small unasigned regions in the object (E.G. benchy)
            // without the following closing operation, those regions will stay unfilled and cause small holes in the expanded surface.
            // look for narrow_ensure_vertical_wall_thickness_region_radius filter.
            ExPolygons final = closing_ex(acc, closing_radius);
            // without safety offset, artifacts are generated (GH #2494)
            // union_safety_offset_ex(acc)
            for (ExPolygon &ex : final)
                result.emplace_back(templ, std::move(ex));
        }
    }
    return result;
}

struct ExpansionResult {
    Algorithm::WaveSeeds anchors;
    std::vector<Algorithm::RegionExpansionEx> expansions;
};

ExpansionResult expand_expolygons(
    const ExPolygons& expolygons,
    std::vector<ExpansionZone>& expansion_zones
) {
    using namespace Algorithm;
    WaveSeeds bridge_anchors;
    std::vector<RegionExpansionEx> bridge_expansions;

    unsigned processed_bridges_count = 0;
    for (ExpansionZone& expansion_zone : expansion_zones) {
        WaveSeeds seeds{wave_seeds(
            expolygons,
            expansion_zone.expolygons,
            expansion_zone.parameters.tiny_expansion,
            true
        )};
        std::vector<RegionExpansionEx> expansions{propagate_waves_ex(
            seeds,
            expansion_zone.expolygons,
            expansion_zone.parameters
        )};

        for (WaveSeed &seed : seeds)
            seed.boundary += processed_bridges_count;
        for (RegionExpansionEx &expansion : expansions)
            expansion.boundary_id += processed_bridges_count;

        expansion_zone.expanded_into = ! expansions.empty();

        append(bridge_anchors, std::move(seeds));
        append(bridge_expansions, std::move(expansions));

        processed_bridges_count += expansion_zone.expolygons.size();
    }
    return {bridge_anchors, bridge_expansions};
}

// Extract bridging surfaces from "surfaces", expand them into "shells" using expansion_params,
// detect bridges.
// Trim "shells" by the expanded bridges.
Surfaces expand_bridges_detect_orientations(
    Surfaces &surfaces,
    std::vector<ExpansionZone>& expansion_zones,
    const float closing_radius,
    const Polygons& other_regions_anchors
)
{

    double thickness;
    ExPolygons bridge_expolygons = fill_surfaces_extract_expolygons(surfaces, {stBottomBridge}, thickness);
    if (bridge_expolygons.empty())
        return {};

    // Calculate bridge anchors and their expansions in their respective shell region.
    ExpansionResult expansion_result{expand_expolygons(
        bridge_expolygons,
        expansion_zones
    )};

    std::vector<Bridge> bridges{get_grouped_bridges(
        std::move(bridge_expolygons),
        expansion_result.expansions
    )};
    bridge_expolygons.clear();

    std::sort(expansion_result.anchors.begin(), expansion_result.anchors.end(), Algorithm::lower_by_src_and_boundary);
    detect_bridge_directions(expansion_result.anchors, bridges, expansion_zones, other_regions_anchors);

    // Merge the groups with the same group id, produce surfaces by merging source overhangs with their newly expanded anchors.
    std::sort(expansion_result.expansions.begin(), expansion_result.expansions.end(), [](auto &l, auto &r) {
        return l.src_id < r.src_id || (l.src_id == r.src_id && l.boundary_id < r.boundary_id);
    });
    Surfaces out{merge_bridges(bridges, expansion_result.expansions, closing_radius)};

    // Clip by the expanded bridges.
    for (ExpansionZone& expansion_zone : expansion_zones)
        if (expansion_zone.expanded_into)
            expansion_zone.expolygons = diff_ex(expansion_zone.expolygons, out);
    return out;
}

Surfaces expand_merge_surfaces(
    Surfaces &surfaces,
    SurfaceType surface_type,
    std::vector<ExpansionZone>& expansion_zones,
    const float closing_radius,
    const ExPolygons& fill_boundaries,
    const double bridge_angle = -1
)
{
    using namespace Slic3r::Algorithm;

    double thickness;
    ExPolygons src = fill_surfaces_extract_expolygons(surfaces, {surface_type}, thickness);
    if (src.empty())
        return {};

    unsigned processed_expolygons_count = 0;
    std::vector<RegionExpansion> expansions;
    for (ExpansionZone& expansion_zone : expansion_zones) {
        std::vector<RegionExpansion> zone_expansions = propagate_waves(src, expansion_zone.expolygons, expansion_zone.parameters);

        for (RegionExpansion &expansion : zone_expansions)
            expansion.boundary_id += processed_expolygons_count;

        processed_expolygons_count += expansion_zone.expolygons.size();
        append(expansions, std::move(zone_expansions));
    }

    std::vector<ExPolygon> expanded = merge_expansions_into_expolygons(ExPolygons(src), std::move(expansions));
    //NOTE: The current regularization of the shells can create small unasigned regions in the object (E.G. benchy)
    // without the following closing operation, those regions will stay unfilled and cause small holes in the expanded surface.
    // look for narrow_ensure_vertical_wall_thickness_region_radius filter.
    // ORCA: the closing must not fuse the fills on both sides of a wall.
    const ExPolygons closed = closing_ex(expanded, closing_radius);
    // Closing regularizes the expansion and must not remove its classified
    // source surfaces through offset rounding. Only added coverage is clipped
    // to the fill boundary; the sources were already clipped when classified.
    expanded = union_ex(src, intersection_ex(closed, fill_boundaries));
    // Trim the zones by the expanded expolygons. ORCA: all of them, the closing reaches into zones not expanded into.
    for (ExpansionZone& expansion_zone : expansion_zones)
        expansion_zone.expolygons = diff_ex(expansion_zone.expolygons, expanded);

    Surface templ{ surface_type, {} };
    templ.bridge_angle = bridge_angle;
    Surfaces out;
    out.reserve(expanded.size());
    for (auto &expoly : expanded)
        out.emplace_back(templ, std::move(expoly));
    return out;
}

void LayerRegion::process_external_surfaces(const Layer *lower_layer, const Polygons *lower_layer_covered)
{
    using namespace Slic3r::Algorithm;

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("4_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // Width of the perimeters.
    float shell_width = 0;
    float expansion_min = 0;
    if (int num_perimeters = this->region().config().wall_loops; num_perimeters > 0) {
        Flow external_perimeter_flow = this->flow(frExternalPerimeter);
        Flow perimeter_flow          = this->flow(frPerimeter);
        shell_width  = 0.5f * external_perimeter_flow.scaled_width() + external_perimeter_flow.scaled_spacing();
        shell_width += perimeter_flow.scaled_spacing() * (num_perimeters - 1);
        expansion_min = perimeter_flow.scaled_spacing();
    } else {
        // TODO: Maybe there is better solution when printing with zero perimeters, but this works reasonably well, given the situation
        shell_width   = float(SCALED_EPSILON);
        expansion_min = float(SCALED_EPSILON);;
    }

    // Scaled expansions of the respective external surfaces.
    float                           expansion_top           = shell_width * sqrt(2.);
    float                           expansion_bottom        = expansion_top;
    float                           expansion_bottom_bridge = expansion_top;
    // Expand by waves of expansion_step size (expansion_step is scaled), but with no more steps than max_nr_expansion_steps.
    const float                     expansion_step          = scaled<float>(0.1);
    // Don't take more than max_nr_steps for small expansion_step.
    static constexpr const size_t   max_nr_expansion_steps  = 5;
    // Radius (with added epsilon) to absorb empty regions emering from regularization of ensuring, viz  const float narrow_ensure_vertical_wall_thickness_region_radius = 0.5f * 0.65f * min_perimeter_infill_spacing;
    const float closing_radius = 0.55f * 0.65f * 1.05f * this->flow(frSolidInfill).scaled_spacing();

    // Expand the top / bottom / bridge surfaces into the shell thickness solid infills.
    double     layer_thickness;
    ExPolygons shells = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, { stInternalSolid }, layer_thickness));
    ExPolygons sparse = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, {stInternal}, layer_thickness));
    ExPolygons top_expolygons = union_ex(fill_surfaces_extract_expolygons(this->fill_surfaces.surfaces, {stTop}, layer_thickness));
    const auto expansion_params_into_sparse_infill = RegionExpansionParameters::build(expansion_min, expansion_step, max_nr_expansion_steps);
    const auto expansion_params_into_solid_infill  = RegionExpansionParameters::build(expansion_bottom_bridge, expansion_step, max_nr_expansion_steps);

    std::vector<ExpansionZone> expansion_zones{
        ExpansionZone{std::move(shells), expansion_params_into_solid_infill},
        ExpansionZone{std::move(sparse), expansion_params_into_sparse_infill},
        ExpansionZone{std::move(top_expolygons), expansion_params_into_solid_infill},
    };

    SurfaceCollection bridges;
    {
        BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges. layer" << this->layer()->print_z;
        // ORCA: Relative/Align Bridge Angle
        const auto  &region_config    = this->region().config();
        const double custom_angle_deg = region_config.bridge_angle.value;
        const bool   relative_angle   = region_config.relative_bridge_angle.value;
        const double custom_angle_rad = Geometry::deg2rad(custom_angle_deg);

        double align_offset_rad = 0.0;
        if (region_config.align_infill_direction_to_model) {
            auto m = this->layer()->object()->trafo().matrix();
            align_offset_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
        }

        // Orca: The supported parts of the other regions anchor a bridge as well, as one segmented into a region of its own.
        Polygons other_regions_anchors;
        if (lower_layer != nullptr && this->fill_surfaces.has(stBottomBridge))
            for (const LayerRegion *other : this->layer()->regions())
                if (other != this)
                    polygons_append(other_regions_anchors, intersection(other->slices.surfaces, lower_layer->lslices));

        bridges.surfaces = (custom_angle_deg > 0.0 && !relative_angle) ?
            expand_merge_surfaces(this->fill_surfaces.surfaces, stBottomBridge, expansion_zones, closing_radius, this->fill_expolygons, custom_angle_rad + align_offset_rad) :
            expand_bridges_detect_orientations(this->fill_surfaces.surfaces, expansion_zones, closing_radius, other_regions_anchors);
        if (custom_angle_deg > 0.0 && relative_angle) {
            for (Surface &bridge_surface : bridges.surfaces) {
                if (bridge_surface.bridge_angle >= 0)
                    bridge_surface.bridge_angle += custom_angle_rad;
            }
        }
        BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges - done";
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        {
            static int iRun = 0;
            bridges.export_to_svg(debug_out_path("bridges-after-grouping-%d.svg", iRun++).c_str(), true);
        }
#endif
    }

    this->fill_surfaces.remove_types({stTop});
    {
        Surface top_templ(stTop, {});
        top_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones.back().expolygons), top_templ);
    }

    expansion_zones.pop_back();

    expansion_zones.at(0).parameters = RegionExpansionParameters::build(expansion_bottom, expansion_step, max_nr_expansion_steps);
    Surfaces bottoms = expand_merge_surfaces(this->fill_surfaces.surfaces, stBottom, expansion_zones, closing_radius, this->fill_expolygons);

    expansion_zones.at(0).parameters = RegionExpansionParameters::build(expansion_top, expansion_step, max_nr_expansion_steps);
    Surfaces tops = expand_merge_surfaces(this->fill_surfaces.surfaces, stTop, expansion_zones, closing_radius, this->fill_expolygons);

    // turn too small internal regions into solid regions according to the user setting
    if (!this->layer()->object()->print()->config().spiral_mode && !this->is_spiral_vase_active() && this->region().config().sparse_infill_density.value > 0) {
        // scaling an area requires two calls!
        double min_area = scale_(scale_(this->region().config().minimum_sparse_infill_area.value));
        ExPolygons small_regions{};
        expansion_zones[1].expolygons.erase(std::remove_if(expansion_zones[1].expolygons.begin(), expansion_zones[1].expolygons.end(), [min_area, &small_regions](ExPolygon& ex_polygon) {
            if (ex_polygon.area() <= min_area) {
                small_regions.push_back(ex_polygon);
                return true;
            }
            return false;
        }), expansion_zones[1].expolygons.end());

        if (!small_regions.empty()) {
            expansion_zones[0].expolygons = union_ex(expansion_zones[0].expolygons, small_regions);
        }
    }

//    this->fill_surfaces.remove_types({ stBottomBridge, stBottom, stTop, stInternal, stInternalSolid });
    this->fill_surfaces.clear();
    unsigned zones_expolygons_count = 0;
    for (const ExpansionZone& zone : expansion_zones)
        zones_expolygons_count += zone.expolygons.size();
    reserve_more(this->fill_surfaces.surfaces, zones_expolygons_count + bridges.size() + bottoms.size() + tops.size());
    {
        Surface solid_templ(stInternalSolid, {});
        solid_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones[0].expolygons), solid_templ);
    }
    {
        Surface sparse_templ(stInternal, {});
        sparse_templ.thickness = layer_thickness;
        this->fill_surfaces.append(std::move(expansion_zones[1].expolygons), sparse_templ);
    }
    this->fill_surfaces.append(std::move(bridges.surfaces));
    this->fill_surfaces.append(std::move(bottoms));
    this->fill_surfaces.append(std::move(tops));

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("4_process_external_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}
#else

//#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtMiter, 3.
//#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtMiter, 1.5
#define EXTERNAL_SURFACES_OFFSET_PARAMETERS jtSquare, 0.

void LayerRegion::process_external_surfaces(const Layer *lower_layer, const Polygons *lower_layer_covered)
{
    const bool      has_infill = this->region().config().sparse_infill_density.value > 0.;
    //BBS
    auto nozzle_diameter = this->region().nozzle_dmr_avg(this->layer()->object()->print()->config());
    const float margin = float(scale_(EXTERNAL_INFILL_MARGIN));
    const float bridge_margin = std::min(float(scale_(BRIDGE_INFILL_MARGIN)), float(scale_(nozzle_diameter * BRIDGE_INFILL_MARGIN / 0.4)));

    // BBS
    const PrintObjectConfig& object_config = this->layer()->object()->config();

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */

    // 1) Collect bottom and bridge surfaces, each of them grown by a fixed 3mm offset
    // for better anchoring.
    // Bottom surfaces, grown.
    Surfaces                    bottom;
    // Bridge surfaces, initialy not grown.
    Surfaces                    bridges;
    // Top surfaces, grown.
    Surfaces                    top;
    // Internal surfaces, not grown.
    Surfaces                    internal;
    // Areas, where an infill of various types (top, bottom, bottom bride, sparse, void) could be placed.
    Polygons                    fill_boundaries = to_polygons(this->fill_expolygons);
    Polygons  					lower_layer_covered_tmp;

    // Collect top surfaces and internal surfaces.
    // Collect fill_boundaries: If we're slicing with no infill, we can't extend external surfaces over non-existent infill.
    // This loop destroys the surfaces (aliasing this->fill_surfaces.surfaces) by moving into top/internal/fill_boundaries!

    {
        // Voids are sparse infills if infill rate is zero.
        Polygons voids;

        double max_grid_area = -1;
        if (this->layer()->lower_layer != nullptr)
            max_grid_area = this->layer()->lower_layer->get_sparse_infill_max_void_area();
        for (const Surface &surface : this->fill_surfaces.surfaces) {
            if (surface.is_top()) {
                // Collect the top surfaces, inflate them and trim them by the bottom surfaces.
                // This gives the priority to bottom surfaces.
                if (max_grid_area < 0 || surface.expolygon.area() < max_grid_area)
                    surfaces_append(top, offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS), surface);
                else
                    //BBS: Don't need to expand too much in this situation. Expand 3mm to eliminate hole and 1mm for contour
                    surfaces_append(top, intersection_ex(offset(surface.expolygon.contour, margin / 3.0, EXTERNAL_SURFACES_OFFSET_PARAMETERS),
                                                         offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS)), surface);
            } else if (surface.surface_type == stBottom || (surface.surface_type == stBottomBridge && lower_layer == nullptr)) {
                // Grown by 3mm.
                surfaces_append(bottom, offset_ex(surface.expolygon, margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS), surface);
            } else if (surface.surface_type == stBottomBridge) {
                if (! surface.empty())
                    bridges.emplace_back(surface);
            }
            if (surface.is_internal()) {
            	assert(surface.surface_type == stInternal || surface.surface_type == stInternalSolid);
            	if (! has_infill && lower_layer != nullptr)
            		polygons_append(voids, surface.expolygon);
            	internal.emplace_back(std::move(surface));
            }
        }
        if (! has_infill && lower_layer != nullptr && ! voids.empty()) {
        	// Remove voids from fill_boundaries, that are not supported by the layer below.
            if (lower_layer_covered == nullptr) {
            	lower_layer_covered = &lower_layer_covered_tmp;
            	lower_layer_covered_tmp = to_polygons(lower_layer->lslices);
            }
            if (! lower_layer_covered->empty())
            	voids = diff(voids, *lower_layer_covered);
            fill_boundaries = diff(fill_boundaries, voids);
        }
    }

#if 0
    {
        static int iRun = 0;
        bridges.export_to_svg(debug_out_path("bridges-before-grouping-%d.svg", iRun ++), true);
    }
#endif

    if (bridges.empty())
    {
        fill_boundaries = union_safety_offset(fill_boundaries);
    } else
    {
        // 1) Calculate the inflated bridge regions, each constrained to its island.
        ExPolygons               fill_boundaries_ex = union_safety_offset_ex(fill_boundaries);
        std::vector<Polygons>    bridges_grown;
        std::vector<BoundingBox> bridge_bboxes;

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
        {
            static int iRun = 0;
            SVG svg(debug_out_path("3_process_external_surfaces-fill_regions-%d.svg", iRun ++).c_str(), get_extents(fill_boundaries_ex));
            svg.draw(fill_boundaries_ex);
            svg.draw_outline(fill_boundaries_ex, "black", "blue", scale_(0.05)); 
            svg.Close();
        }

//        export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
 
        {
            // Bridge expolygons, grown, to be tested for intersection with other bridge regions.
            std::vector<BoundingBox> fill_boundaries_ex_bboxes = get_extents_vector(fill_boundaries_ex);
            bridges_grown.reserve(bridges.size());
            bridge_bboxes.reserve(bridges.size());
            for (size_t i = 0; i < bridges.size(); ++ i) {
                // Find the island of this bridge.
                const Point pt = bridges[i].expolygon.contour.points.front();
                int idx_island = -1;
                for (int j = 0; j < int(fill_boundaries_ex.size()); ++ j)
                    if (fill_boundaries_ex_bboxes[j].contains(pt) && 
                        fill_boundaries_ex[j].contains(pt)) {
                        idx_island = j;
                        break;
                    }
                // Grown by 3mm.
                //BBS: eliminate too narrow area to avoid generating bridge on top layer when wall loop is 1
                //Polygons polys = offset(bridges[i].expolygon, bridge_margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS);
                Polygons polys = offset2({ bridges[i].expolygon }, -scale_(nozzle_diameter * 0.1), bridge_margin, EXTERNAL_SURFACES_OFFSET_PARAMETERS);
                if (idx_island == -1) {
				    BOOST_LOG_TRIVIAL(trace) << "Bridge did not fall into the source region!";
                } else {
                    // Found an island, to which this bridge region belongs. Trim it,
                    polys = intersection(polys, fill_boundaries_ex[idx_island]);
                }
                bridge_bboxes.push_back(get_extents(polys));
                bridges_grown.push_back(std::move(polys));
            }
        }

        // 2) Group the bridge surfaces by overlaps.
        std::vector<size_t> bridge_group(bridges.size(), (size_t)-1);
        size_t n_groups = 0; 
        for (size_t i = 0; i < bridges.size(); ++ i) {
            // A grup id for this bridge.
            size_t group_id = (bridge_group[i] == size_t(-1)) ? (n_groups ++) : bridge_group[i];
            bridge_group[i] = group_id;
            // For all possibly overlaping bridges:
            for (size_t j = i + 1; j < bridges.size(); ++ j) {
                if (! bridge_bboxes[i].overlap(bridge_bboxes[j]))
                    continue;
                if (intersection(bridges_grown[i], bridges_grown[j]).empty())
                    continue;
                // The two bridge regions intersect. Give them the same group id.
                if (bridge_group[j] != size_t(-1)) {
                    // The j'th bridge has been merged with some other bridge before.
                    size_t group_id_new = bridge_group[j];
                    for (size_t k = 0; k < j; ++ k)
                        if (bridge_group[k] == group_id)
                            bridge_group[k] = group_id_new;
                    group_id = group_id_new;
                }
                bridge_group[j] = group_id;
            }
        }

        // 3) Merge the groups with the same group id, detect bridges.
        {
			BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges. layer" << this->layer()->print_z << ", bridge groups: " << n_groups;
            for (size_t group_id = 0; group_id < n_groups; ++ group_id) {
                size_t n_bridges_merged = 0;
                size_t idx_last = (size_t)-1;
                for (size_t i = 0; i < bridges.size(); ++ i) {
                    if (bridge_group[i] == group_id) {
                        ++ n_bridges_merged;
                        idx_last = i;
                    }
                }
                if (n_bridges_merged == 0)
                    // This group has no regions assigned as these were moved into another group.
                    continue;
                // Collect the initial ungrown regions and the grown polygons.
                ExPolygons  initial;
                Polygons    grown;
                for (size_t i = 0; i < bridges.size(); ++ i) {
                    if (bridge_group[i] != group_id)
                        continue;
                    initial.push_back(std::move(bridges[i].expolygon));
                    polygons_append(grown, bridges_grown[i]);
                }
                // detect bridge direction before merging grown surfaces otherwise adjacent bridges
                // would get merged into a single one while they need different directions
                // also, supply the original expolygon instead of the grown one, because in case
                // of very thin (but still working) anchors, the grown expolygon would go beyond them
                // ORCA: Relative/Align Bridge Angle
                const auto &region_config   = this->region().config();
                const double custom_angle_deg = region_config.bridge_angle.value;
                const bool   relative_angle   = region_config.relative_bridge_angle.value;
                const double custom_angle_rad = Geometry::deg2rad(custom_angle_deg);

                double align_offset_rad = 0.0;
                if (region_config.align_infill_direction_to_model) {
                    auto m = this->layer()->object()->trafo().matrix();
                    align_offset_rad = std::atan2((double)m(1, 0), (double)m(0, 0));
                }

                if (custom_angle_deg > 0.0 && !relative_angle) {
                    bridges[idx_last].bridge_angle = custom_angle_rad + align_offset_rad;
                } else {
                    auto [bridging_dir, unsupported_dist] = detect_bridging_direction(to_polygons(initial), to_polygons(lower_layer->lslices));
                    bridges[idx_last].bridge_angle = PI + std::atan2(bridging_dir.y(), bridging_dir.x());
                    if (custom_angle_deg > 0.0 && relative_angle)
                        bridges[idx_last].bridge_angle += custom_angle_rad;
                }

                /*
                BridgeDetector bd(initial, lower_layer->lslices, this->bridging_flow(frInfill, object_config.thick_bridges).scaled_width());
                #ifdef SLIC3R_DEBUG
                printf("Processing bridge at layer %zu:\n", this->layer()->id());
                #endif
                //BBS: use 0 as custom angle to enable auto detection all the time
                double custom_angle = Geometry::deg2rad(this->region().config().bridge_angle.value);
                if(custom_angle > 0)
                        bridges[idx_last].bridge_angle = custom_angle;
				else if (bd.detect_angle(custom_angle)) {
                    bridges[idx_last].bridge_angle = bd.angle;
                    if (this->layer()->object()->has_support()) {
//                        polygons_append(this->bridged, bd.coverage());
                        append(this->unsupported_bridge_edges, bd.unsupported_edges());
                    }
				} else if (custom_angle > 0) {
					// Bridge was not detected (likely it is only supported at one side). Still it is a surface filled in
					// using a bridging flow, therefore it makes sense to respect the custom bridging direction.
					bridges[idx_last].bridge_angle = custom_angle;
				}
                */
                // without safety offset, artifacts are generated (GH #2494)
                surfaces_append(bottom, union_safety_offset_ex(grown), bridges[idx_last]);
            }

            fill_boundaries = to_polygons(fill_boundaries_ex);
			BOOST_LOG_TRIVIAL(trace) << "Processing external surface, detecting bridges - done";
		}

    #if 0
        {
            static int iRun = 0;
            bridges.export_to_svg(debug_out_path("bridges-after-grouping-%d.svg", iRun ++), true);
        }
    #endif
    }

    Surfaces new_surfaces;
    {
        // Merge top and bottom in a single collection.
        surfaces_append(top, std::move(bottom));
        // Intersect the grown surfaces with the actual fill boundaries.
        Polygons bottom_polygons = to_polygons(bottom);
        for (size_t i = 0; i < top.size(); ++ i) {
            Surface &s1 = top[i];
            if (s1.empty())
                continue;
            Polygons polys;
            polygons_append(polys, to_polygons(std::move(s1)));
            for (size_t j = i + 1; j < top.size(); ++ j) {
                Surface &s2 = top[j];
                if (! s2.empty() && surfaces_could_merge(s1, s2)) {
                    polygons_append(polys, to_polygons(std::move(s2)));
                    s2.clear();
                }
            }
            if (s1.is_top())
                // Trim the top surfaces by the bottom surfaces. This gives the priority to the bottom surfaces.
                polys = diff(polys, bottom_polygons);
            surfaces_append(
                new_surfaces,
                // Don't use a safety offset as fill_boundaries were already united using the safety offset.
                intersection_ex(polys, fill_boundaries),
                s1);
        }
    }
    
    // Subtract the new top surfaces from the other non-top surfaces and re-add them.
    Polygons new_polygons = to_polygons(new_surfaces);
    for (size_t i = 0; i < internal.size(); ++ i) {
        Surface &s1 = internal[i];
        if (s1.empty())
            continue;
        Polygons polys;
        polygons_append(polys, to_polygons(std::move(s1)));
        for (size_t j = i + 1; j < internal.size(); ++ j) {
            Surface &s2 = internal[j];
            if (! s2.empty() && surfaces_could_merge(s1, s2)) {
                polygons_append(polys, to_polygons(std::move(s2)));
                s2.clear();
            }
        }
        ExPolygons new_expolys = diff_ex(polys, new_polygons);
        polygons_append(new_polygons, to_polygons(new_expolys));
        surfaces_append(new_surfaces, std::move(new_expolys), s1);
    }
    
    this->fill_surfaces.surfaces = std::move(new_surfaces);

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_fill_surfaces_to_svg_debug("3_process_external_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}
#endif

void LayerRegion::prepare_fill_surfaces()
{
#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_slices_to_svg_debug("2_prepare_fill_surfaces-initial");
    export_region_fill_surfaces_to_svg_debug("2_prepare_fill_surfaces-initial");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */ 

    /*  Note: in order to make the psPrepareInfill step idempotent, we should never
        alter fill_surfaces boundaries on which our idempotency relies since that's
        the only meaningful information returned by psPerimeters. */
    
    // Global spiral vase mode applies to every layer here, including the bottom layers.
    const bool spiral_mode = this->layer()->object()->print()->config().spiral_mode || this->is_spiral_vase_active();

    // if no solid layers are requested, turn top/bottom surfaces to internal
    if (!spiral_mode && this->region().config().top_shell_layers == 0) {
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.is_top())
                //BBS
                //surface.surface_type = this->layer()->object()->config().infill_only_where_needed ? stInternalVoid : stInternal;
                surface.surface_type = PrintObject::infill_only_where_needed ? stInternalVoid : stInternal;
    }
    if (this->region().config().bottom_shell_layers == 0) {
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.is_bottom()) // (surface.surface_type == stBottom)
                surface.surface_type = stInternal;
    }

    if (!spiral_mode && sparse_infill_prints_solid(this->region().config())) {
        // Turn all internal sparse infill into solid infill, if sparse_infill_density is 100%
        for (Surface &surface : this->fill_surfaces.surfaces)
            if (surface.surface_type == stInternal)
                surface.surface_type = stInternalSolid;
    }

#ifdef SLIC3R_DEBUG_SLICE_PROCESSING
    export_region_slices_to_svg_debug("2_prepare_fill_surfaces-final");
    export_region_fill_surfaces_to_svg_debug("2_prepare_fill_surfaces-final");
#endif /* SLIC3R_DEBUG_SLICE_PROCESSING */
}

double LayerRegion::infill_area_threshold() const
{
    double ss = this->flow(frSolidInfill).scaled_spacing();
    return ss*ss;
}

void LayerRegion::trim_surfaces(const Polygons &trimming_polygons)
{
#ifndef NDEBUG
    for (const Surface &surface : this->slices.surfaces)
        assert(surface.surface_type == stInternal);
#endif /* NDEBUG */
	this->slices.set(intersection_ex(this->slices.surfaces, trimming_polygons), stInternal);
}

void LayerRegion::elephant_foot_compensation_step(const float elephant_foot_compensation_perimeter_step, const Polygons &trimming_polygons)
{
#ifndef NDEBUG
    for (const Surface &surface : this->slices.surfaces)
        assert(surface.surface_type == stInternal);
#endif /* NDEBUG */
    Polygons tmp = intersection(this->slices.surfaces, trimming_polygons);
    append(tmp, diff(this->slices.surfaces, opening(this->slices.surfaces, elephant_foot_compensation_perimeter_step)));
    this->slices.set(union_ex(tmp), stInternal);
}

void LayerRegion::export_region_slices_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (Surfaces::const_iterator surface = this->slices.surfaces.begin(); surface != this->slices.surfaces.end(); ++surface)
        bbox.merge(get_extents(surface->expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (Surfaces::const_iterator surface = this->slices.surfaces.begin(); surface != this->slices.surfaces.end(); ++surface)
        svg.draw(surface->expolygon, surface_type_to_color_name(surface->surface_type), transparency);
    for (Surfaces::const_iterator surface = this->fill_surfaces.surfaces.begin(); surface != this->fill_surfaces.surfaces.end(); ++surface)
        svg.draw(surface->expolygon.lines(), surface_type_to_color_name(surface->surface_type));
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void LayerRegion::export_region_slices_to_svg_debug(const char *name) const
{
    static std::map<std::string, size_t> idx_map;
    size_t &idx = idx_map[name];
    this->export_region_slices_to_svg(debug_out_path("LayerRegion-slices-%s-%d.svg", name, idx ++).c_str());
}

void LayerRegion::export_region_fill_surfaces_to_svg(const char *path) const
{
    BoundingBox bbox;
    for (Surfaces::const_iterator surface = this->fill_surfaces.surfaces.begin(); surface != this->fill_surfaces.surfaces.end(); ++surface)
        bbox.merge(get_extents(surface->expolygon));
    Point legend_size = export_surface_type_legend_to_svg_box_size();
    Point legend_pos(bbox.min(0), bbox.max(1));
    bbox.merge(Point(std::max(bbox.min(0) + legend_size(0), bbox.max(0)), bbox.max(1) + legend_size(1)));

    SVG svg(path, bbox);
    const float transparency = 0.5f;
    for (const Surface &surface : this->fill_surfaces.surfaces) {
        svg.draw(surface.expolygon, surface_type_to_color_name(surface.surface_type), transparency);
        svg.draw_outline(surface.expolygon, "black", "blue", scale_(0.05)); 
    }
    export_surface_type_legend_to_svg(svg, legend_pos);
    svg.Close();
}

// Export to "out/LayerRegion-name-%d.svg" with an increasing index with every export.
void LayerRegion::export_region_fill_surfaces_to_svg_debug(const char *name) const
{
    static std::map<std::string, size_t> idx_map;
    size_t &idx = idx_map[name];
    this->export_region_fill_surfaces_to_svg(debug_out_path("LayerRegion-fill_surfaces-%s-%d.svg", name, idx ++).c_str());
}

void LayerRegion::simplify_entity_collection(ExtrusionEntityCollection* entity_collection)
{
    std::vector<ExtrusionPath *> paths;
    std::function<void(ExtrusionEntity *)> collect = [&](ExtrusionEntity *entity) {
        if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(entity))
            for (auto *child : collection->entities) collect(child);
        else if (auto *path = dynamic_cast<ExtrusionPath *>(entity))
            paths.push_back(path);
        else if (auto *multipath = dynamic_cast<ExtrusionMultiPath *>(entity))
            for (auto &path : multipath->paths) paths.push_back(&path);
        else if (auto *loop = dynamic_cast<ExtrusionLoop *>(entity))
            for (auto &path : loop->paths) paths.push_back(&path);
        else
            throw Slic3r::InvalidArgument("Invalid extrusion entity supplied to simplify_entity_collection()");
    };
    collect(entity_collection);
    ExPolygons boundary;
    if (const auto cut = nonplanar_top_layer_cut(*layer()); cut && !cut->empty()) {
        float maximum_width = 0.f;
        const auto &config = layer()->object()->print()->config();
        double deviation = config.resolution.value;
        for (const auto *path : paths) {
            maximum_width = std::max(maximum_width, path->width);
            if (!config.spiral_mode && config.enable_arc_fitting.value != ArcFittingMode::Disabled &&
                path->role() == erInternalInfill)
                deviation = std::max(deviation, SPARSE_INFILL_RESOLUTION);
        }
        const double radius = 0.5 * maximum_width + deviation;
        boundary = offset_ex(*cut, float(scale_(radius)));
    }
    for (auto *path : paths) simplify_path(path, boundary);
}

void LayerRegion::simplify_path(ExtrusionPath* path, const ExPolygons &clearance_boundary)
{
    const auto &print_config = this->layer()->object()->print()->config();
    const ArcFittingMode arc_fitting = print_config.enable_arc_fitting.value;
    const bool is_sparse_infill = path->role() == erInternalInfill;
    const auto scaled_resolution = scaled<double>(print_config.resolution.value);

    // Arc-overhang paths have already been clipped against previously emitted
    // paths. Preserve fitting data approved by the generator, but never fit or
    // simplify one here: doing so without the generator's obstacle context may
    // bow a segment outside its validated corridor.
    if (is_arc_fill(path->role())) {
        return;
    }
    // The wall generator preserved these native boundaries for an accepted
    // curved shell. A later chord or fitted arc must not grow material back
    // into its clearance corridor. Compute the buffered mask once per input
    // collection, not once per tiny Arachne path.
    if (!clearance_boundary.empty() &&
        !intersection_pl(Polylines{path->polyline.to_polyline()}, clearance_boundary).empty())
        return;

    if (!print_config.spiral_mode && !this->is_spiral_vase_active() &&
        (arc_fitting == ArcFittingMode::Enabled || (arc_fitting == ArcFittingMode::SparseInfill && is_sparse_infill))) {
        path->simplify_by_fitting_arc(is_sparse_infill ? SCALED_SPARSE_INFILL_RESOLUTION : scaled_resolution);
    } else {
        path->simplify(scaled_resolution);
    }
}

}
 
