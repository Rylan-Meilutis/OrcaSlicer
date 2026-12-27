#include "TreeSupportArcShelf.hpp"

#include <cmath>
#include <cstddef>
#include <algorithm>
#include <limits>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Fill/FillProgress.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "libslic3r/Fill/FillBase.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r/libslic3r.h"

namespace Slic3r {

std::vector<TreeSupportArcShelf> plan_tree_support_arc_shelf_candidates(
    const ExPolygon &landing, const ExPolygons &grounded_support,
    const ExPolygons &model_keepout, double maximum_reach, double line_width)
{
    if (landing.empty() || !landing.holes.empty() || grounded_support.empty() ||
        !std::isfinite(maximum_reach) || !std::isfinite(line_width) ||
        maximum_reach <= 0. || line_width <= 0.)
        return {};

    // Reject an obstructed target rather than clipping it and silently losing
    // the contact it was supposed to carry.
    if (!intersection_ex(ExPolygons{landing}, model_keepout).empty())
        return {};
    // No lateral shelf is needed if the landing is already supported.
    if (diff_ex(ExPolygons{landing}, grounded_support).empty())
        return {};

    const double reach = scale_(maximum_reach);
    const double minimum_anchor_width = scale_(0.5 * line_width);
    const ExPolygons anchor_region = offset_ex(landing, reach);
    const ExPolygons landing_margin = offset_ex(landing, scale_(line_width));
    std::vector<TreeSupportArcShelf> candidates;
    constexpr size_t maximum_candidates = 32;
    // Separate islands cannot jointly certify an anchor: choose one grounded
    // component with a real printable runway, not point/tangent contact.
    for (const ExPolygon &ground : union_ex(grounded_support)) {
        const ExPolygons reachable = offset_ex(ground, reach);
        if (!diff_ex(ExPolygons{landing}, reachable).empty())
            continue;
        ExPolygons anchors = intersection_ex(ExPolygons{ground}, anchor_region);
        // A hollow tree wall is a legitimate one-bead anchor. Do not require
        // a filled disk; the arc generator separately validates the supported
        // longitudinal lead-in before accepting any path.
        anchors = opening_ex(anchors, 0.5 * minimum_anchor_width);
        for (const ExPolygon &anchor : anchors) {
            // Rounded courses need a bead of margin beyond the branch landing.
            ExPolygons platform = landing_margin;
            platform.push_back(anchor);
            ExPolygon footprint(Geometry::convex_hull(platform));
            // A hull may span a model obstacle or overshoot a concave anchor's
            // reach envelope. Never repair it by erasing load-bearing regions.
            if (!intersection_ex(ExPolygons{footprint}, model_keepout).empty() ||
                !diff_ex(ExPolygons{footprint}, reachable).empty())
                continue;
            const double area = footprint.area();
            const auto position = std::upper_bound(candidates.begin(), candidates.end(), area,
                [](double value, const TreeSupportArcShelf &candidate) { return value < candidate.footprint.area(); });
            if (position != candidates.end() || candidates.size() < maximum_candidates) {
                ExPolygons foundations = intersection_ex(grounded_support, ExPolygons{footprint});
                candidates.insert(position, TreeSupportArcShelf{std::move(footprint), std::move(foundations)});
                if (candidates.size() > maximum_candidates)
                    candidates.pop_back();
            }
        }
    }
    return candidates;
}

std::optional<TreeSupportArcShelf> plan_tree_support_arc_shelf(
    const ExPolygon &landing, const ExPolygons &grounded_support,
    const ExPolygons &model_keepout, double maximum_reach, double line_width)
{
    auto candidates = plan_tree_support_arc_shelf_candidates(
        landing, grounded_support, model_keepout, maximum_reach, line_width);
    if (candidates.empty()) return std::nullopt;
    return std::move(candidates.front());
}

Polylines generate_tree_support_arc_shelf_paths(const TreeSupportArcShelf &shelf,
    const ExPolygon &landing, const Flow &flow, double resolution,
    const FillProgressCallback *progress, const Polylines &deposited_support_paths)
{
    if (shelf.footprint.empty() || landing.empty() || shelf.anchors.empty() ||
        !std::isfinite(flow.width()) || !std::isfinite(flow.height()) ||
        flow.width() <= 0. || flow.height() <= 0. ||
        !std::isfinite(resolution) || resolution <= 0.)
        return {};
    const double width = scale_(flow.width());
    const double tolerance = scale_(std::min(resolution, 0.005));
    const auto bead_coverage = [tolerance](const Polylines &paths, double radius) {
        return union_ex(offset(paths, float(radius), jtRound, tolerance, etOpenRound));
    };
    // Grow from actual current-layer support beads that overlap the grounded
    // layer below. Each course stays within 0.65 bead widths of an earlier
    // course along its entire length, not just at its tied endpoints.
    Polylines foundation = intersection_pl(deposited_support_paths,
        offset_ex(shelf.anchors, -0.2 * width));
    if (!foundation.empty()) {
        Polylines earlier = foundation;
        Polylines ordered;
        ExPolygons covered = bead_coverage(earlier, 0.5 * width);
        const ExPolygons centres = offset_ex(shelf.footprint, -0.51 * width);
        const ExPolygons occupied = bead_coverage(deposited_support_paths, 0.55 * width);
        const size_t limit = std::min<size_t>(512,
            size_t(std::ceil(get_extents(shelf.footprint).size().cast<double>().norm() / (0.6 * width))) + 2);
        const auto nearest = [](const Point &point, const Polylines &paths) {
            Point best = point;
            double distance = std::numeric_limits<double>::max();
            for (const Polyline &path : paths)
                for (const Line &line : path.lines()) {
                    Point candidate;
                    const double d = line.distance_to_squared(point, &candidate);
                    if (d < distance) { distance = d; best = candidate; }
                }
            return best;
        };
        for (size_t step = 0; step < limit; ++step) {
            if (progress != nullptr) (*progress)(FillProgressStage::GenerateArcs, step, limit);
            Polylines courses = intersection_pl(to_polylines(offset_ex(covered, 0.1 * width, jtRound, tolerance)), centres);
            courses = diff_pl(courses, occupied);
            const ExPolygons lateral_support = bead_coverage(earlier, 0.65 * width);
            courses = intersection_pl(courses, lateral_support);
            const Polylines tie_paths = intersection_pl(earlier, centres);
            if (tie_paths.empty()) break;
            Polylines accepted;
            for (Polyline &course : courses) {
                if (course.length() < width || !diff_pl(Polylines{course}, lateral_support).empty()) continue;
                const bool closed = course.first_point() == course.last_point();
                const Point start = nearest(course.first_point(), tie_paths);
                const Point finish = nearest(course.last_point(), tie_paths);
                if ((start-course.first_point()).cast<double>().norm() > 0.65 * width ||
                    (!closed && (finish-course.last_point()).cast<double>().norm() > 0.65 * width)) continue;
                course.points.insert(course.points.begin(), start);
                if (!closed) course.points.push_back(finish);
                if (!diff_ex(bead_coverage(Polylines{course}, 0.5 * width),
                             ExPolygons{shelf.footprint}).empty()) continue;
                accepted.push_back(std::move(course));
            }
            if (accepted.empty()) break;
            append(ordered, accepted);
            append(earlier, accepted);
            covered = bead_coverage(earlier, 0.5 * width);
            if (opening_ex(diff_ex(ExPolygons{landing}, covered), float(0.25 * width)).empty())
                return ordered;
        }
    }
    std::unique_ptr<Fill> filler(Fill::new_from_type(ipArcOverhang));
    filler->spacing = flow.spacing();
    // Fill insets by half the pitch. Compensate for bead width versus pitch so
    // the deposited bead, not merely its centreline, stays inside the proposal.
    filler->overlap = 0.5 * (flow.spacing() - flow.width());
    filler->set_bounding_box(get_extents(shelf.footprint));
    const Vec2d direction = (landing.contour.centroid() - shelf.anchors.front().contour.centroid()).cast<double>();
    filler->angle = std::atan2(direction.y(), direction.x()) - 0.5 * PI;
    FillParams params;
    params.density = 1.;
    params.resolution = resolution;
    params.flow = flow;
    params.progress = progress;
    params.arc_anchor_regions = &shelf.anchors;
    params.arc_root_anchor_regions = &shelf.anchors;
    params.arc_support_paths = &deposited_support_paths;
    params.arc_obstacle_paths = &deposited_support_paths;
    Polylines prior;
    params.arc_prior_paths = &prior;
    Surface surface(stBottomBridge, shelf.footprint);
    Polylines paths = filler->fill_surface(&surface, params);
    if (paths.empty())
        return {};
    // Require the upper branch landing to have a complete printable interior.
    // Tiny clipping/tessellation seams are not structural voids, but a missing
    // region wider than half a bead must reject the shelf rather than permit a
    // branch to start on an unsupported endpoint.
    Polylines deposited = deposited_support_paths;
    append(deposited, paths);
    const ExPolygons covered = union_ex(offset(deposited, float(scale_(0.5 * flow.width()))));
    const ExPolygons missing = diff_ex(ExPolygons{landing}, covered);
    if (!opening_ex(missing, float(scale_(0.25 * flow.width()))).empty())
        return {};
    return paths;
}

} // namespace Slic3r
