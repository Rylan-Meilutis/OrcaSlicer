#include "NonplanarPathScheduling.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numeric>
#include <optional>
#include <utility>
#include <vector>

#include "BoundingBox.hpp"
#include "ExtrusionEntity.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "SequentialGantryGeometry.hpp"
#include "libslic3r.h"

namespace Slic3r {

std::optional<bool> nonplanar_course_has_interpath_collision(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, size_t max_segments, size_t max_pairs,
    const std::function<void()> &throw_if_canceled)
{
    if (!std::isfinite(owner_z) || gantry.empty() || !gantry.validation_error().empty()) return std::nullopt;
    const double coordinate_limit = double(std::numeric_limits<coord_t>::max() / 16);
    for (const auto &slice : gantry.slices)
        for (const Polygon &polygon : slice.polygons)
            for (const Point &point : polygon.points)
                if (point.cast<double>().cwiseAbs().maxCoeff() >= coordinate_limit) return std::nullopt;
    size_t segments = 0;
    for (const ExtrusionPath *path : paths) {
        if (throw_if_canceled) throw_if_canceled();
        if (!path || path->polyline.points.size() < 2 || !std::isfinite(path->width) || path->width <= 0.f ||
            0.5 * path->width >= unscale_(coordinate_limit) ||
            !std::isfinite(path->height) || path->height <= 0.f ||
            path->polyline.points.size() - 1 > max_segments - segments) return std::nullopt;
        segments += path->polyline.points.size() - 1;
        for (const Point3 &point : path->polyline.points)
            if (point.cast<double>().cwiseAbs().maxCoeff() >= coordinate_limit ||
                !std::isfinite(owner_z + unscale<double>(point.z()))) return std::nullopt;
    }
    // Like PancakeSlicer's CurvedTopsOrder (88767c052368de3bffbffc8251623f2ae6862aa7),
    // consider access between paths, but use our unchanged exact bead predicates.
    std::vector<PrintedToolpathObstacle> prefix;
    prefix.reserve(segments);
    ToolheadObstacleBroadphase broadphase(gantry);
    std::vector<const PrintedToolpathObstacle *> candidates;
    std::vector<size_t> indices;
    for (const ExtrusionPath *path : paths) {
        std::vector<Vec3d> points;
        points.reserve(path->polyline.points.size());
        for (const Point3 &point : path->polyline.points)
            points.emplace_back(unscale<double>(point.x()), unscale<double>(point.y()),
                                owner_z + unscale<double>(point.z()));
        for (size_t i = 1; i < points.size(); ++i) {
            if (throw_if_canceled) throw_if_canceled();
            // Charge even rejected broadphase pairs, bounding both the scan
            // and exact queries. Budget exhaustion never certifies safety.
            if (prefix.size() > max_pairs) return std::nullopt;
            max_pairs -= prefix.size();
            broadphase.select(points[i - 1], points[i], prefix, candidates, indices);
            if (check_nonplanar_deposition_clearance(points[i - 1], points[i], gantry, candidates, path->height))
                return true;
        }
        for (size_t i = 1; i < points.size(); ++i) {
            if (throw_if_canceled) throw_if_canceled();
            prefix.push_back(make_printed_toolpath_obstacle({points[i - 1], points[i]}, path->width));
        }
    }
    return false;
}

static std::optional<NonplanarBandSchedule> schedule_whole_paths(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, size_t max_segments,
    const std::function<void()> &throw_if_canceled)
{
    if (paths.size() < 2) return std::nullopt;
    // Charge the worst-case self-prefix scans before any exact tests. The
    // interpath checker charges its own scans from the same remaining budget.
    size_t remaining_pairs = 262144;
    struct Order { size_t source; coord_t low, high; };
    std::vector<Order> order;
    order.reserve(paths.size());
    for (size_t i = 0; i < paths.size(); ++i) {
        if (throw_if_canceled) throw_if_canceled();
        const auto &points = paths[i]->polyline.points;
        const size_t segments = points.size() - 1;
        if (segments > remaining_pairs / segments) return std::nullopt;
        remaining_pairs -= segments * segments;
        coord_t low = points.front().z(), high = low;
        for (const Point3 &point : points) {
            low = std::min(low, point.z());
            high = std::max(high, point.z());
        }
        order.push_back({i, low, high});
    }
    std::stable_sort(order.begin(), order.end(), [](const Order &a, const Order &b) {
        return a.low != b.low ? a.low < b.low : a.high < b.high;
    });
    bool changed = false;
    std::vector<const ExtrusionPath *> ordered;
    ordered.reserve(paths.size());
    for (size_t i = 0; i < order.size(); ++i) {
        changed |= order[i].source != i;
        ordered.push_back(paths[order[i].source]);
    }
    if (!changed) return std::nullopt;
    const auto collision = nonplanar_course_has_interpath_collision(
        ordered, owner_z, gantry, max_segments, remaining_pairs, throw_if_canceled);
    if (!collision || *collision) return std::nullopt;
    for (const ExtrusionPath *path : ordered) {
        if (throw_if_canceled) throw_if_canceled();
        std::vector<Vec3d> points;
        points.reserve(path->polyline.points.size());
        for (const Point3 &point : path->polyline.points)
            points.emplace_back(unscale<double>(point.x()), unscale<double>(point.y()),
                                owner_z + unscale<double>(point.z()));
        if (check_toolpath_self_clearance(points, path->width, gantry, path->height, nullptr, throw_if_canceled))
            return std::nullopt;
    }
    NonplanarBandSchedule result;
    result.paths.reserve(order.size());
    for (const Order &entry : order) {
        if (throw_if_canceled) throw_if_canceled();
        result.paths.push_back({*paths[entry.source], entry.source});
    }
    return result;
}

// A height band can intersect each loop at both ends of a long swept
// surface. Visiting the fragments in source order then traverses the
// whole span for every loop. Chain nearby starts without reversing beads,
// changing role or band order, or moving the course's entry and exit.
// This is only a candidate order: the caller checks all new connections.
static void shorten_band_travel(std::vector<NonplanarScheduledPath> &paths, const std::vector<int64_t> &bands,
                                const std::function<void()> &throw_if_canceled)
{
    const auto distance2 = [&](size_t a, size_t b) {
        const Point3 &end = paths[a].path.polyline.points.back(), &start = paths[b].path.polyline.points.front();
        return (start.head<2>().cast<double>() - end.head<2>().cast<double>()).squaredNorm();
    };
    // Use a sliding lookahead so the start of the next window cannot
    // force an extra crossing in the middle of a nearly level band.
    constexpr size_t lookahead = 128;
    std::vector<size_t> order;
    std::vector<NonplanarScheduledPath> moved;
    for (size_t first = 1; first + 1 < paths.size();) {
        if (throw_if_canceled) throw_if_canceled();
        size_t last = first + 1;
        while (last + 1 < paths.size() && bands[last] == bands[first] &&
               paths[last].path.role() == paths[first].path.role())
            ++last;
        const size_t n = last - first;
        if (n > 1) {
            order.resize(n);
            std::iota(order.begin(), order.end(), first);
            size_t prev = first - 1;
            double original = 0., candidate = 0.;
            for (size_t i = 0; i < n; ++i) {
                if (throw_if_canceled && i % lookahead == 0) throw_if_canceled();
                size_t best = i;
                double nearest = distance2(prev, order[i]);
                for (size_t j = i + 1; j < std::min(n, i + lookahead); ++j) {
                    const double d = distance2(prev, order[j]);
                    if (d < nearest) { best = j; nearest = d; }
                }
                std::rotate(order.begin() + i, order.begin() + best, order.begin() + best + 1);
                prev = order[i];
                candidate += std::sqrt(nearest);
                original += std::sqrt(distance2(first + i - 1, first + i));
            }
            candidate += std::sqrt(distance2(prev, last));
            original += std::sqrt(distance2(last - 1, last));
            if (candidate + SCALED_EPSILON < original) {
                moved.clear();
                moved.reserve(n);
                for (size_t index : order) moved.push_back(std::move(paths[index]));
                std::move(moved.begin(), moved.end(), paths.begin() + first);
            }
        }
        first = last;
    }
}

// A long crest can have two distant ends in every band. Only let one
// fragment pass another if their deposited beads and the full toolhead
// reach over this course are disjoint. No local dependency is inverted.
static void chain_distant_bands(std::vector<NonplanarScheduledPath> &paths,
                               const SequentialGantryGeometry &gantry, double quantum,
                               const std::function<void()> &cancel)
{
    if (paths.size() < 4) return;
    coord_t low = paths.front().path.polyline.points.front().z(), high = low;
    std::vector<BoundingBoxf> boxes(paths.size());
    for (size_t i = 0; i < paths.size(); ++i) {
        for (const Point3 &p : paths[i].path.polyline.points) {
            low = std::min(low, p.z());
            high = std::max(high, p.z());
            boxes[i].merge(Vec2d(unscale<double>(p.x()), unscale<double>(p.y())));
        }
    }
    const double reach = gantry.maximum_xy_reach(unscale<double>(high) - unscale<double>(low) + 2. * quantum + EPSILON);
    for (size_t i = 0; i < paths.size(); ++i)
        boxes[i].offset(.5 * (reach + paths[i].path.width) + 2. * quantum + EPSILON);
    const auto gap = [&](size_t a, size_t b) {
        const auto &p = paths[a].path.polyline.points.back(), &q = paths[b].path.polyline.points.front();
        return unscale_((p.cast<double>() - q.cast<double>()).norm());
    };
    size_t budget = 4000000;
    std::vector<size_t> order(paths.size());
    std::iota(order.begin(), order.end(), 0);
    constexpr size_t lookahead = 1024;
    std::vector<std::pair<double, size_t>> options;
    options.reserve(lookahead);
    double original = 0., candidate = 0.;
    for (size_t i = 1; i < paths.size(); ++i) {
        if (cancel) cancel();
        const size_t prev = order[i - 1];
        original += gap(i - 1, i);
        size_t best = i;
        double shortest = gap(prev, order[i]);
        if (budget && shortest > paths[prev].path.width) {
            // Repeatedly checking every progressively closer end can spend
            // the budget before reaching even the middle of a long crest.
            // Try nearest first. On exhaustion keep the validated prefix,
            // append the remaining order unchanged and compare total travel.
            options.clear();
            for (size_t j = i + 1; j < std::min(paths.size() - 1, i + lookahead); ++j) {
                const double length = gap(prev, order[j]);
                if (length < shortest) options.emplace_back(length, j);
            }
            std::sort(options.begin(), options.end());
            for (const auto &[length, j] : options) {
                size_t k = j;
                while (k > i && budget) {
                    --budget;
                    if (boxes[order[k - 1]].overlap(boxes[order[j]])) break;
                    --k;
                }
                if (k == i) { best = j; shortest = length; break; }
                if (!budget) break;
            }
        }
        std::rotate(order.begin() + i, order.begin() + best, order.begin() + best + 1);
        candidate += shortest;
    }
    if (candidate + EPSILON >= original) return;
    std::vector<NonplanarScheduledPath> moved;
    moved.reserve(paths.size());
    for (const size_t i : order) moved.push_back(std::move(paths[i]));
    paths.swap(moved);
}

static std::optional<NonplanarBandSchedule> split_course(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, double z_quantum, size_t max_fragments, bool foundation,
    const std::function<void()> &throw_if_canceled)
{
    if (paths.empty() || paths.size() > max_fragments || !std::isfinite(owner_z) ||
        !std::isfinite(z_quantum) || z_quantum < 4. * SCALING_FACTOR ||
        !gantry.validation_error().empty()) return std::nullopt;
    // Bound floating interpolation error below one integer grid unit without
    // imposing a printer-specific size limit. Reserve eight mantissa bits for
    // the arithmetic used to find and interpolate a crossing.
    const double coordinate_limit = std::ldexp(1., std::numeric_limits<double>::digits - 8);
    if (std::abs(scale_(owner_z)) >= coordinate_limit) return std::nullopt;
    double minimum_height = std::numeric_limits<double>::max();
    size_t split_count = 0;
    for (const ExtrusionPath *path : paths) {
        if (throw_if_canceled) throw_if_canceled();
        if (path == nullptr || !path->nonplanar_shell || !path->z_contoured || path->role() == erIroning ||
            path->is_force_no_extrusion() || path->polyline.points.size() < 2 ||
            !std::isfinite(path->height) || path->height <= 0.f ||
            !std::isfinite(path->width) || path->width <= 0.f ||
            !std::isfinite(path->mm3_per_mm) || path->mm3_per_mm <= 0. ||
            (!path->np_flow.empty() && path->np_flow.size() + 1 != path->polyline.points.size()))
            return std::nullopt;
        const size_t segment_count = path->polyline.points.size() - 1;
        if (segment_count > max_fragments - split_count) return std::nullopt;
        split_count += segment_count;
        if (std::any_of(path->np_flow.begin(), path->np_flow.end(), [](float flow) {
                return !std::isfinite(flow) || flow <= 0.f;
            })) return std::nullopt;
        for (const Point3 &point : path->polyline.points)
            if (point.cast<double>().cwiseAbs().maxCoeff() >= coordinate_limit) return std::nullopt;
        minimum_height = std::min(minimum_height, double(path->height));
    }
    // For a foundation split z_quantum is a half-layer, aligned with the bed.
    // Subdivide for metering without turning each sample into a retraction.
    const int samples = foundation ? 8 : 1;
    double band_height = z_quantum / samples;
    if (!foundation) {
        // Prefer an exactly checked ordering of intact paths to adding many
        // retractions at band boundaries. This is only a same-course candidate:
        // serialized coordinates, previous courses and travels are still checked
        // by the caller. Failure or budget exhaustion retains the band fallback.
        if (auto ordered = schedule_whole_paths(paths, owner_z, gantry, max_fragments, throw_if_canceled))
            return ordered;
        double threshold = std::numeric_limits<double>::max();
        for (const auto &slice : gantry.slices) {
            const double epsilon = slice.height <= EPSILON ? std::max(1e-4, std::min(0.04, minimum_height)) : 1e-4;
            threshold = std::min(threshold, slice.height + epsilon);
        }
        // Two writer quanta cover a fractional global Z offset and endpoint
        // rounding. Integer interpolation has its own independent safety margin.
        const double margin = 2. * z_quantum + 8. * SCALING_FACTOR;
        double steps = std::floor((threshold - margin) / z_quantum);
        if (!std::isfinite(steps) || steps < 1.) return std::nullopt;
        if (steps * z_quantum + margin >= threshold) --steps;
        if (steps < 1.) return std::nullopt;
        band_height = steps * z_quantum;
        if (!(band_height + margin < threshold)) return std::nullopt;
    }

    struct Piece {
        Point3 first, last;
        int64_t band;
        size_t source;
        float flow;
    };
    std::vector<Piece> pieces;
    std::vector<ExtrusionPath> metadata;
    metadata.reserve(paths.size());
    for (const ExtrusionPath *path : paths) {
        metadata.emplace_back(Polyline3{}, *path);
        metadata.back().np_flow.clear();
    }
    for (size_t source = 0; source < paths.size(); ++source) {
        const ExtrusionPath &path = *paths[source];
        for (size_t segment = 1; segment < path.polyline.points.size(); ++segment) {
            if (throw_if_canceled) throw_if_canceled();
            const Point3 &first = path.polyline.points[segment - 1], &last = path.polyline.points[segment];
            if (first == last) continue;
            const Vec3d a = first.cast<double>(), delta = last.cast<double>() - a;
            const double original_length = delta.head<2>().norm();
            if (original_length <= 0.) return std::nullopt;
            const double z0 = owner_z + unscale_(a.z()), z1 = owner_z + unscale_(a.z() + delta.z());
            const double low = std::min(z0, z1), high = std::max(z0, z1);
            const double first_band = std::floor(low / band_height), last_band = std::floor(high / band_height);
            if (!std::isfinite(first_band) || !std::isfinite(last_band) ||
                std::abs(first_band) >= double(std::numeric_limits<int64_t>::max() / 4) ||
                std::abs(last_band) >= double(std::numeric_limits<int64_t>::max() / 4) ||
                last_band - first_band > double(max_fragments - split_count)) return std::nullopt;
            std::vector<double> parameters{0., 1.};
            for (int64_t band = int64_t(first_band) + 1; band <= int64_t(last_band); ++band) {
                if (throw_if_canceled) throw_if_canceled();
                const double plane = double(band) * band_height;
                if (plane > low && plane < high) parameters.push_back((plane - z0) / (z1 - z0));
            }
            std::sort(parameters.begin(), parameters.end());
            if (parameters.size() - 2 > max_fragments - split_count) return std::nullopt;
            split_count += parameters.size() - 2;
            const auto interpolate = [&](double t) {
                if (t == 0.) return first;
                if (t == 1.) return last;
                const Vec3d point = a + t * delta;
                return Point3(coord_t(std::llround(point.x())), coord_t(std::llround(point.y())), coord_t(std::llround(point.z())));
            };
            const size_t begin = pieces.size();
            double rounded_length = 0.;
            for (size_t i = 1; i < parameters.size(); ++i) {
                const Point3 start = interpolate(parameters[i - 1]), finish = interpolate(parameters[i]);
                if (start == finish) continue;
                const double length = (finish.head<2>().cast<double>() - start.head<2>().cast<double>()).norm();
                if (length <= 0.) return std::nullopt;
                const double midpoint_z = z0 + (z1 - z0) * (0.5 * (parameters[i - 1] + parameters[i]));
                // Exact horizontal native layers can land one floating-point
                // ulp below their boundary. Stay below half an integer Z unit.
                const double roundoff = foundation ? .25 * SCALING_FACTOR : 0.;
                const int64_t band = int64_t(std::floor((midpoint_z + roundoff) / band_height));
                const double bottom = double(band) * band_height;
                const double start_z = owner_z + unscale<double>(start.z());
                const double finish_z = owner_z + unscale<double>(finish.z());
                if (std::min(start_z, finish_z) < bottom - 2. * SCALING_FACTOR ||
                    std::max(start_z, finish_z) > bottom + band_height + 2. * SCALING_FACTOR) return std::nullopt;
                pieces.push_back({start, finish, band / samples, source, 1.f});
                rounded_length += length;
            }
            if (rounded_length <= 0.) return std::nullopt;
            // Shell volume is metered by XY length. A shared correction for
            // this source segment conserves its volume after integer rounding;
            // it does not redistribute flow between unrelated source segments.
            const double source_flow = path.np_flow.empty() ? 1. : path.np_flow[segment - 1];
            const double length_correction = original_length / rounded_length;
            // This is a numerical correction, not a new flow setting. Near-
            // grid zigzags can require a meaningful bead-width change despite
            // conserving total volume; leave such courses untouched instead.
            if (std::abs(length_correction - 1.) > 1e-4) return std::nullopt;
            const float flow = float(source_flow * length_correction);
            if (!std::isfinite(flow) || flow <= 0.f) return std::nullopt;
            for (size_t i = begin; i < pieces.size(); ++i) pieces[i].flow = flow;
        }
    }
    std::stable_sort(pieces.begin(), pieces.end(), [](const Piece &a, const Piece &b) { return a.band < b.band; });
    NonplanarBandSchedule result;
    result.band_height = band_height * samples;
    std::vector<int64_t> bands;
    int64_t previous_band = 0;
    for (const Piece &piece : pieces) {
        if (throw_if_canceled) throw_if_canceled();
        if (!result.paths.empty() && previous_band == piece.band && result.paths.back().source_index == piece.source &&
            result.paths.back().path.polyline.points.back() == piece.first) {
            result.paths.back().path.polyline.points.push_back(piece.last);
            result.paths.back().path.np_flow.push_back(piece.flow);
        } else {
            if (result.paths.size() >= max_fragments) return std::nullopt;
            ExtrusionPath path = metadata[piece.source];
            path.polyline = Polyline3(Points3{piece.first, piece.last});
            path.np_flow = {piece.flow};
            result.paths.push_back({std::move(path), piece.source});
            if (!foundation) bands.push_back(piece.band);
        }
        previous_band = piece.band;
    }
    if (result.paths.empty()) return std::nullopt;
    if (!foundation) {
        shorten_band_travel(result.paths, bands, throw_if_canceled);
        if (bands.back() - bands.front() >= 2)
            chain_distant_bands(result.paths, gantry, z_quantum, throw_if_canceled);
    }
    return result;
}

std::optional<NonplanarBandSchedule> schedule_nonplanar_course_bands(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, double z_quantum, size_t max_fragments,
    const std::function<void()> &throw_if_canceled)
{
    return split_course(paths, owner_z, gantry, z_quantum, max_fragments, false, throw_if_canceled);
}

std::optional<NonplanarBandSchedule> split_nonplanar_foundation_bands(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, double layer_height, size_t max_fragments,
    const std::function<void()> &throw_if_canceled)
{
    return split_course(paths, owner_z, gantry, .5 * layer_height, max_fragments, true, throw_if_canceled);
}

} // namespace Slic3r
