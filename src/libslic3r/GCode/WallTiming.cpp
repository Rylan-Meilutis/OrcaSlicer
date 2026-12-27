#include "WallTiming.hpp"
#include "PlanarSegments.hpp"

#include "../BoundingBox.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Line.hpp"
#include "../Point.hpp"
#include "../Polyline.hpp"
#include "../libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace Slic3r {

namespace {

// A nominal infill bead can go down before a raised native brick, but
// never put that bead in the way of a lowered or independently owned course.
bool native_path(const ExtrusionPath &path, bool wall)
{
    if (path.is_force_no_extrusion() || path.polyline.points.size() < 2 ||
        path.contour_z_generated || path.nonplanar_surface || path.nonplanar_shell ||
        path.nonplanar_schedule_owned || path.nonplanar_replacement_remainder ||
        path.nonplanar_transition || path.nonplanar_feature_transition ||
        path.nonplanar_leveling_transition || path.nonplanar_infill || path.nonplanar_interlocking_wall ||
        path.smooth_outer_wall || !path.np_flow.empty() || dynamic_cast<const ExtrusionPathSloped *>(&path))
        return false;
    if (!path.z_contoured)
        return true;
    return wall && path.role() == erPerimeter && (path.staggered_perimeter || path.staggered_transition) &&
           std::all_of(path.polyline.points.begin(), path.polyline.points.end(), [](const Point3 &p) { return p.z() >= 0; });
}

} // namespace

WallTiming::Entities WallTiming::plan(int layer, const Region &region, const Entities &walls, const Entities &fills,
                                      const Speed &speed, double travel_speed, double max_bridge_speed_ratio,
                                      double minimum_layer_time, const Seated &seated, Thermal thermal, bool emit_arcs)
{
    if (layer != m_layer) {
        m_previous = layer == m_layer + 1 ? std::move(m_current) : decltype(m_current){};
        m_current.clear();
        m_layer = layer;
    }

    // Match by physical location, not island index: indices change as holes
    // open, or as other parts on the plate finish. Sample straight runs too.
    // Only compare contacts made by the same filament. Excess nozzle target
    // times deposited volume per mm is a relative load: common heat capacity
    // and density cancel. No spool-specific transport law is assumed.
    const double excess = thermal.nozzle_temperature - thermal.ambient_temperature;
    const bool track_heat = std::isfinite(excess) && excess > 0. && thermal.nozzle_temperature > 0. &&
                            std::isfinite(thermal.cooling_time) && thermal.cooling_time > 0.;
    struct Hit {
        const Visit *previous;
        double start, end;
        double length = 0., volume = 0., fresh = 0., retained = 0.;
        Linef centerline{};
        double width = 0., nearest = std::numeric_limits<double>::infinity();
        bool overlaps = false;
    };
    std::map<Cell, Hit> hits;
    // Keep at most 65 m of distinct 1 mm wall cells per layer. An incomplete
    // history must not be used to shorten a later revisit estimate.
    constexpr size_t max_cells = 65536;
    size_t samples_left = 1u << 20;
    BoundingBoxf bounds;
    double incoming = minimum_layer_time, elapsed = 0.;
    const auto seconds = [&](const ExtrusionPath &path) {
        const double feed = speed(path);
        if (!std::isfinite(feed) || feed <= 0.)
            return std::numeric_limits<double>::infinity();
        if (!emit_arcs || path.z_contoured || path.polyline.fitting_result.empty())
            return unscale_(path.length()) / feed;
        double length = 0.;
        const bool valid = PlanarSegments::visit_segments(path, true, [&](const Vec2d &a, const Vec2d &b, size_t) {
            if (samples_left == 0)
                return false;
            --samples_left;
            length += (b - a).norm();
            return true;
        });
        return valid ? length / feed : std::numeric_limits<double>::infinity();
    };
    bool valid = true;
    for (const ExtrusionEntity *wall : walls) {
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(wall);
        if (!valid || wall->is_collection() || (loop && loop->print_after_infill)) {
            valid = false;
            break;
        }
        // Seam placement can rotate an entire loop. Bound the incoming wait
        // from the previous loop's start to the end of this loop.
        const double start = m_clock + elapsed;
        double earliest = start;
        double exterior = 0., matched = 0.;
        for_each_extrusion_path(*wall, [&](const ExtrusionPath &path) {
            if (!native_path(path, true) || (path.role() != erPerimeter && path.role() != erExternalPerimeter)) {
                valid = false;
                return;
            }
            elapsed += seconds(path);
        });
        if (!valid)
            break;
        for_each_extrusion_path(*wall, [&](const ExtrusionPath &path) {
            if (!valid || path.role() != erExternalPerimeter)
                return;
            if (!std::isfinite(path.width) || path.width <= 0. ||
                (track_heat && (!std::isfinite(path.mm3_per_mm) || path.mm3_per_mm <= 0.))) {
                valid = false;
                return;
            }
            // A fitted arc may have no intermediate points. Match the
            // emitted sweep, never the empty chord between its endpoints.
            valid = PlanarSegments::visit_segments(path, emit_arcs, [&](const Vec2d &a, const Vec2d &b, size_t) {
                bounds.merge(a);
                bounds.merge(b);
                const double length = (b - a).norm();
                if (length <= 0.)
                    return true;
                exterior += length;
                const double count = std::ceil(length * 2.);
                if (!std::isfinite(count) || count + 1 > samples_left)
                    return false;
                const int steps = int(count);
                samples_left -= steps + 1;
                const double weight = length / (steps + 1);
                for (int j = 0; j <= steps; ++j) {
                    const Vec2d p = a + (b - a) * (double(j) / steps);
                    const int x = int(std::lround(p.x())), y = int(std::lround(p.y()));
                    Cell cell{region, x, y};
                    auto [it, inserted] = hits.try_emplace(cell, Hit{nullptr, start, m_clock + elapsed});
                    Hit &hit = it->second;
                    if (inserted) {
                        if (m_current.size() + hits.size() > max_cells)
                            return false;
                        if (const auto prev = m_previous.find(cell); prev != m_previous.end())
                            hit.previous = &prev->second;
                    }
                    // Same grid cell is only a candidate. Beads on either
                    // side of a gap must not share a clock or residual heat.
                    const double reach = hit.previous ? 0.5 * (hit.previous->width + path.width) : 0.;
                    const bool overlaps = hit.previous && line_alg::distance_to_squared(hit.previous->centerline, p) < reach * reach;
                    if (overlaps) {
                        earliest = std::min(earliest, hit.previous->start);
                        matched += weight;
                    }
                    // Keep one real segment per cell, never a chord joining
                    // separate beads. Carry heat only through this contact.
                    const double offset = (p - Vec2d(x, y)).squaredNorm();
                    if (offset < hit.nearest) {
                        hit.centerline = Linef(a, b);
                        hit.width = path.width;
                        hit.nearest = offset;
                        hit.overlaps = overlaps;
                    }
                    hit.end = m_clock + elapsed;
                    hit.length += weight;
                    hit.volume += weight * path.mm3_per_mm;
                }
                return true;
            });
        });
        // A single coincident corner cannot identify a returning wall.
        if (exterior > 0.)
            incoming = matched >= 0.5 * exterior ? std::max(incoming, m_clock + elapsed - earliest)
                                                  : std::numeric_limits<double>::infinity();
    }

    double remaining = 0., deck_time = 0.;
    std::vector<std::pair<const ExtrusionEntity *, double>> candidates;
    for (const ExtrusionEntity *fill : fills) {
        const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(fill);
        if (!valid || (collection && collection->print_before_walls)) {
            valid = false;
            break;
        }
        bool ordinary = true;
        double duration = 0.;
        for_each_extrusion_path(*fill, [&](const ExtrusionPath &path) {
            if (!native_path(path, false) || (path.role() != erInternalInfill && path.role() != erSolidInfill &&
                                               path.role() != erInternalBridgeInfill && path.role() != erGapFill)) {
                valid = false;
                return;
            }
            const double time = seconds(path);
            const double fast = path.role() == erInternalBridgeInfill ? time / std::max(1., max_bridge_speed_ratio) : time;
            duration += time;
            remaining += fast;
            if (path.role() == erInternalBridgeInfill || path.role() == erSolidInfill)
                deck_time += fast;
            ordinary &= path.role() == erInternalInfill || path.role() == erSolidInfill;
        });
        elapsed += duration;
        if (ordinary && duration > 0.)
            candidates.emplace_back(fill, duration);
    }

    if (!valid || !std::isfinite(elapsed) || !std::isfinite(travel_speed) || travel_speed <= 0.) {
        // Unknown work would make the next interval look artificially short.
        *this = {};
        return {};
    }

    Entities early;
    double shift = 0.;
    if (track_heat) {
        for (auto &[cell, hit] : hits) {
            hit.fresh = excess * hit.volume / hit.length;
            if (!hit.overlaps || hit.previous->load <= 0.)
                continue;
            const double age = std::max(minimum_layer_time, hit.end - hit.previous->start);
            hit.retained = hit.previous->load * std::exp(-age / hit.previous->cooling_time);

            // Rank recent deposits on the filament's configured cooling time
            // scale, not a calibrated decay time. Delaying by s leaves at
            // least as much relative load on entry as on the next visit if
            // R exp(-s/t) >= (F + R) exp(-(remaining - s)/t). Using R before
            // the delay on the right errs toward the original order.
            const double equivalent_wait = hit.retained > 0. ? thermal.cooling_time * std::log1p(hit.fresh / hit.retained)
                                                             : std::numeric_limits<double>::infinity();
            incoming = std::max(incoming, equivalent_wait);
        }
    }
    if (!hits.empty() && deck_time > incoming) {
        // Even if the next layer starts on this wall, all the remaining
        // island fill must happen first. Move at most half the imbalance,
        // reserving two full crossings of the island for extra travel.
        const double travel = 4. * bounds.radius() / travel_speed;
        const double budget = 0.5 * (remaining - incoming) - travel;
        for (const auto &[entity, duration] : candidates)
            if (shift + duration <= budget && (!seated || seated(*entity))) {
                early.push_back(entity);
                shift += duration;
            }
        if (shift <= travel) {
            early.clear();
            shift = 0.;
        }
    }
    const double retention = track_heat ? std::exp(-shift / thermal.cooling_time) : 0.;
    for (const auto &[cell, hit] : hits)
        m_current.emplace(cell, Visit{hit.start + shift, hit.fresh + hit.retained * retention, thermal.cooling_time,
                                      hit.centerline, hit.width});
    m_clock += elapsed;
    return early;
}

} // namespace Slic3r
