#include "BridgeSupport.hpp"
#include "PlanarSegments.hpp"

#include "../AABBTreeLines.hpp"
#include "../ExPolygon.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Flow.hpp"
#include "../Layer.hpp"
#include "../Line.hpp"
#include "../Point.hpp"
#include "../Polyline.hpp"
#include "../Print.hpp"
#include "../PrintBase.hpp"
#include "../PrintConfig.hpp"
#include "../libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

namespace Slic3r {
namespace {

bool planar_deposit(const ExtrusionPath &path)
{
    return !path.is_force_no_extrusion() && path.mm3_per_mm > 0. && path.width > 0. && path.height > 0. &&
           !path.z_contoured && !path.nonplanar_surface && !path.nonplanar_shell && !path.nonplanar_infill &&
           !path.nonplanar_schedule_owned && !path.staggered_perimeter && !path.staggered_transition &&
           !path.nonplanar_interlocking_wall && !path.smooth_outer_wall && !path.contour_z_generated &&
           !path.nonplanar_replacement_remainder && !path.nonplanar_transition && !path.nonplanar_feature_transition &&
           !path.nonplanar_leveling_transition && path.np_flow.empty() && path.polyline.points.size() > 1 &&
           !dynamic_cast<const ExtrusionPathSloped *>(&path);
}

} // namespace

struct BridgeSupport::Index {
    const Layer *layer;
    unsigned filament;
    bool arcs;
    AABBTreeLines::LinesDistancer<Linef> tree;
    std::vector<float> radii;

    Index(const Layer &below, unsigned slot, bool emit_arcs) : layer(&below), filament(slot), arcs(emit_arcs)
    {
        Linesf lines;
        for (const LayerRegion *region : below.regions()) {
            auto collect = [&](const ExtrusionPath &p) {
                if (!planar_deposit(p)) return;
                FlowRole role;
                switch (p.role()) {
                case erInternalInfill: role = frInfill; break;
                case erSolidInfill: role = frSolidInfill; break;
                case erPerimeter: role = frPerimeter; break;
                case erExternalPerimeter: role = frExternalPerimeter; break;
                default: return;
                }
                if (region->region().extruder(role) != slot + 1) return;
                const size_t start = lines.size();
                if (!PlanarSegments::visit_segments(p, arcs, [&](const Vec2d &a, const Vec2d &b, size_t) {
                        if ((a - b).squaredNorm() > 1e-12)
                            lines.emplace_back(a, b);
                        return true;
                    })) {
                    lines.resize(start);
                    return;
                }
                radii.resize(lines.size(), 0.5f * p.width);
            };
            for_each_extrusion_path(region->perimeters, collect);
            for_each_extrusion_path(region->fills, collect);
        }
        if (!lines.empty()) tree = AABBTreeLines::LinesDistancer<Linef>(lines);
    }

    template<class Check> bool sample(const ExtrusionPath &path, bool bridge, Check check) const
    {
        const auto supported = [&](const Vec2d &point) {
            const auto [d, id, nearest] = tree.distance_from_lines_extra<false>(point);
            // Require the core of a bridge bearing bead, not a grazing overlap.
            return id < radii.size() && d <= std::min(radii[id] * (bridge ? 0.8 : 1.), path.width * 0.5);
        };
        const double pitch = std::min(0.08, 0.2 * path.width);
        double distance = 0.;
        size_t probes = 0;
        if (!check(supported(unscale(path.first_point())), 0., 0)) return false;
        return PlanarSegments::visit_segments(path, arcs, [&](const Vec2d &a, const Vec2d &b, size_t end_index) {
            const double length = (b - a).norm();
            const double count = std::ceil(length / pitch);
            if (!std::isfinite(count) || count > 1000000.) return false;
            for (int i = 1; i <= int(count); ++i) {
                if ((++probes & 4095) == 0 && layer->object()->print()->canceled())
                    throw CanceledException();
                const double t = i / count;
                if (!check(supported(a + t * (b - a)), distance + length * t,
                           i == int(count) ? end_index : size_t(-1)))
                    return false;
            }
            distance += length;
            return true;
        });
    }
};

BridgeSupport::BridgeSupport() = default;
BridgeSupport::~BridgeSupport() = default;
void BridgeSupport::reset() { m_support.reset(); }

const BridgeSupport::Index *BridgeSupport::index(const Layer &layer, const ExtrusionPath &path,
                                                unsigned filament, bool emit_arcs)
{
    const Layer *below = layer.lower_layer;
    if (!below || !planar_deposit(path) || std::abs(below->print_z - layer.bottom_z()) > 0.001 ||
        path.width < 0.1 || !std::isfinite(path.width))
        return nullptr;
    if (!m_support || below != m_support->layer || filament != m_support->filament || emit_arcs != m_support->arcs)
        m_support = std::make_unique<Index>(*below, filament, emit_arcs);
    return m_support->radii.empty() ? nullptr : m_support.get();
}

bool BridgeSupport::fully_seated(const Layer &layer, const ExtrusionPath &path, unsigned filament, bool emit_arcs)
{
    const auto *below = index(layer, path, filament, emit_arcs);
    if (!below) return false;
    return below->sample(path, false, [](bool seated, double, size_t) { return seated; });
}

std::vector<BridgeSupport::Adjustment> BridgeSupport::adjustments(const Layer &layer, const ExtrusionPath &path,
    unsigned filament, const PrintRegionConfig &config, bool emit_arcs, double cooling_run_mm)
{
    const double limit = config.strength_bridge_span.value;
    // Subtract the exact no-boost setting before scaling. An FMA can
    // otherwise leave a tiny positive factor at exactly 100 percent.
    const double boost = (config.strength_bridge_speed.value - 100.) * .01;
    const bool accelerate = boost > 0. && boost <= 1.;
    const bool cooling = config.strength_deck_cooling.value && cooling_run_mm > 0.;
    if (config.localized_shrinkage_strategy.value != LocalizedShrinkageStrategy::StrengthPreserving ||
        path.role() != erInternalBridgeInfill || (!accelerate && !cooling) || !(limit > 0. && limit <= 20.))
        return {};
    const auto *below = index(layer, path, filament, emit_arcs);
    if (!below) return {};

    // A raster may be a single kilometre-scale polyline. Bound each speed
    // change by real, supported G-code vertices. Samples inside an arc or
    // a straight move prove support, but cannot introduce a new vertex.
    std::vector<Adjustment> plan(path.polyline.points.size() - 1);
    size_t start = size_t(-1);
    double previous = 0., longest = 0., distance = 0.;
    bool changed = false;
    // Keep short, seated turnarounds inside a cooling window. A single
    // uncertain span ends it, even if the entire raster is well supported
    // on average. Never switch the fan for each individual strand.
    size_t run = 0;
    double run_start = 0.;
    const auto finish_run = [&] {
        if (cooling && start != size_t(-1) && distance - run_start >= cooling_run_mm) {
            for (size_t i = run; i < start; ++i)
                plan[i].ease_cooling = true;
            changed = true;
        }
    };
    const bool valid = below->sample(path, true, [&](bool seated, double at, size_t vertex) {
        if (!seated) return true;
        longest = std::max(longest, at - previous);
        previous = at;
        if (vertex == size_t(-1)) return true;
        if (start == size_t(-1) || longest > 0.75 * limit) {
            finish_run();
            run = vertex;
            run_start = at;
        }
        if (accelerate && start != size_t(-1) && longest < limit && at - distance >= 4. * path.width) {
            const double gain = boost * std::min(1., 4. * (1. - longest / limit));
            for (size_t i = start; i < vertex; ++i)
                plan[i].speed_factor = 1. + gain;
            changed = true;
        }
        start = vertex;
        distance = at;
        longest = 0.;
        return true;
    });
    if (!valid) return {};
    finish_run();
    if (!changed) return {};
    return plan;
}

bool BridgeSupport::near_deck(const Layer &layer, const ExtrusionPath &path, int top_layers, bool emit_arcs)
{
    if (!planar_deposit(path)) return false;
    Polyline footprint;
    auto in_deck = [&](const Layer &candidate) {
        for (const LayerRegion *r : candidate.regions())
            if (r->region().config().localized_shrinkage_strategy.value == LocalizedShrinkageStrategy::StrengthPreserving)
                for (const ExPolygon &deck : r->hull_line_decks) {
                    if (!deck.contains(path.first_point()) || !deck.contains(path.last_point())) continue;
                    // An endpoint test misses holes and concave boundaries.
                    // Check the complete centerline, including any fitted arcs.
                    if (footprint.points.empty()) {
                        footprint.append(path.first_point());
                        if (!PlanarSegments::visit_segments(path, emit_arcs, [&](const Vec2d &, const Vec2d &end, size_t) {
                                footprint.append(Point::new_scale(end.x(), end.y()));
                                return true;
                            })) {
                            footprint.points.clear();
                            return false;
                        }
                    }
                    if (deck.contains(footprint)) return true;
                }
        return false;
    };
    if (layer.lower_layer && in_deck(*layer.lower_layer)) return true;
    const Layer *above = &layer;
    for (int i = 0; above && i <= std::min(32, top_layers); ++i, above = above->upper_layer)
        if (in_deck(*above)) return true;
    return false;
}
} // namespace Slic3r
