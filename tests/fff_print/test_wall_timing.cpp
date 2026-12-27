#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/ArcFitter.hpp"
#include "libslic3r/Circle.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCode/WallTiming.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"
#include "test_helpers.hpp"

#include <algorithm>
#include <map>

using namespace Slic3r;

namespace {

ExtrusionPath line(ExtrusionRole role, double length, double y = 0.)
{
    ExtrusionPath path(role, 0.08, 0.45f, 0.2f);
    path.polyline.points = {Point3::new_scale(0., y, 0.), Point3::new_scale(length, y, 0.)};
    return path;
}

constexpr WallTiming::Region region{0, 0, 0, 0};
constexpr WallTiming::Thermal thermal{220., 20., 5.};
double feed(const ExtrusionPath &) { return 10.; }

struct DeckTiming {
    double peak;
    double solid, bridge, early_solid;
    bool fill_first() const { return early_solid > 0.; }
};

enum class SolidGroup { Single, OrderedPair, SortablePair };

DeckTiming timed_deck(bool enabled, const char *strategy, bool seated = true, double cooling_time = 5.,
                      SolidGroup group = SolidGroup::Single)
{
    Print print;
    Model model;
    Test::init_print({make_cube(20., 20., 1.)}, print, model, {
        {"localized_shrinkage_strategy", strategy}, {"strength_wall_timing", enabled},
        {"strength_bridge_span", 0.}, {"strength_deck_cooling", false}, {"strength_deck_density", false},
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2}, {"wall_loops", 2},
        {"top_shell_layers", 0}, {"bottom_shell_layers", 0}, {"top_shell_thickness", 0.}, {"bottom_shell_thickness", 0.},
        {"sparse_infill_density", "0%"}, {"hull_line_extra_perimeters", 0},
        {"wall_generator", "classic"}, {"wall_sequence", "inner wall/outer wall"}, {"is_infill_first", false},
        {"outer_wall_speed", 100}, {"inner_wall_speed", 100}, {"internal_solid_infill_speed", 10},
        {"bridge_speed", 10}, {"internal_bridge_speed", "100%"}, {"travel_speed", 300},
        {"filament_type", "Unlisted blend"}, {"nozzle_temperature", 220}, {"chamber_temperature", 0},
        {"warp_ambient_temperature", 20}, {"slow_down_layer_time", cooling_time},
        {"slow_down_for_layer_cooling", false}, {"slow_down_layers", 0}, {"filament_adaptive_volumetric_speed", false},
        {"enable_volumetric_speeds", false}
    });
    print.process();
    if (seated) {
        ExtrusionEntityCollection lower;
        lower.append(line(erInternalInfill, 7., -5.));
        print.objects().front()->layers().at(1)->regions().front()->fills.append(lower);
    }
    auto &fills = print.objects().front()->layers().at(2)->regions().front()->fills;
    fills.clear();
    ExtrusionEntityCollection solid, bridge;
    solid.no_sort = group != SolidGroup::SortablePair;
    bridge.no_sort = true;
    solid.append(line(erSolidInfill, 7., -5.));
    if (group != SolidGroup::Single)
        solid.append(line(erSolidInfill, 7., -4.55)); // Same length, no seat on the layer below.
    for (int row = 0; row < 18; ++row)
        bridge.append(line(erInternalBridgeInfill, 7., -4. + 0.45 * row));
    fills.append(solid);
    fills.append(bridge);
    GCodeProcessorResult result;
    Test::gcode(print, &result);
    std::map<unsigned, double> outer;
    double elapsed = 0., solid_e = 0., bridge_e = 0., early_solid = 0.;
    unsigned last_deposit = 0;
    for (const auto &move : result.moves) {
        // Acceleration preview vertices for one G1 repeat its E delta.
        // Sum material once per command, but time over every subsegment.
        if (move.type == EMoveType::Extrude && move.gcode_id != last_deposit) {
            last_deposit = move.gcode_id;
            if (move.extrusion_role == erExternalPerimeter)
                outer.emplace(move.layer_id, elapsed);
            if (move.extrusion_role == erSolidInfill) {
                if (outer.count(move.layer_id) == 0)
                    early_solid += move.delta_extruder;
                solid_e += move.delta_extruder;
            }
            if (move.extrusion_role == erInternalBridgeInfill) {
                REQUIRE(outer.count(move.layer_id) == 1);
                bridge_e += move.delta_extruder;
            }
        }
        elapsed += move.time[0];
    }
    REQUIRE(outer.size() == 5);
    return {std::max(outer.at(2) - outer.at(1), outer.at(3) - outer.at(2)), solid_e, bridge_e, early_solid};
}

} // namespace

TEST_CASE("Enabling strength-preserving wall timing reduces the exported peak revisit interval without cutting fill", "[WallTiming]")
{
    const auto disabled = timed_deck(false, "strength_preserving");
    const auto enabled = timed_deck(true, "strength_preserving");
    const auto other = timed_deck(true, "disabled");
    CHECK_FALSE(disabled.fill_first());
    CHECK_FALSE(other.fill_first());
    CHECK_FALSE(timed_deck(true, "strength_preserving", false).fill_first());
    // Same geometry and feed rates. A much longer cooling horizon leaves
    // enough heat in the deck-side visit to keep the original wall order.
    CHECK_FALSE(timed_deck(true, "strength_preserving", true, 30.).fill_first());
    CHECK(enabled.fill_first());
    CHECK(enabled.peak < disabled.peak);
    REQUIRE(disabled.solid > 0.);
    REQUIRE(disabled.bridge > 0.);
    CHECK_THAT(disabled.bridge, Catch::Matchers::WithinAbs(18. * disabled.solid, 1.e-4));
    CHECK_THAT(enabled.solid, Catch::Matchers::WithinAbs(disabled.solid, 1.e-4));
    CHECK_THAT(enabled.bridge, Catch::Matchers::WithinAbs(disabled.bridge, 1.e-4));
}

TEST_CASE("Only the seated half of a sortable pair can print early and an ordered pair stays intact", "[WallTiming]")
{
    const auto ordered = timed_deck(true, "strength_preserving", true, 5., SolidGroup::OrderedPair);
    const auto sortable = timed_deck(true, "strength_preserving", true, 5., SolidGroup::SortablePair);
    REQUIRE(ordered.solid > 0.);
    CHECK_FALSE(ordered.fill_first());
    CHECK_THAT(sortable.early_solid, Catch::Matchers::WithinAbs(0.5 * ordered.solid, 1.e-4));
    CHECK_THAT(sortable.solid, Catch::Matchers::WithinAbs(ordered.solid, 1.e-4));
    CHECK_THAT(sortable.bridge, Catch::Matchers::WithinAbs(ordered.bridge, 1.e-4));
}

TEST_CASE("A colder or thinner prior wall limits the delay at the same nominal feed", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    auto previous = wall;
    auto prior = thermal;
    const auto solid = line(erSolidInfill, 30.);
    const auto bridge = line(erInternalBridgeInfill, 90.);
    const int condition = GENERATE(0, 1, 2, 3);
    if (condition == 1)
        prior.nozzle_temperature = 120.;
    if (condition == 2)
        previous.mm3_per_mm *= 0.5;
    if (condition == 3)
        prior.ambient_temperature = 120.;
    CHECK(timing.plan(1, region, {&previous}, {}, feed, 100., 1., 0., {}, prior).empty());
    const auto early = timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., 1., 0., {}, thermal);
    CHECK(early.empty() == (condition != 0));
}

TEST_CASE("Repeated local wall visits carry heat forward only through adjacent contacts", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10., -0.49);
    const auto remote = line(erExternalPerimeter, 10., 0.49); // Same grid row, no bead overlap.
    const auto solid = line(erSolidInfill, 40.);
    const auto bridge = line(erInternalBridgeInfill, 80.);
    const bool same_place = GENERATE(true, false);
    CHECK(timing.plan(1, region, {same_place ? &wall : &remote}, {}, feed, 100., 1., 0., {}, thermal).empty());
    CHECK(timing.plan(2, region, {&wall}, {}, feed, 100., 1., 0., {}, thermal).empty());
    const auto early = timing.plan(3, region, {&wall}, {&solid, &bridge}, feed, 100., 1., 0., {}, thermal);
    CHECK(early.empty() == !same_place);
}

TEST_CASE("An unavailable cooling horizon leaves interval balancing in charge", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 40.);
    const auto bridge = line(erInternalBridgeInfill, 80.);
    auto unknown = thermal;
    unknown.cooling_time = 0.;
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1., 0., {}, unknown).empty());
    CHECK_FALSE(timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., 1., 0., {}, thermal).empty());
}

TEST_CASE("Nearby walls in the same timing cells must have overlapping bead footprints", "[WallTiming]")
{
    WallTiming timing;
    const auto prior = line(erExternalPerimeter, 10., -0.49);
    const bool overlap = GENERATE(false, true);
    const auto wall = line(erExternalPerimeter, 10., overlap ? -0.2 : 0.49);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    // Both walls round to row zero. Only the 0.29 mm offset is less than
    // the sum of the radii of the two 0.45 mm beads.
    CHECK(timing.plan(1, region, {&prior}, {}, feed, 100., 1., 0., {}, thermal).empty());
    const auto early = timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., 1., 0., {}, thermal);
    CHECK(early.empty() == !overlap);
}

TEST_CASE("An emitted semicircle shares heat with its next sweep but not its chord", "[WallTiming]")
{
    WallTiming timing;
    const auto chord = line(erExternalPerimeter, 10.);
    auto arc = chord;
    arc.polyline.fitting_result.push_back({0, 1, EMovePathType::Arc_move_ccw,
        ArcSegment(Point::new_scale(5., 0.), scale_(5.), arc.first_point(), arc.last_point(), ArcDirection::Arc_Dir_CCW)});
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    const bool emit_arcs = GENERATE(true, false);
    const bool same_curve = GENERATE(true, false);
    CHECK(timing.plan(1, region, {&arc}, {}, feed, 100., 1., 0., {}, thermal, emit_arcs).empty());
    const auto early = timing.plan(2, region, {same_curve ? &arc : &chord}, {&solid, &bridge},
                                   feed, 100., 1., 0., {}, thermal, emit_arcs);
    const bool coincident = same_curve || !emit_arcs;
    CHECK(early.empty() == !coincident);
}

TEST_CASE("A deck shares supported fill across the wall visit without moving bridge spans", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1.).empty());
    const auto early = timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., 1.);
    REQUIRE(early.size() == 1);
    CHECK(early.front() == &solid);
    CHECK(timing.plan(3, region, {&wall}, {&solid, &bridge}, feed, 100., 1.).empty());
}

TEST_CASE("An ordered group keeps its bridge anchors while a separate seated strand moves", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto supported = line(erSolidInfill, 10.);
    const auto unsupported = line(erInternalInfill, 10.);
    ExtrusionEntityCollection anchored;
    anchored.no_sort = true;
    anchored.append(line(erSolidInfill, 10.));
    anchored.append(line(erInternalBridgeInfill, 100.));
    const auto seated = [&](const ExtrusionEntity &entity) { return &entity != &unsupported; };
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1., 0., seated, thermal).empty());
    const auto early = timing.plan(2, region, {&wall}, {&anchored, &unsupported, &supported},
                                   feed, 100., 1., 0., seated, thermal);
    REQUIRE(early.size() == 1);
    CHECK(early.front() == &supported);
}

TEST_CASE("The colder island keeps its wall first even when the next island has spare time", "[WallTiming]")
{
    WallTiming timing;
    const auto a = line(erExternalPerimeter, 10.);
    const auto b = line(erExternalPerimeter, 10., 6.);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    CHECK(timing.plan(1, region, {&a}, {&bridge}, feed, 100., 1.).empty());
    CHECK(timing.plan(1, region, {&b}, {}, feed, 100., 1.).empty());
    CHECK_FALSE(timing.plan(2, region, {&b}, {&solid, &bridge}, feed, 100., 1.).empty());
    CHECK(timing.plan(2, region, {&a}, {&solid, &bridge}, feed, 100., 1.).empty());
}

TEST_CASE("A different object, copy, tool, region or nonadjacent layer cannot supply wall history", "[WallTiming]")
{
    const int changed = GENERATE(0, 1, 2, 3, 4);
    auto next = region;
    if (changed < 4)
        ++next[changed];
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1.).empty());
    CHECK(timing.plan(changed == 4 ? 3 : 2, next, {&wall}, {&solid, &bridge}, feed, 100., 1.).empty());
}

TEST_CASE("A faster internal bridge leaves less time to redistribute fill", "[WallTiming]")
{
    const double ratio = GENERATE(1., 2.);
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 40.);
    const auto bridge = line(erInternalBridgeInfill, 80.);
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., ratio).empty());
    const auto early = timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., ratio);
    CHECK(early.empty() == (ratio > 1.));
}

TEST_CASE("A shared corner or a cooling slowdown is insufficient reason to delay the wall", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1.).empty());
    SECTION("Only the corner of a new wall is near the old one") {
        auto crossing = wall;
        crossing.polyline.points.back() = Point3::new_scale(0., 10., 0.);
        CHECK(timing.plan(2, region, {&crossing}, {&solid, &bridge}, feed, 100., 1.).empty());
    }
    SECTION("Cooling can already stretch the shorter interval to the deck time") {
        CHECK(timing.plan(2, region, {&wall}, {&solid, &bridge}, feed, 100., 1., 12.).empty());
    }
}

TEST_CASE("Timing never moves unsupported walls or interferes with scheduled nozzle heights", "[WallTiming]")
{
    WallTiming timing;
    const auto wall = line(erExternalPerimeter, 10.);
    const auto solid = line(erSolidInfill, 20.);
    const auto bridge = line(erInternalBridgeInfill, 100.);
    CHECK(timing.plan(1, region, {&wall}, {}, feed, 100., 1.).empty());
    auto inner = line(erPerimeter, 10., 0.45);
    inner.z_contoured = inner.staggered_perimeter = true;
    for (auto &p : inner.polyline.points)
        p.z() = Point3::new_scale(0., 0., 0.1).z();
    SECTION("A raised brick can follow nominal fill") {
        CHECK_FALSE(timing.plan(2, region, {&inner, &wall}, {&solid, &bridge}, feed, 100., 1.).empty());
    }
    SECTION("A lowered brick prevents a change") {
        inner.polyline.points.front().z() *= -1;
        CHECK(timing.plan(2, region, {&inner, &wall}, {&solid, &bridge}, feed, 100., 1.).empty());
    }
    SECTION("A loop waiting for supporting fill prevents a change") {
        ExtrusionLoop deferred(wall);
        deferred.print_after_infill = true;
        CHECK(timing.plan(2, region, {&deferred}, {&solid, &bridge}, feed, 100., 1.).empty());
    }
    SECTION("A buried course still belongs to its nonplanar schedule") {
        auto owned = solid;
        owned.nonplanar_schedule_owned = true;
        CHECK(timing.plan(2, region, {&wall}, {&owned, &bridge}, feed, 100., 1.).empty());
    }
}
