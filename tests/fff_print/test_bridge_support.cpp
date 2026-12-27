#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/ArcFitter.hpp"
#include "libslic3r/Circle.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/BridgeSupport.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"
#include "test_helpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {
ExtrusionPath strand(ExtrusionRole role, double x0, double y0, double x1, double y1)
{
    ExtrusionPath path(role, 0.08, 0.45f, 0.2f);
    path.polyline.points = {Point3::new_scale(x0, y0, 0.), Point3::new_scale(x1, y1, 0.)};
    return path;
}
} // namespace

TEST_CASE("Bridge speed is limited by the longest unsupported gap, not the length of the strand",
          "[BridgeSupport][HullLine]")
{
    Print print;
    Model model;
    Test::init_print({make_cube(30., 30., 1.)}, print, model, {
        {"localized_shrinkage_strategy", "strength_preserving"}, {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2}, {"strength_bridge_span", 8.}, {"strength_bridge_speed", "135%"}
    });
    print.process();
    const Layer &layer = *print.objects().front()->layers().at(2);
    PrintRegionConfig config = layer.regions().front()->region().config();
    auto &region = *layer.lower_layer->regions().front();
    region.perimeters.clear();
    region.fills.clear();
    auto anchor = [&](double x) { region.fills.append(strand(erInternalInfill, x, -1., x, 1.)); };
    anchor(-10.);
    anchor(0.);
    anchor(5.);
    anchor(10.);
    BridgeSupport support;
    const auto factor = [&](const ExtrusionPath &path, unsigned tool = 0, bool arcs = true) {
        const auto plan = support.adjustments(layer, path, tool, config, arcs);
        return plan.empty() ? 1. : plan.front().speed_factor;
    };
    auto bridge = strand(erInternalBridgeInfill, -10., 0., 10., 0.);
    SECTION("One long gap protects the whole strand") {
        CHECK(factor(bridge) == 1.);
    }
    SECTION("An existing supported vertex separates a long crossing from short ones") {
        bridge.polyline.points.insert(bridge.polyline.points.begin() + 1, Point3::new_scale(0., 0., 0.));
        const auto plan = support.adjustments(layer, bridge, 0, config, true);
        REQUIRE(plan.size() == 2);
        CHECK_THAT(plan[0].speed_factor, WithinAbs(1., 1e-6));
        CHECK_THAT(plan[1].speed_factor, WithinAbs(1.35, 1e-6));
    }
    SECTION("Cooling uses sustained runs independently of the speed limit") {
        config.strength_bridge_speed.value = 100.;
        config.strength_deck_cooling.value = true;
        bridge.polyline.points.insert(bridge.polyline.points.begin() + 1, Point3::new_scale(0., 0., 0.));
        const auto plan = support.adjustments(layer, bridge, 0, config, true, 9.);
        REQUIRE(plan.size() == 2);
        CHECK_FALSE(plan[0].ease_cooling);
        CHECK(plan[1].ease_cooling);
        CHECK_THAT(plan[1].speed_factor, WithinAbs(1., 1e-6));
        CHECK(support.adjustments(layer, bridge, 0, config, true, 11.).empty());
        CHECK(support.adjustments(layer, bridge, 1, config, true, 9.).empty());
        config.strength_deck_cooling.value = false;
        CHECK(support.adjustments(layer, bridge, 0, config, true, 9.).empty());
    }
    SECTION("A fitted arc cannot support a bead across its empty chord") {
        region.fills.clear();
        auto arc = strand(erInternalInfill, -5., 0., 5., 0.);
        const bool cw = GENERATE(true, false);
        arc.polyline.fitting_result.push_back({0, 1, cw ? EMovePathType::Arc_move_cw : EMovePathType::Arc_move_ccw,
            ArcSegment(Point(0, 0), scale_(5.), arc.first_point(), arc.last_point(),
                       cw ? ArcDirection::Arc_Dir_CW : ArcDirection::Arc_Dir_CCW)});
        region.fills.append(arc);
        bridge = strand(erInternalBridgeInfill, -5., 0., 5., 0.);
        CHECK(factor(bridge, 0, true) == 1.);
        CHECK_THAT(factor(bridge, 0, false), WithinAbs(1.35, 1e-6));
        bridge.polyline.fitting_result = arc.polyline.fitting_result;
        CHECK_THAT(factor(bridge, 0, true), WithinAbs(1.35, 1e-6));
    }
    SECTION("Real intermediate contacts count, but not contacts on other tools") {
        anchor(-5.);
        CHECK_THAT(factor(bridge), WithinAbs(1.35, 1e-6));
        CHECK(factor(bridge, 1) == 1.);
        CHECK_THAT(factor(bridge), WithinAbs(1.35, 1e-6));
        bridge.polyline.points.back() = Point3::new_scale(10.4, 0., 0.);
        CHECK(factor(bridge) == 1.);
    }
    SECTION("Only eligible planar internal bridges can accelerate") {
        anchor(-5.);
        CHECK(factor(strand(erBridgeInfill, -10., 0., 10., 0.)) == 1.);
        CHECK(factor(ExtrusionPathSloped(bridge, {0.5, 0.5}, {1., 1.})) == 1.);
        bridge.nonplanar_transition = true;
        CHECK(factor(bridge) == 1.);
        bridge.nonplanar_transition = false;
        bridge.nonplanar_surface = true;
        CHECK(factor(bridge) == 1.);
        bridge.nonplanar_surface = false;
        config.strength_bridge_span.value = 0.;
        CHECK(factor(bridge) == 1.);
        config.strength_bridge_span.value = 8.;
        config.strength_bridge_speed.value = 100.;
        CHECK(factor(bridge) == 1.);
    }
}

TEST_CASE("Deck fan relief follows the entire emitted centerline", "[BridgeSupport][HullLine]")
{
    Print print;
    Model model;
    Test::init_print({make_cube(30., 30., 1.)}, print, model, {
        {"localized_shrinkage_strategy", "strength_preserving"}, {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2}
    });
    print.process();
    const Layer &layer = *print.objects().front()->layers().at(2);
    layer.lower_layer->regions().front()->hull_line_decks.clear();
    auto &decks = layer.regions().front()->hull_line_decks;
    decks.clear();
    decks.emplace_back(Polygon({Point::new_scale(-6., -1.), Point::new_scale(6., -1.),
                                Point::new_scale(6., 1.), Point::new_scale(-6., 1.)}));
    BridgeSupport support;
    const auto covered = [&](const ExtrusionPath &path, bool arcs = true) {
        return support.near_deck(layer, path, 0, arcs);
    };
    CHECK_FALSE(covered(strand(erSolidInfill, 0., 0., 8., 0.)));
    CHECK_FALSE(covered(strand(erSolidInfill, 8., 0., 0., 0.)));
    auto path = strand(erSolidInfill, -5., 0., 5., 0.);
    CHECK(covered(path));
    path.polyline.points.insert(path.polyline.points.begin() + 1, Point3::new_scale(0., 2., 0.));
    CHECK_FALSE(covered(path));
    path.polyline.points.erase(path.polyline.points.begin() + 1);
    path.polyline.fitting_result.push_back({0, 1, EMovePathType::Arc_move_cw,
        ArcSegment(Point(0, 0), scale_(5.), path.first_point(), path.last_point(), ArcDirection::Arc_Dir_CW)});
    CHECK_FALSE(covered(path));
    CHECK(covered(path, false));
}

TEST_CASE("Supported internal bridges export at a bounded speed and keep their extrusion",
          "[BridgeSupport][HullLine]")
{
    auto export_bridge = [](const char *strategy, bool seated, int solid_speed, int flow_limit = 20, bool mixed = false) {
        Print print;
        Model model;
        Test::init_print({make_cube(30., 30., 1.)}, print, model, {
            {"localized_shrinkage_strategy", strategy}, {"strength_bridge_span", 8.}, {"strength_bridge_speed", "135%"},
            {"strength_wall_timing", false}, {"strength_deck_density", false}, {"strength_deck_cooling", false},
            {"layer_height", 0.2}, {"initial_layer_print_height", 0.2}, {"wall_loops", 2},
            {"top_shell_layers", 0}, {"bottom_shell_layers", 0}, {"top_shell_thickness", 0.}, {"bottom_shell_thickness", 0.},
            {"sparse_infill_density", "0%"}, {"internal_solid_infill_speed", solid_speed},
            {"bridge_speed", 20}, {"internal_bridge_speed", "100%"}, {"slow_down_for_layer_cooling", false},
            {"slow_down_layers", 0}, {"filament_max_volumetric_speed", flow_limit},
            {"filament_adaptive_volumetric_speed", false}, {"enable_volumetric_speeds", false}
        });
        print.process();
        const Layer &layer = *print.objects().front()->layers().at(2);
        ExtrusionEntityCollection under, fill;
        for (int x = -10; x <= 10; x += seated ? 5 : 10)
            under.append(strand(erInternalInfill, x, -1., x, 1.));
        auto raster = strand(erInternalBridgeInfill, -10., 0., 10., 0.);
        if (mixed) {
            // Only the right half has an additional intermediate bearing.
            under.append(strand(erInternalInfill, 5., -1., 5., 1.));
            raster.polyline.points.insert(raster.polyline.points.begin() + 1, Point3::new_scale(0., 0., 0.));
        }
        layer.lower_layer->regions().front()->fills.append(under);
        fill.append(raster);
        layer.regions().front()->fills.append(fill);
        GCodeProcessorResult result;
        Test::gcode(print, &result);
        double speed = 0., amount = 0., slowest = 1000.;
        unsigned last_deposit = 0;
        for (const auto &move : result.moves)
            if (move.type == EMoveType::Extrude && move.extrusion_role == erInternalBridgeInfill) {
                speed = std::max<double>(speed, move.feedrate);
                slowest = std::min<double>(slowest, move.feedrate);
                if (last_deposit != move.gcode_id) {
                    amount += move.delta_extruder;
                    last_deposit = move.gcode_id;
                }
            }
        REQUIRE(amount > 0.);
        if (mixed)
            CHECK_THAT(slowest, WithinAbs(20., 0.01));
        return std::make_pair(speed, amount);
    };
    const auto plain = export_bridge("disabled", true, 100);
    const auto seated = export_bridge("strength_preserving", true, 100);
    CHECK_THAT(plain.first, WithinAbs(20., 0.01));
    CHECK_THAT(seated.first, WithinAbs(27., 0.01));
    CHECK_THAT(seated.second, WithinAbs(plain.second, 1.e-6));
    CHECK_THAT(export_bridge("strength_preserving", false, 100).first, WithinAbs(20., 0.01));
    CHECK_THAT(export_bridge("strength_preserving", true, 24).first, WithinAbs(24., 0.01));
    // At 0.08 mm³/mm a 2 mm³/s filament cannot exceed 25 mm/s.
    CHECK_THAT(export_bridge("strength_preserving", true, 100, 2).first, WithinAbs(25., 0.01));
    const auto mixed = export_bridge("strength_preserving", false, 100, 20, true);
    CHECK_THAT(mixed.first, WithinAbs(27., 0.01));
    CHECK_THAT(mixed.second, WithinAbs(export_bridge("disabled", false, 100, 20, true).second, 1.e-6));
}

TEST_CASE("Only sustained short internal spans ease inherited bridge cooling in exported G-code",
          "[BridgeSupport][HullLine][Cooling]")
{
    enum class Mode { SpeedOff, SpeedCapped, ExplicitFan, CoolingOff, StrategyOff, ShortLayer };
    const auto mode = GENERATE(Mode::SpeedOff, Mode::SpeedCapped, Mode::ExplicitFan,
                               Mode::CoolingOff, Mode::StrategyOff, Mode::ShortLayer);
    const bool short_layer = mode == Mode::ShortLayer;
    const bool ease = mode == Mode::SpeedOff || mode == Mode::SpeedCapped;
    const int override_fan = mode == Mode::ExplicitFan ? 40 : -1;
    Print print;
    Model model;
    Test::init_print({make_cube(110., 20., 1.)}, print, model, {
        {"localized_shrinkage_strategy", mode == Mode::StrategyOff ? "disabled" : "strength_preserving"},
        {"strength_bridge_span", 8.}, {"strength_bridge_speed", mode == Mode::SpeedCapped ? "135%" : "100%"},
        {"strength_deck_cooling", mode != Mode::CoolingOff}, {"strength_wall_timing", false}, {"strength_deck_density", false},
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2}, {"wall_loops", 2},
        {"top_shell_layers", 0}, {"bottom_shell_layers", 0}, {"top_shell_thickness", 0.}, {"bottom_shell_thickness", 0.},
        {"sparse_infill_density", "0%"}, {"bridge_speed", 20}, {"internal_bridge_speed", "100%"},
        {"internal_solid_infill_speed", mode == Mode::SpeedCapped ? 20 : 100}, {"filament_max_volumetric_speed", 20},
        {"filament_adaptive_volumetric_speed", false}, {"enable_volumetric_speeds", false}, {"enable_overhang_speed", false},
        {"slow_down_layers", 0}, {"slow_down_for_layer_cooling", false}, {"slow_down_layer_time", short_layer ? 100 : 1},
        {"fan_cooling_layer_time", short_layer ? 120 : 2}, {"fan_min_speed", 20}, {"fan_max_speed", 80},
        {"filament_type", "PETG"}, {"reduce_fan_stop_start_freq", true}, {"enable_overhang_bridge_fan", true},
        {"overhang_fan_speed", 100}, {"internal_bridge_fan_speed", override_fan},
        {"close_fan_the_first_x_layers", 0}, {"initial_layer_fan_speed", -1}, {"full_fan_speed_layer", 0},
        {"fan_speedup_time", 0.5}, {"fan_speedup_overhangs", false}, {"fan_kickstart", 0},
        {"part_cooling_fan_min_pwm", 0}, {"auxiliary_fan", false}, {"gcode_flavor", "marlin2"}
    });
    print.process();
    const Layer &layer = *print.objects().front()->layers().at(2);
    ExtrusionEntityCollection under, fill;
    for (int x = -45; x <= 45; x += 5)
        if (x <= 15 || x >= 35)
            under.append(strand(erInternalInfill, x, -1., x, 1.));
    layer.lower_layer->regions().front()->fills.append(under);

    // Four 15 mm moves over 5 mm bearings form one sustained run. The
    // 20 mm gap ends it; the last 10 mm alone cannot justify fan cycling.
    ExtrusionPathOriented raster(erInternalBridgeInfill, 0.08, 0.45f, 0.2f);
    for (int x : {-45, -30, -15, 0, 15, 35, 45})
        raster.polyline.points.push_back(Point3::new_scale(x, 0., 0.));
    fill.no_sort = true;
    fill.append(raster);
    layer.regions().front()->fills.append(fill);

    GCodeProcessorResult result;
    const auto output = Test::gcode(print, &result);
    CHECK(output.find(";_INTERNAL_BRIDGE_FAN_") == std::string::npos);
    // Marlin M106: half of the inherited 20-to-100% boost is 60% (153/255).
    CHECK((output.find("M106 S153") != std::string::npos) == ease);
    const double full = override_fan >= 0 ? override_fan : 100.;
    double distance = 0.;
    for (size_t i = 1; i < result.moves.size(); ++i) {
        const auto &move = result.moves[i];
        if (move.type != EMoveType::Extrude || move.extrusion_role != erInternalBridgeInfill)
            continue;
        const double length = std::abs(move.position.x() - result.moves[i - 1].position.x());
        const double midpoint = distance + 0.5 * length;
        distance += length;
        CHECK_THAT(move.feedrate, WithinAbs(20., 0.01));
        // The 0.5 s fan lead can restore full cooling 10 mm before the gap.
        if (midpoint < 45.)
            CHECK_THAT(move.fan_speed, WithinAbs(ease ? 60. : full, 0.25));
        else if (midpoint >= 60.)
            CHECK_THAT(move.fan_speed, WithinAbs(full, 0.25));
    }
    CHECK_THAT(distance, WithinAbs(90., 0.01));
}
