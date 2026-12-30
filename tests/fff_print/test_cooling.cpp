#include <catch2/catch_all.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/Print.hpp"
#include "libslic3r/calib.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include "test_helpers.hpp"
#include "libslic3r/GCode/CoolingBuffer.hpp"
#include "libslic3r/GCode/FanMover.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/GCodeWriter.hpp"
#include "libslic3r/GCodeReader.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {
const std::string source_one = ";_ORCA_INTERNAL_SOURCE:123:1\n";
const std::string source_two = ";_ORCA_INTERNAL_SOURCE:123:2\n";
const std::string source_clear = ";_ORCA_INTERNAL_SOURCE:123:0\n";

std::size_t check_cooling_source_scopes(const std::string& marked, const std::string& plain)
{
    std::string stripped;
    std::vector<int> events;
    int active = 0;
    std::size_t extrusions = 0;
    GCodeReader reader;
    reader.parse_buffer(marked, [&](GCodeReader& state, const GCodeReader::GCodeLine& line) {
        const auto text = line.raw() + '\n';
        if (text == source_one || text == source_two) {
            CHECK(active == 0);
            active = text == source_one ? 1 : 2;
            events.push_back(active);
        } else if (text == source_clear) {
            CHECK(active != 0);
            active = 0;
            events.push_back(0);
        } else {
            stripped += text;
            // Relative positive E commands are deposition in these fixtures.
            if (line.cmd_is("G1") && line.has(X) && line.has(E) && line.e() > 0) {
                ++extrusions;
                REQUIRE(active != 0);
                const float minimum = active == 1 ? 0.f : 10.f;
                const float maximum = active == 1 ? 10.f : 20.f;
                CHECK(state.x() >= minimum - 0.001f);
                CHECK(line.new_X(state) <= maximum + 0.001f);
                CHECK(line.new_X(state) > minimum);
            }
        }
    });
    CHECK(active == 0);
    const std::vector<int> expected{1, 0, 2, 0};
    CHECK(events == expected);
    CHECK(stripped == plain);
    return extrusions;
}
} // namespace

TEST_CASE("Cooling preserves source scopes across buffered layers and slowdown", "[Cooling][DepositionProvenance]")
{
    const auto run = [](bool marked) {
        PrintConfig config;
        config.use_relative_e_distances.value = true;
        config.fan_min_speed.values = {30};
        config.fan_max_speed.values = {80};
        config.close_fan_the_first_x_layers.values = {0};
        config.initial_layer_fan_speed.values = {-1};
        config.full_fan_speed_layer.values = {0};
        config.slow_down_for_layer_cooling.values = {true};
        config.slow_down_layer_time.values = {20};
        config.slow_down_min_speed.values = {1};
        config.dont_slow_down_outer_wall.values = {false};
        GCode generator;
        generator.apply_print_config(config);
        generator.writer().set_extruders({0});
        CoolingBuffer cooling(generator);
        std::string first = "G1 X0 Y0 Z0.2 F600\n";
        if (marked) first += source_one;
        first += "G1 F600 ;_EXTRUDE_SET_SPEED\nG1 X10 E1\n;_EXTRUDE_END\n";
        // Leave the first scope open across the buffered call boundary.
        CHECK(cooling.process_layer(std::move(first), 1, false).empty());
        std::string second;
        if (marked) second += source_clear + source_two;
        second += "G1 F600 ;_EXTRUDE_SET_SPEED\nG1 X20 E1\n;_EXTRUDE_END\n";
        if (marked) second += source_clear;
        return cooling.process_layer(std::move(second), 2, true);
    };
    const auto plain = run(false);
    bool slowed = false;
    GCodeReader reader;
    reader.parse_buffer(plain, [&](GCodeReader&, const GCodeReader::GCodeLine& line) {
        if (line.cmd_is("G1") && line.has(F) && line.f() < 600.f) slowed = true;
    });
    REQUIRE(slowed);
    CHECK(check_cooling_source_scopes(run(true), plain) == 2);
}

TEST_CASE("Fan timing retains distinct source ownership when splitting buffered moves", "[Cooling][FanMover][DepositionProvenance]")
{
    const bool kickstart = GENERATE(false, true);
    const auto run = [kickstart](bool marked) {
        PrintConfig config;
        config.use_relative_e_distances.value = true;
        GCodeWriter writer;
        writer.apply_print_config(config);
        FanMover mover(writer, kickstart ? 0.f : 0.3f, false, true, false, kickstart ? 1.f : 0.f);
        std::string first = "M106 S0\nG1 X0 Y0 F600\n";
        if (marked) first += source_one;
        first += "G1 X10 E1 F600\n";
        std::string output = mover.process_gcode(first, false);
        std::string second;
        if (marked) second += source_clear;
        second += "M106 S51\n";
        if (marked) second += source_two;
        second += "G1 X20 E1 F600\n";
        if (marked) second += source_clear;
        output += mover.process_gcode(second, false);
        output += mover.process_gcode("", true);
        return output;
    };
    const auto plain = run(false);
    CHECK(check_cooling_source_scopes(run(true), plain) > 2);
}

TEST_CASE("Custom fan changes restore the active cooling request", "[Cooling][FanResume]")
{
    const bool overhang = GENERATE(false, true);
    const int normal_fan = GENERATE(0, 100);
    PrintConfig config;
    config.fan_min_speed.values = {double(normal_fan)};
    config.fan_max_speed.values = {double(normal_fan)};
    config.reduce_fan_stop_start_freq.values = {true};
    config.close_fan_the_first_x_layers.values = {0};
    config.initial_layer_fan_speed.values = {-1};
    config.full_fan_speed_layer.values = {0};
    config.overhang_fan_speed.values = {80};
    config.enable_overhang_bridge_fan.values = {true};
    config.slow_down_for_layer_cooling.values = {false};
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0});
    CoolingBuffer cooling(generator);
    std::string input = overhang ? ";_OVERHANG_FAN_START\n" : "";
    input += "M106 S200\n;_FORCE_RESUME_FAN_SPEED\nG1 X1 F600\n";
    const std::string output = cooling.process_layer(std::move(input), 2, true);
    const auto custom = output.find("M106 S200");
    REQUIRE(custom != std::string::npos);
    const std::string expected = normal_fan == 100 ? "M106 S255" : overhang ? "M106 S204" : "M106 S0";
    const auto restored = output.find(expected, custom);
    REQUIRE(restored != std::string::npos);
    CHECK(restored < output.find("G1 X1"));
    CHECK(output.find("_FORCE_RESUME_FAN_SPEED") == std::string::npos);
}

TEST_CASE("Tool boundaries restore incoming cooling after selecting the tool", "[Cooling][FanResume][Toolchange]")
{
    const bool first_layer = GENERATE(false, true);
    const bool custom_fan = GENERATE(false, true);
    const bool same_fan = GENERATE(false, true);
    const bool continuing_feature = GENERATE(false, true);
    CAPTURE(first_layer, custom_fan, same_fan, continuing_feature);
    const auto dynamic = multifilament_config(2, {
        {"filament_type", "ASA;TPU"},
        {"fan_min_speed", same_fan ? "0,0" : "0,40"},
        {"fan_max_speed", same_fan ? "0,0" : "0,40"},
        {"reduce_fan_stop_start_freq", "1,1"},
        {"close_fan_the_first_x_layers", "1,1"},
        {"initial_layer_fan_speed", "-1,-1"}, {"full_fan_speed_layer", "0,0"},
        {"overhang_fan_speed", "80,80"}, {"enable_overhang_bridge_fan", "0,1"},
        {"slow_down_for_layer_cooling", "0,0"}});
    PrintConfig config;
    config.apply(dynamic, true);
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0, 1});
    CoolingBuffer cooling(generator);
    const std::string cleaning = custom_fan ?
        ";_FAN_MOVER_SKIP_START\nM106 S200\n;_FAN_MOVER_SKIP_END\n;_FORCE_RESUME_FAN_SPEED\n" : "";
    // Consecutive feature paths may share a START across tools. The incoming
    // profile decides whether it applies; END always clears the shared scope.
    const std::string end = continuing_feature ? "" : ";_OVERHANG_FAN_END\n";
    std::string input = ";_OVERHANG_FAN_START\nT1\n" + cleaning +
        end + "G1 X1 E1 F600\nG1 X9 E2 F60\n;_OVERHANG_FAN_START\nT0\n" + cleaning +
        ";_OVERHANG_FAN_END\nG1 X2 E2 F600\n";
    const auto cooled = cooling.process_layer(std::move(input), first_layer ? 0 : 2, true);
    FanMover mover(generator.writer(), 3.f, false, true, false, 0.f);
    const std::string output = mover.process_gcode(cooled, true);
    INFO(output);
    const auto tpu = output.find("T1\n");
    const auto asa = output.find("T0\n");
    REQUIRE(tpu != std::string::npos);
    REQUIRE(asa != std::string::npos);
    const std::string expected_tpu = first_layer || same_fan ? "M106 S0" : "M106 S102";
    // Each incoming tool receives a command immediately after T, not before it.
    CHECK(output.compare(tpu + 3, expected_tpu.size(), expected_tpu) == 0);
    CHECK(output.compare(asa + 3, 7, "M106 S0") == 0);
    if (custom_fan) {
        const auto tpu_custom = output.find("M106 S200", tpu);
        const auto asa_custom = output.find("M106 S200", asa);
        REQUIRE(tpu_custom != std::string::npos);
        REQUIRE(asa_custom != std::string::npos);
        const auto active_tpu = continuing_feature && !first_layer ? "M106 S204" : expected_tpu;
        CHECK(output.find(active_tpu, tpu_custom) < output.find("G1 X1"));
        CHECK(output.find("M106 S0", asa_custom) < output.find("G1 X2"));
    }
    if (continuing_feature && !first_layer)
        CHECK(output.find("M106 S204", tpu) < output.find("G1 X1"));
}

namespace {
FullPrintConfig warp_fan_profile()
{
    FullPrintConfig config;
    config.apply(multifilament_config(1, {
        {"filament_type", "ASA"}, {"warp_long_layer_fan_limit", "20%"},
        {"fan_min_speed", "40"}, {"fan_max_speed", "80"}, {"reduce_fan_stop_start_freq", "1"},
        {"fan_speedup_time", "0"}, {"fan_kickstart", "0"},
        {"fan_cooling_layer_time", "16"}, {"slow_down_layer_time", "4"}, {"slow_down_for_layer_cooling", "0"},
        {"auxiliary_fan", "1"}, {"additional_cooling_fan_speed", "60"}, {"part_cooling_fan_min_pwm", "0"},
        {"close_fan_the_first_x_layers", "0"}, {"initial_layer_fan_speed", "-1"}, {"full_fan_speed_layer", "0"},
        {"gcode_flavor", "marlin2"}}), true);
    return config;
}

// Part/aux duty at each extrusion; -1 means Orca never addressed that fan.
using FanTargets = std::vector<std::array<int, 2>>;
FanTargets fan_targets(const PrintConfig &config, std::string input, size_t layer = 3, bool logical_tools = false)
{
    GCode generator;
    generator.apply_print_config(config);
    std::vector<unsigned> tools;
    for (unsigned i = 0; i < config.filament_type.values.size(); ++i) tools.push_back(i);
    generator.writer().set_extruders(tools);
    CoolingBuffer cooling(generator, logical_tools);
    // A layer with no extrusion-speed marker is deliberately untimed.
    const auto output = cooling.process_layer("G1 F60 ;_EXTRUDE_SET_SPEED\n" + input + ";_EXTRUDE_END\n", layer, true);
    CHECK(output.find("_FAN_") == std::string::npos);
    FanTargets targets;
    int part = -1, aux = -1, second_aux = -1;
    GCodeReader reader;
    reader.parse_buffer(output, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("M106")) {
            float port = 0.f, pwm = 0.f;
            REQUIRE(line.has_value('S', pwm));
            const int speed = int(std::round(pwm * 100. / 255.));
            if (!line.has_value('P', port))
                part = speed;
            else if (int(port) == 10) {
                REQUIRE(config.sync_auxiliary_fan_to_second_fan.value);
                second_aux = speed;
            } else {
                REQUIRE(int(port) == 2);
                aux = speed;
            }
        } else if (line.cmd_is("G1") && line.has(E)) {
            if (config.sync_auxiliary_fan_to_second_fan.value)
                CHECK(second_aux == aux);
            targets.push_back({part, aux});
        }
    });
    return targets;
}
} // namespace

TEST_CASE("Warp cooling blends by layer duration without starting an idle fan", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.fan_min_speed.values = {0.};
    // At 1 mm/s: below 4 s, just below the 10 s midpoint to allow for
    // acceleration before integer fan-speed truncation, and beyond 16 s.
    CHECK(fan_targets(config, "G1 X2 E1\n") == FanTargets{{80, 60}});
    CHECK(fan_targets(config, "G1 X9.95 E1\n") == FanTargets{{30, 40}});
    CHECK(fan_targets(config, "G1 X20 E1\n") == FanTargets{{0, 20}});
    config.auxiliary_fan.value = false;
    CHECK(fan_targets(config, "G1 X20 E1\n") == FanTargets{{0, -1}});
}

TEST_CASE("Warp cooling follows the active material and its layer times", "[Cooling][WarpFan][Toolchange]")
{
    auto config = warp_fan_profile();
    config.filament_type.values = {"ABS", "TPU", "ASA"};
    config.slow_down_layer_time.values = {4., 4., 30.};
    config.fan_cooling_layer_time.values = {16., 16., 40.};
    const std::string input = "G1 X17 E1\n;_EXTRUDE_END\nT1\nG1 X18 E2\nT2\nG1 X19 E3\nT0\nG1 X20 E4\n";
    CHECK(fan_targets(config, input) == FanTargets{{20, 20}, {40, 60}, {80, 60}, {20, 20}});
    config.warp_long_layer_fan_limit.value = 100.;
    CHECK(fan_targets(config, input) == FanTargets{{40, 60}, {40, 60}, {80, 60}, {40, 60}});
}

TEST_CASE("Warp cooling respects initial layers and the printer's nonzero PWM floor", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    const std::string input = "G1 X20 E1\n";
    config.initial_layer_fan_speed.values = {70};
    CHECK(fan_targets(config, input, 0) == FanTargets{{70, 60}});
    config.close_fan_the_first_x_layers.values = {2};
    CHECK(fan_targets(config, input, 1) == FanTargets{{0, 0}});
    config.part_cooling_fan_min_pwm.value = 30;
    CHECK(fan_targets(config, input) == FanTargets{{30, 20}});
    config.warp_long_layer_fan_limit.value = 0.;
    CHECK(fan_targets(config, input) == FanTargets{{0, 0}});
}

TEST_CASE("Warp cooling restores full feature requests and returns to the limited fan", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.sync_auxiliary_fan_to_second_fan.value = GENERATE(false, true);
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {80};
    config.internal_bridge_fan_speed.values = {85};
    config.support_material_interface_fan_speed.values = {90};
    config.ironing_fan_speed.values = {65};
    config.arc_overhang_enabled.value = true;
    config.arc_overhang_cooling.values = {95.};
    const std::string input = "G1 X20 E1\n;_OVERHANG_FAN_START\nG1 X21 E2\n;_OVERHANG_FAN_END\n"
        ";_INTERNAL_BRIDGE_FAN_START\nG1 X22 E3\n;_INTERNAL_BRIDGE_FAN_END\n"
        ";_SUPP_INTERFACE_FAN_START\nG1 X23 E4\n;_SUPP_INTERFACE_FAN_END\n"
        ";_IRONING_FAN_START\nG1 X24 E5\n;_IRONING_FAN_END\n"
        ";_ARC_OVERHANG_FAN_START\nM106 S0\n;_FORCE_RESUME_FAN_SPEED\nG1 X25 E6\n;_ARC_OVERHANG_FAN_END\nG1 X26 E7\n";
    CHECK(fan_targets(config, input) == FanTargets{{20, 20}, {80, 60}, {85, 60}, {90, 60}, {65, 60}, {95, 60}, {20, 20}});
    // Overhang cooling below the original 40% base inherits that base.
    config.overhang_fan_speed.values = {30};
    CHECK(fan_targets(config, "G1 X20 E1\n;_OVERHANG_FAN_START\nG1 X21 E2\n;_OVERHANG_FAN_END\nG1 X22 E3\n") ==
          FanTargets{{20, 20}, {40, 60}, {20, 20}});
}

TEST_CASE("Storage box cooling changes only structural paths near an opted-in floor", "[Cooling][WarpFan][HullLine]")
{
    constexpr int floor_layer = 15, top_layers = 4;
    constexpr double height = 0.2, floor_z = floor_layer * height;
    TriangleMesh box = make_cube(24., 24., floor_z);
    for (double offset : {0., 22.}) {
        TriangleMesh wall = make_cube(2., 24., 2.);
        wall.translate(offset, 0., floor_z);
        box.merge(wall);
        wall = make_cube(20., 2., 2.);
        wall.translate(2., offset, floor_z);
        box.merge(wall);
    }
    enum class Mode { Enabled, CoolingOff, OtherStrategy };
    const auto mode = GENERATE(Mode::Enabled, Mode::CoolingOff, Mode::OtherStrategy);
    auto config = multifilament_config(1, {
        {"localized_shrinkage_strategy", mode == Mode::OtherStrategy ? "disabled" : "strength_preserving"},
        {"strength_deck_cooling", mode != Mode::CoolingOff}, {"strength_deck_density", false}, {"strength_wall_timing", false},
        {"strength_bridge_span", 0.}, {"hull_line_extra_perimeters", 0}, {"wall_loops", 2}, {"wall_generator", "classic"},
        {"layer_height", height}, {"initial_layer_print_height", height}, {"top_shell_layers", top_layers},
        {"top_shell_thickness", 0.}, {"bottom_shell_layers", 2}, {"bottom_shell_thickness", 0.},
        {"outer_wall_speed", 20.}, {"inner_wall_speed", 20.}, {"sparse_infill_density", "100%"},
        {"filament_type", "ASA"}, {"warp_long_layer_fan_limit", "100%"}, {"reduce_fan_stop_start_freq", true},
        {"fan_min_speed", "20"}, {"fan_max_speed", "25"}, {"fan_cooling_layer_time", "2"}, {"slow_down_layer_time", "1"},
        {"close_fan_the_first_x_layers", "0"}, {"initial_layer_fan_speed", "-1"}, {"full_fan_speed_layer", "0"},
        {"enable_overhang_bridge_fan", "0"}, {"fan_speedup_time", "3"}, {"fan_kickstart", "0"},
        {"part_cooling_fan_min_pwm", "0"}, {"auxiliary_fan", false}, {"gcode_flavor", "marlin2"}});
    Print print;
    Model model;
    init_print({box}, print, model, config);
    GCodeProcessorResult result;
    const auto output = gcode(print, &result);
    CHECK(output.find(";_DECK_WALL_FAN") == std::string::npos);
    CHECK(output.find(FanMover::deck_restore_marker) == std::string::npos);
    std::set<int> limited_walls, limited_solid;
    bool ordinary_top = false;
    for (const auto &move : result.moves) {
        if (move.type != EMoveType::Extrude) continue;
        const int layer = int(std::lround(move.position.z() / height));
        const bool wall = move.extrusion_role == erPerimeter || move.extrusion_role == erExternalPerimeter;
        if (move.fan_speed < 1.f) {
            if (wall)
                limited_walls.insert(layer);
            else {
                REQUIRE(move.extrusion_role == erSolidInfill);
                limited_solid.insert(layer);
            }
        } else if (layer == floor_layer && move.extrusion_role == erTopSolidInfill)
            ordinary_top = true;
    }
    REQUIRE(ordinary_top);
    std::set<int> expected_walls;
    if (mode == Mode::Enabled) {
        for (int layer = floor_layer - top_layers; layer <= floor_layer + 1; ++layer)
            expected_walls.insert(layer);
        REQUIRE_FALSE(limited_solid.empty());
    }
    CHECK(limited_walls == expected_walls);
    CHECK(std::includes(expected_walls.begin(), expected_walls.end(), limited_solid.begin(), limited_solid.end()));
}

TEST_CASE("Deck cooling suppresses only the long-layer part fan baseline inside the marked path", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.warp_long_layer_fan_limit.value = 100.;
    const std::string path = "G1 X1 E1\n;_DECK_WALL_FAN_START\nG1 X2 E2\n"
                             ";_EXTRUDE_END\nG1 F60 ;_EXTRUDE_SET_SPEED\nG1 X19 E3\n"
                             ";_DECK_WALL_FAN_END\nG1 X20 E4\n";
    // Pressure equalization can introduce an extra speed block within one path.
    CHECK(fan_targets(config, path) == FanTargets{{40, 60}, {0, 60}, {0, 60}, {40, 60}});
    config.filament_type.values = {"ABS"};
    config.part_cooling_fan_min_pwm.value = 50;
    CHECK(fan_targets(config, path) == FanTargets{{50, 60}, {0, 60}, {0, 60}, {50, 60}});
    config.filament_type.values = {"PLA"};
    CHECK(fan_targets(config, path) == FanTargets{{50, 60}, {50, 60}, {50, 60}, {50, 60}});
}

TEST_CASE("Deck cooling adapts to the active profile without a material allowlist", "[Cooling][WarpFan][HullLine]")
{
    auto config = warp_fan_profile();
    config.filament_type.values = {GENERATE("PLA", "PETG", "TPU", "PC", "PA-CF", "Other")};
    config.fan_min_speed.values = {70};
    config.fan_max_speed.values = {100};
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {100};
    config.internal_bridge_fan_speed.values = {-1};
    const std::string path = "G1 X1 E1\n;_DECK_WALL_FAN_START\nG1 X2 E2\n;_DECK_WALL_FAN_END\n"
        ";_INTERNAL_BRIDGE_FAN_START_SUPPORTED\nG1 X18 E3\n;_INTERNAL_BRIDGE_FAN_START\nG1 X20 E4\n"
        ";_INTERNAL_BRIDGE_FAN_END\nG1 X21 E5\n";
    CHECK(fan_targets(config, path) == FanTargets{{70, 60}, {56, 60}, {85, 60}, {100, 60}, {70, 60}});
    config.internal_bridge_fan_speed.values = {90};
    CHECK(fan_targets(config, path) == FanTargets{{70, 60}, {56, 60}, {90, 60}, {90, 60}, {70, 60}});
    config.fan_max_speed.values = {70};
    CHECK(fan_targets(config, path) == FanTargets{{70, 60}, {70, 60}, {90, 60}, {90, 60}, {70, 60}});
}

TEST_CASE("A tool change requires fresh bearing evidence for inherited bridge cooling", "[Cooling][WarpFan][Toolchange]")
{
    auto config = warp_fan_profile();
    config.filament_type.values = {"ASA", "PETG"};
    config.fan_min_speed.values = {0, 40};
    config.fan_max_speed.values = {25, 80};
    config.enable_overhang_bridge_fan.values = {true, true};
    config.overhang_fan_speed.values = {25, 80};
    config.internal_bridge_fan_speed.values = {-1, -1};
    const std::string tool = GENERATE("T1", ";VT1 H0", "M1020 S1 H-1 ; change extruder");
    const std::string path = ";_INTERNAL_BRIDGE_FAN_START_SUPPORTED\nG1 X20 E1\n;_EXTRUDE_END\n" + tool + "\nG1 X21 E2\n"
        ";_INTERNAL_BRIDGE_FAN_START_SUPPORTED\nG1 X41 E3\n;_INTERNAL_BRIDGE_FAN_END\nG1 X42 E4\n";
    CHECK(fan_targets(config, path, 3, true) == FanTargets{{13, 60}, {80, 60}, {60, 60}, {40, 60}});
    if (tool != "T1") {
        // Without logical tracking the original ASA profile stays active,
        // including its 20% long-layer auxiliary fan limit after the bridge.
        CHECK(fan_targets(config, path) == FanTargets{{13, 60}, {13, 60}, {13, 60}, {0, 20}});
    }
}

TEST_CASE("Logical fan boundaries require an Orca tool and nozzle pair", "[Cooling][FanMover][Toolchange]")
{
    CHECK(FanMover::logical_tool_id(";VT5 H-1") == "5");
    CHECK(FanMover::logical_tool_id("M1020 S10 H0 ; change extruder") == "10");
    for (const char *line : {";VT1", ";VT3 H", ";VT3 H0text", ";VT256 H0", ";VT-1 H0", "M1020 S2", "M1020 S1 H-"})
        CHECK(FanMover::logical_tool_id(line).empty());
}

TEST_CASE("Deck cooling leaves startup and time-based cooling requests unchanged", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.warp_long_layer_fan_limit.value = 100.;
    const auto marked = [](const std::string &move) { return ";_DECK_WALL_FAN_START\n" + move + ";_DECK_WALL_FAN_END\n"; };
    CHECK(fan_targets(config, marked("G1 X2 E1\n")) == FanTargets{{80, 60}});
    CHECK(fan_targets(config, marked("G1 X10 E1\n")) == fan_targets(config, "G1 X10 E1\n"));
    config.full_fan_speed_layer.values = {6};
    CHECK(fan_targets(config, marked("G1 X20 E1\n"), 2) == FanTargets{{20, 60}});
    config.initial_layer_fan_speed.values = {70};
    CHECK(fan_targets(config, marked("G1 X20 E1\n"), 0) == FanTargets{{70, 60}});
    config.close_fan_the_first_x_layers.values = {2};
    CHECK(fan_targets(config, marked("G1 X20 E1\n"), 1) == FanTargets{{0, 0}});
}

TEST_CASE("Adjacent deck paths do not restart the fan across plain travel", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.auxiliary_fan.value = false;
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0});
    CoolingBuffer cooling(generator);
    const bool custom = GENERATE(false, true);
    std::string path = ";_DECK_WALL_FAN_START\nG1 F60 ;_EXTRUDE_SET_SPEED\nG1 X20 E1\n"
                       ";_EXTRUDE_END\n;_DECK_WALL_FAN_END\nG1 X21 F600\n";
    if (custom)
        path += "M400\n";
    path += ";_DECK_WALL_FAN_START\nG1 F60 ;_EXTRUDE_SET_SPEED\nG1 X30 E2\n"
            ";_EXTRUDE_END\n;_DECK_WALL_FAN_END\n";
    const auto output = cooling.process_layer(std::move(path), 3, true);
    CHECK(output.find("_FAN_") == std::string::npos);
    GCodeReader reader;
    std::vector<int> speeds;
    reader.parse_buffer(output, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        float pwm = 0.f;
        if (line.cmd_is("M106") && line.has_value('S', pwm))
            speeds.emplace_back(int(std::round(pwm * 100. / 255.)));
    });
    if (custom)
        CHECK(speeds == std::vector<int>{20, 0, 20, 0, 20});
    else
        CHECK(speeds == std::vector<int>{20, 0, 20});
}

TEST_CASE("A deck path starting on an overhang does not pulse the fan off", "[Cooling][WarpFan]")
{
    auto config = warp_fan_profile();
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {80};
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0});
    CoolingBuffer cooling(generator);
    const auto output = cooling.process_layer(
        ";_DECK_WALL_FAN_START\nG1 F60 ;_EXTRUDE_SET_SPEED\n;_OVERHANG_FAN_START\nG1 X20 E1\n"
        ";_EXTRUDE_END\n;_DECK_WALL_FAN_END\n;_OVERHANG_FAN_END\n", 3, true);
    CHECK(output.find("M106 S0") == std::string::npos);
    CHECK(output.find("M106 S204") < output.find("G1 X20"));
}

TEST_CASE("Deck paths retain explicit and inherited feature cooling across mixed materials", "[Cooling][WarpFan][Toolchange]")
{
    auto config = warp_fan_profile();
    config.filament_type.values = {"ASA", "TPU", "ABS"};
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {30};
    config.internal_bridge_fan_speed.values = {85};
    config.support_material_interface_fan_speed.values = {90};
    const std::string path = ";_DECK_WALL_FAN_START\nG1 X20 E1\n;_OVERHANG_FAN_START\nG1 X21 E2\n;_OVERHANG_FAN_END\n"
                             ";_INTERNAL_BRIDGE_FAN_START\nG1 X22 E3\n;_INTERNAL_BRIDGE_FAN_END\n"
                             ";_SUPP_INTERFACE_FAN_START\nG1 X23 E4\n;_SUPP_INTERFACE_FAN_END\n"
                             "G1 X24 E5\n;_DECK_WALL_FAN_END\nG1 X25 E6\n;_EXTRUDE_END\n"
                             "T1\n;_DECK_WALL_FAN_START\nG1 X26 E7\n;_DECK_WALL_FAN_END\n"
                             "T2\n;_DECK_WALL_FAN_START\nG1 X27 E8\n;_DECK_WALL_FAN_END\nG1 X28 E9\n";
    CHECK(fan_targets(config, path) ==
          FanTargets{{0, 20}, {40, 60}, {85, 60}, {90, 60}, {0, 20}, {20, 20}, {32, 60}, {0, 20}, {20, 20}});
}

TEST_CASE("Ordinary fan restoration waits for the deck wall but a nearby feature keeps its spin-up", "[Cooling][WarpFan][FanMover]")
{
    enum class Request { Ordinary, Kickstart, Feature };
    const auto request = GENERATE(Request::Ordinary, Request::Kickstart, Request::Feature);
    const bool feature = request == Request::Feature;
    auto config = warp_fan_profile();
    config.warp_long_layer_fan_limit.value = 100.;
    config.use_relative_e_distances.value = true;
    config.fan_speedup_time.value = 3.;
    config.fan_kickstart.value = request == Request::Kickstart ? 1. : 0.;
    config.auxiliary_fan.value = false;
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {80};
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0});
    CoolingBuffer cooling(generator);
    std::string path = "G1 F60 ;_EXTRUDE_SET_SPEED\nG1 X2 E1\n;_DECK_WALL_FAN_START\n"
                       "G1 X22 E1\n;_DECK_WALL_FAN_END\nG1 X22.5 E1\n";
    if (feature)
        path += ";_OVERHANG_FAN_START\n";
    path += "G1 X23 E1\n;_EXTRUDE_END\n";
    FanMover mover(generator.writer(), float(config.fan_speedup_time.value), true, true, false, float(config.fan_kickstart.value));
    const auto output = mover.process_gcode(cooling.process_layer(std::move(path), 3, true), true);
    INFO(output);
    CHECK(output.find("_FAN_") == std::string::npos);
    GCodeReader reader;
    double restart_x = -1., extrusion = 0.;
    bool stopped = false;
    float pwm = 0.f;
    reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("M106") && line.has_value('S', pwm)) {
            if (pwm < 1.f)
                stopped = true;
            else if (stopped && restart_x < 0.) {
                restart_x = state.x();
                if (request == Request::Kickstart) CHECK(int(pwm) == 255);
            }
        }
        if (line.cmd_is("G1") && line.has(E))
            extrusion += line.e();
    });
    // At 1 mm/s the feature needs the last 2.5 mm of the wall for spin-up.
    CHECK_THAT(restart_x, Catch::Matchers::WithinAbs(feature ? 22.5 - config.fan_speedup_time.value : 22., 0.001));
    CHECK(int(pwm) == (feature ? 204 : 102));
    CHECK_THAT(extrusion, Catch::Matchers::WithinAbs(4., 0.0001));
}

TEST_CASE("Warp feature lead only advances marked requests on long ABS and ASA layers", "[Cooling][WarpFan][FanMover]")
{
    auto config = warp_fan_profile();
    config.use_relative_e_distances.value = true;
    config.fan_speedup_time.value = 3.;
    config.fan_kickstart.value = 0.;
    config.auxiliary_fan.value = false;
    config.fan_min_speed.values = config.fan_max_speed.values = {0.};
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {80};
    const auto check = [&](double expected_lead, bool marked = true) {
        GCode generator;
        generator.apply_print_config(config);
        generator.writer().set_extruders({0});
        CoolingBuffer cooling(generator);
        std::string path = "G1 F60 ;_EXTRUDE_SET_SPEED\nG1 X20 E1\n;_EXTRUDE_END\n";
        path += marked ? ";_OVERHANG_FAN_START\n" : "M106 S204\n";
        path += "G1 X21 E1\n;_OVERHANG_FAN_END\nG1 X22 E1\n";
        FanMover mover(generator.writer(), 3.f, true, true, false, float(config.fan_kickstart.value));
        const auto output = mover.process_gcode(cooling.process_layer(std::move(path), 3, true), true);
        INFO(output);
        CHECK(output.find(FanMover::feature_lead_marker) == std::string::npos);
        GCodeReader reader;
        double lead = -1., extrusion = 0.;
        float pwm = 0.;
        reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
            if (line.cmd_is("M106") && line.has_value('S', pwm) && pwm > 0.f && lead < 0.)
                lead = 20. - state.x(); // 1 mm/s before the feature at X=20
            if (line.cmd_is("G1") && line.has(E)) {
                extrusion += line.e();
                if (line.new_X(state) > 20. && line.new_X(state) <= 21.) CHECK(int(pwm) == 204);
            }
        });
        CHECK_THAT(lead, Catch::Matchers::WithinAbs(expected_lead, 0.002));
        CHECK_THAT(extrusion, Catch::Matchers::WithinAbs(3., 0.0001));
    };
    check(3.); // default: preserve configured lead
    config.warp_fan_feature_lead_time.value = 0.;
    check(0.);
    config.warp_fan_feature_lead_time.value = 0.5;
    check(0.5);
    config.fan_kickstart.value = 1.;
    check(1.);
    config.fan_kickstart.value = 0.;
    check(3., false);
    config.filament_type.values = {"TPU"};
    check(3.);
    config.filament_type.values = {"ABS"};
    check(0.5);
    config.warp_long_layer_fan_limit.value = 100.;
    check(3.);
    config.warp_long_layer_fan_limit.value = 20.;
    config.fan_cooling_layer_time.values = {40.};
    check(3.);
}

TEST_CASE("Shortened feature lead cannot start before a tool change", "[Cooling][WarpFan][FanMover][Toolchange]")
{
    const std::string selector = GENERATE("T1", ";VT1 H0", "M1020 S1 H1");
    auto config = warp_fan_profile();
    config.filament_type.values = {"TPU", "ASA"};
    config.use_relative_e_distances.value = true;
    config.fan_speedup_time.value = 3.;
    config.warp_fan_feature_lead_time.value = .5;
    config.auxiliary_fan.value = false;
    config.fan_min_speed.values = config.fan_max_speed.values = {0.};
    config.enable_overhang_bridge_fan.values = {true};
    config.overhang_fan_speed.values = {80};
    GCode generator;
    generator.apply_print_config(config);
    generator.writer().set_extruders({0, 1});
    CoolingBuffer cooling(generator, true);
    const auto cooled = cooling.process_layer(
        "G1 F60 ;_EXTRUDE_SET_SPEED\nG1 X20 E1\n;_EXTRUDE_END\n" + selector + "\nG1 X20.25 E1\n"
        ";_OVERHANG_FAN_START\nG1 X21 E1\n;_OVERHANG_FAN_END\nG1 X22 E1\n", 3, true);
    REQUIRE(cooled.find(FanMover::feature_lead_marker) != std::string::npos);
    FanMover mover(generator.writer(), 3.f, true, true, false, 0.f, true);
    const auto output = mover.process_gcode(cooled, true);
    INFO(output);
    CHECK(output.find(FanMover::feature_lead_marker) == std::string::npos);
    const auto feature = output.find("M106 S204");
    REQUIRE(feature != std::string::npos);
    CHECK(output.find(selector + "\n") < feature);
    CHECK(feature < output.find("G1 X20.25"));
}

TEST_CASE("Fan look-ahead and kickstarts stay on their side of tool changes", "[Cooling][FanMover][Toolchange]")
{
    GCodeWriter writer;
    PrintConfig config;
    writer.apply_print_config(config);
    SECTION("Identical incoming fan commands survive the tool boundary") {
        FanMover mover(writer, 3.f, false, true, false, 0.f);
        const std::string output = mover.process_gcode(
            "M106 S102\nG1 X10 F600\nT1 S1 L0 D0\nM106 S102\nG1 X20 F600\n", true);
        const auto tool = output.find("T1 S1 L0 D0\n");
        REQUIRE(tool != std::string::npos);
        CHECK(output.find("M106 S102") < tool);
        const auto incoming = output.find("M106 S102", tool);
        REQUIRE(incoming != std::string::npos);
        CHECK(incoming < output.find("G1 X20"));
    }
    SECTION("An unfinished kickstart restores the outgoing fan before selection") {
        FanMover mover(writer, 0.f, false, true, false, 1.f);
        const std::string output = mover.process_gcode("M106 S51\nT1\nM106 S0\nG1 X10 F600\n", true);
        const auto tool = output.find("T1\n");
        REQUIRE(tool != std::string::npos);
        const auto outgoing = output.rfind("M106", tool);
        REQUIRE(outgoing != std::string::npos);
        CHECK(output.compare(outgoing, 8, "M106 S51") == 0);
        CHECK(output.find("M106 S0", tool) < output.find("G1 X10"));
    }
    SECTION("Unknown incoming fan state never kickstarts a fan-off command") {
        FanMover mover(writer, 3.f, false, true, false, 1.f);
        const std::string output = mover.process_gcode("T1\nM106 S0\nG1 X10 F600\n", true);
        CHECK(output.find("M106 S255") == std::string::npos);
        const auto tool = output.find("T1\n");
        REQUIRE(tool != std::string::npos);
        CHECK(output.find("M106 S0", tool) < output.find("G1 X10"));
    }
}

TEST_CASE("Bridge temperature is independent of arcs and restores normal extrusion", "[Cooling][FeatureTemperature]")
{
    const bool fast = GENERATE(false, true);
    const std::string output = slice({TestMesh::bridge}, {
        {"filament_fast_temperature_changes", fast},
        {"filament_bridge_temperature", 201},
        {"filament_arc_temperature", 202},
        {"nozzle_temperature", 215},
        {"arc_overhang_enabled", false}
    });
    const auto target = output.find("M104 S201");
    CHECK((target != std::string::npos) == fast);
    CHECK(output.find("M104 S202") == std::string::npos);
    if (fast)
        CHECK(output.find("M104 S215", target) != std::string::npos);
}

TEST_CASE("Arc fill uses its own temperature rather than the straight bridge target", "[Cooling][FeatureTemperature]")
{
    const std::string output = slice({TestMesh::bridge}, {
        {"filament_fast_temperature_changes", true},
        {"filament_bridge_temperature", 201},
        {"filament_arc_temperature", 202},
        {"nozzle_temperature", 215},
        {"arc_overhang_enabled", true},
        {"arc_overhang_bridges", true},
        {"arc_overhang_bridge_distance", 0.}
    });
    const auto target = output.find("M104 S202");
    REQUIRE(target != std::string::npos);
    CHECK(output.find("M104 S215", target) != std::string::npos);
}

TEST_CASE("Calibration ignores feature temperature overrides", "[Cooling][FeatureTemperature]")
{
    Print print;
    init_and_process_print({TestMesh::bridge}, print, {
        {"filament_fast_temperature_changes", true},
        {"filament_bridge_temperature", 201},
        {"filament_arc_temperature", 202},
        {"filament_overhang_temperature", 203},
        {"arc_overhang_enabled", false}
    });
    print.calib_mode() = CalibMode::Calib_Temp_Tower;
    const auto output = gcode(print);
    CHECK(output.find("M104 S201") == std::string::npos);
    CHECK(output.find("M104 S202") == std::string::npos);
    CHECK(output.find("M104 S203") == std::string::npos);
}

TEST_CASE("Steep wall temperature does not require overhang fan or speed controls", "[Cooling][FeatureTemperature]")
{
    const std::string output = slice({TestMesh::overhang}, {
        {"filament_fast_temperature_changes", true},
        {"filament_overhang_temperature", 203},
        {"nozzle_temperature", 215},
        {"enable_overhang_speed", false},
        {"enable_overhang_bridge_fan", false},
        {"arc_overhang_enabled", false}
    });
    const auto target = output.find("M104 S203");
    REQUIRE(target != std::string::npos);
    CHECK(output.find("M104 S215", target) != std::string::npos);
}

// The fan is held off for the first close_fan_the_first_x_layers layers, so an explicit
// fan-off command is emitted.
TEST_CASE("Fan is held off for the initial layers", "[Cooling]")
{
    const std::string gcode = slice({ cube(20) }, {
        { "cooling",                      true },
        { "close_fan_the_first_x_layers", 5 },
    });
    CHECK(gcode.find("M106 S0") != std::string::npos);
}

// The cooling pass resolves and strips its internal speed placeholders; none leak into
// the final G-code.
TEST_CASE("Cooling consumes its internal speed markers", "[Cooling]")
{
    const std::string gcode = slice({ cube(20) }, { { "layer_height", 0.2 } });
    CHECK(gcode.find(";_EXTRUDE_SET_SPEED") == std::string::npos);
}

TEST_CASE("Hull-line mitigation limits abrupt layer-time reductions", "[Cooling][HullLine]")
{
    CHECK_THAT(CoolingBuffer::hull_line_target_time(40.f, 20.f, 25.f),
               Catch::Matchers::WithinAbs(32.f, EPSILON));
    CHECK_THAT(CoolingBuffer::hull_line_target_time(40.f, 35.f, 25.f),
               Catch::Matchers::WithinAbs(35.f, EPSILON));
    CHECK_THAT(CoolingBuffer::hull_line_target_time(0.f, 20.f, 25.f),
               Catch::Matchers::WithinAbs(20.f, EPSILON));
}

// A raft prints support interface while the fan is held off, which ignores the interface fan.
TEST_CASE("Cooling consumes the support interface fan markers while the fan is held off", "[Cooling][Regression]")
{
    const std::string gcode = slice({ cube(20) }, {
        { "layer_height",                        0.2 },
        { "enable_support",                      true },
        { "raft_layers",                         3 },
        { "support_material_interface_fan_speed", 50 },
        { "cooling",                             true },
        { "close_fan_the_first_x_layers",        5 },
    });
    REQUIRE(gcode.find(GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false) + ExtrusionEntity::role_to_string(erSupportMaterialInterface)) !=
            std::string::npos);
    CHECK(gcode.find(";_SUPP_INTERFACE_FAN") == std::string::npos);
}

TEST_CASE("Arc fitting remains active with overhang fan control", "[Cooling][Regression]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "enable_arc_fitting",             "enabled" },
        { "enable_overhang_bridge_fan",     true },
        { "enable_overhang_speed",          true },
        { "initial_layer_print_height",     0.2 },
        { "layer_height",                   0.2 },
        { "slow_down_for_layer_cooling",    false },
    });
    config.set_key_value("fan_max_speed", new ConfigOptionFloats{20.0});
    config.set_key_value("fan_min_speed", new ConfigOptionFloats{20.0});
    config.set_key_value("overhang_fan_speed", new ConfigOptionInts{100});
    config.set_key_value("overhang_fan_threshold", new ConfigOptionEnumsGeneric{Overhang_threshold_2_4});
    config.set_key_value("layer_change_gcode", new ConfigOptionString{";TEST_LAYER=[layer_num]"});

    const auto has_arc_after_first_layer = [](const std::string &gcode) {
        std::istringstream input(gcode);
        std::string line;
        size_t layers_seen = 0;
        while (std::getline(input, line)) {
            if (line.rfind(";TEST_LAYER=", 0) == 0)
                ++layers_seen;
            else if (layers_seen > 1 && (line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0))
                return true;
        }
        return false;
    };
    const auto has_arc_with_overhang_fan = [](const std::string &gcode) {
        std::istringstream input(gcode);
        std::string line;
        bool overhang_fan_active = false;
        bool outer_wall = false;
        while (std::getline(input, line)) {
            if (line.rfind("M106 S255", 0) == 0)
                overhang_fan_active = true;
            else if (line.rfind("M106 S0", 0) == 0 || line.rfind("M107", 0) == 0)
                overhang_fan_active = false;
            else if (line.rfind(";TYPE:", 0) == 0)
                outer_wall = line == ";TYPE:Outer wall";
            else if (overhang_fan_active && outer_wall && (line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0))
                return true;
        }
        return false;
    };

    const std::string with_overhang_speed = slice({ make_cylinder(25.0, 10.0, 2.0 * PI / 72.0) }, config);
    CHECK(has_arc_after_first_layer(with_overhang_speed));

    config.set_deserialize_strict({ { "enable_overhang_speed", false } });
    const std::string without_overhang_speed = slice({ make_cylinder(25.0, 10.0, 2.0 * PI / 72.0) }, config);
    CHECK(has_arc_after_first_layer(without_overhang_speed));

    const std::string uniform_overhang_gcode = slice({ make_sphere(50.0, 2.0 * PI / 72.0) }, config);
    CHECK(has_arc_with_overhang_fan(uniform_overhang_gcode));
}

// The fan stays on along the whole wall here, so it is no reason to print the wall in separate moves instead of arcs.
TEST_CASE("An overhanging wall that ends on a support keeps its arcs", "[Cooling][Regression]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "enable_arc_fitting",          "enabled" },
        { "enable_overhang_bridge_fan",  true },
        { "enable_overhang_speed",       false },
        { "initial_layer_print_height",  0.2 },
        { "layer_height",                0.2 },
        { "outer_wall_line_width",       0.42 },
        { "overhang_fan_threshold",      "25%" },
        { "seam_gap",                    "0.3" },
        { "seam_position",               "back" },
        { "slow_down_for_layer_cooling", false },
        { "sparse_infill_density",       "0%" },
        { "wall_direction",              "ccw" },
        { "wall_generator",              "classic" },
        { "wall_loops",                  1 },
    });

    // A disc that overhangs the disc below it by most of a line width all around. Only a nub at the back, where the
    // seam is, supports it. The tab on the right has nothing below it, so the wall after it is a path of its own, from
    // the tab to the nub.
    TriangleMesh discs = make_cylinder(10., 1., 2. * PI / 72.);
    TriangleMesh nub   = make_cube(1.5, 5.35, 1.);
    nub.translate(-0.75f, 5.f, 0.f);
    discs.merge(nub);
    TriangleMesh upper = make_cylinder(10.35, 1., 2. * PI / 72.);
    TriangleMesh tab = make_cube(5., 3., 1.);
    tab.translate(8.f, -3.f, 0.f);
    upper.merge(tab);
    upper.translate(0.f, 0.f, 1.f);
    discs.merge(upper);

    std::istringstream input(slice({ discs }, config));
    std::string        line;
    while (std::getline(input, line) && line.rfind(";TYPE:Overhang wall", 0) != 0) {}
    while (std::getline(input, line) && line.rfind(";TYPE:Outer wall", 0) != 0) {}
    REQUIRE(input);
    size_t arcs = 0, lines = 0;
    while (std::getline(input, line) && line.rfind(";TYPE:", 0) != 0 && line.rfind(";LAYER_CHANGE", 0) != 0) {
        const bool extrudes = line.find(" X") != std::string::npos && line.find(" E") != std::string::npos;
        if (extrudes && line.rfind("G1 ", 0) == 0)
            ++lines;
        else if (extrudes && (line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0))
            ++arcs;
    }
    CAPTURE(lines);
    CHECK(arcs > 0);
}

TEST_CASE("Overhang fan transitions do not depend on overhang speed", "[Cooling][Regression]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "bridge_speed",                   2.0 },
        { "enable_arc_fitting",             "disabled" },
        { "enable_overhang_bridge_fan",     true },
        { "enable_overhang_speed",          false },
        { "initial_layer_print_height",     0.3 },
        { "inner_wall_speed",              30.0 },
        { "layer_height",                   0.3 },
        { "outer_wall_speed",              30.0 },
        { "overhang_1_4_speed",            "30" },
        { "overhang_2_4_speed",            "29" },
        { "overhang_3_4_speed",             "6" },
        { "overhang_4_4_speed",             "3" },
        { "slow_down_for_layer_cooling",    false },
        { "slowdown_for_curled_perimeters", false },
    });
    config.set_key_value("fan_max_speed", new ConfigOptionFloats{20.0});
    config.set_key_value("fan_min_speed", new ConfigOptionFloats{20.0});
    config.set_key_value("overhang_fan_speed", new ConfigOptionInts{100});
    config.set_key_value("overhang_fan_threshold", new ConfigOptionEnumsGeneric{Overhang_threshold_2_4});
    config.set_key_value("layer_change_gcode", new ConfigOptionString{";TEST_LAYER_Z=[layer_z]"});

    const auto fan_commands = [](const std::string &gcode) {
        std::vector<std::pair<std::string, std::string>> commands;
        std::istringstream input(gcode);
        std::string layer;
        std::string line;
        while (std::getline(input, line)) {
            if (line.rfind(";TEST_LAYER_Z=", 0) == 0)
                layer = line;
            else if (!layer.empty() && (line.rfind("M106", 0) == 0 || line.rfind("M107", 0) == 0))
                commands.emplace_back(layer, line);
        }
        return commands;
    };
    const auto feedrates = [](const std::string &gcode) {
        std::vector<std::string> values;
        std::istringstream input(gcode);
        std::string word;
        while (input >> word)
            if (!word.empty() && word.front() == 'F')
                values.push_back(word);
        return values;
    };

    constexpr double sphere_radius = 50.0; // 100 mm diameter.
    const std::string without_speed_gcode = slice({make_sphere(sphere_radius, PI / 24.0)}, config);
    config.set_deserialize_strict({{"enable_overhang_speed", true}});
    const std::string with_speed_gcode = slice({make_sphere(sphere_radius, PI / 24.0)}, config);

    const auto without_speed_fan = fan_commands(without_speed_gcode);
    const auto with_speed_fan = fan_commands(with_speed_gcode);
    const auto without_speed_feedrates = feedrates(without_speed_gcode);
    const auto with_speed_feedrates = feedrates(with_speed_gcode);

    REQUIRE_FALSE(without_speed_fan.empty());
    REQUIRE(std::any_of(without_speed_fan.begin(), without_speed_fan.end(),
                        [](const auto &command) { return command.second.find("S255") != std::string::npos; }));
    REQUIRE(with_speed_feedrates != without_speed_feedrates);
    CHECK(with_speed_fan == without_speed_fan);
}

// The part cooling fan speed, in percent, at each of `positions` along the front outer wall of `mesh` on the layer at
// `print_z`. Positions are in mm from the left side of the mesh. Not found is -1.
static std::vector<float> front_wall_fan(const TriangleMesh &mesh, const DynamicPrintConfig &config, double print_z,
                                         const std::vector<double> &positions)
{
    Print print;
    Model model;
    init_print({ mesh }, print, model, config);
    GCodeProcessorResult result;
    gcode(print, &result);

    struct Span
    {
        Vec2d from;
        Vec2d to;
        float fan;
    };
    std::vector<Span> spans;
    Vec2d             min_corner = Vec2d::Constant(std::numeric_limits<double>::max());
    for (size_t i = 1; i < result.moves.size(); ++i) {
        const GCodeProcessorResult::MoveVertex &move = result.moves[i];
        if (move.type != EMoveType::Extrude || move.extrusion_role != erExternalPerimeter ||
            std::abs(move.position.z() - print_z) > 0.01)
            continue;
        spans.push_back({ result.moves[i - 1].position.head<2>().cast<double>(), move.position.head<2>().cast<double>(),
                          move.fan_speed });
        min_corner = min_corner.cwiseMin(spans.back().to);
    }

    const double       left = min_corner.x() - 0.5 * config.get_abs_value("outer_wall_line_width");
    std::vector<float> fan(positions.size(), -1.f);
    for (const Span &span : spans) {
        if (std::max(span.from.y(), span.to.y()) > min_corner.y() + 0.01)
            continue;
        const auto [from, to] = std::minmax({ span.from.x() - left, span.to.x() - left });
        for (size_t i = 0; i < positions.size(); ++i)
            if (positions[i] > from && positions[i] < to)
                fan[i] = span.fan;
    }
    return fan;
}

// The fan of a stretch of wall depends on that stretch alone, not on the one printed after it.
TEST_CASE("The overhang fan cools an overhang whichever way its wall is printed", "[Cooling][Regression]")
{
    constexpr float normal_fan   = 20.f;
    constexpr float overhang_fan = 100.f;
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "bottom_shell_layers",            0 },
        { "close_fan_the_first_x_layers",   0 },
        { "enable_arc_fitting",             "disabled" },
        { "enable_overhang_bridge_fan",     true },
        { "enable_overhang_speed",          true },
        { "fan_max_speed",                  normal_fan },
        { "fan_min_speed",                  normal_fan },
        { "full_fan_speed_layer",           0 },
        { "initial_layer_print_height",     0.2 },
        { "layer_height",                   0.2 },
        { "outer_wall_line_width",          0.4 },
        { "overhang_fan_speed",             int(overhang_fan) },
        { "overhang_fan_threshold",         "25%" },
        { "reduce_fan_stop_start_freq",     true },
        { "seam_position",                  "back" },
        { "slow_down_for_layer_cooling",    false },
        { "slowdown_for_curled_perimeters", false },
        { "sparse_infill_density",          "0%" },
        { "top_shell_layers",               0 },
        { "wall_generator",                 "classic" },
        { "wall_loops",                     1 },
    });

    // A block 16mm wide whose front face is set back by half the wall's width from x = 5.5 to 9mm, up to z = 1mm. The
    // front wall of the layer above overhangs there.
    TriangleMesh block = make_cube(16., 7.8, 1.);
    block.translate(0.f, 0.2f, 0.f);
    block.merge(make_cube(5.5, 1., 1.));
    TriangleMesh right = make_cube(7., 1., 1.);
    right.translate(9.f, 0.f, 0.f);
    block.merge(right);
    TriangleMesh top = make_cube(16., 8., 1.);
    top.translate(0.f, 0.f, 1.f);
    block.merge(top);

    // Clear of the cuts in the wall, which lie 1.95mm apart from its end at 0.2mm.
    std::vector<double> positions;
    for (int i = 1; i < 32; ++i)
        positions.push_back(0.5 * i + 0.25);
    config.set_deserialize_strict({ { "wall_direction", "ccw" } });
    const std::vector<float> ccw = front_wall_fan(block, config, 1.2, positions);
    config.set_deserialize_strict({ { "wall_direction", "cw" } });
    const std::vector<float> cw = front_wall_fan(block, config, 1.2, positions);

    CHECK(ccw == cw);
    for (size_t i = 0; i < positions.size(); ++i) {
        // Between the overhang and the ends of the wall, the fan may switch anywhere.
        const bool overhang  = positions[i] > 5.5 && positions[i] < 9.;
        const bool supported = positions[i] < 2. || positions[i] > 14.;
        if (!overhang && !supported)
            continue;
        CAPTURE(positions[i]);
        CHECK_THAT(ccw[i], Catch::Matchers::WithinAbs(overhang ? overhang_fan : normal_fan, 0.5));
        CHECK_THAT(cw[i], Catch::Matchers::WithinAbs(overhang ? overhang_fan : normal_fan, 0.5));
    }
}

// Speeds of the extruding moves, in mm/s, in print order.
static std::vector<double> extrusion_speeds(const std::string &gcode, const DynamicPrintConfig &config)
{
    std::vector<double> speeds;
    GCodeReader parser;
    parser.apply_config(config);
    parser.parse_buffer(gcode, [&speeds](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (line.extruding(self) && line.dist_XY(self) > 0.)
            speeds.push_back(line.new_F(self) / MM_PER_MIN);
    });
    return speeds;
}

// A line that only sets the feed rate takes no time, however the extrusion distances are written.
TEST_CASE("Layer cooling slowdown does not depend on relative extrusion distances", "[Cooling][Regression]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        // High enough that the defaults print at their own speeds.
        { "filament_max_volumetric_speed", 100 },
        { "initial_layer_print_height",    0.3 },
        { "layer_height",                  0.3 },
        { "slow_down_for_layer_cooling",   true },
        // Longer than the cube's layers take, so they are slowed down.
        { "slow_down_layer_time",          10 },
        { "slow_down_min_speed",           1 },
    });
    config.set_deserialize_strict({ { "use_relative_e_distances", false } });
    const std::vector<double> absolute = extrusion_speeds(slice({ cube(20) }, config), config);
    config.set_deserialize_strict({ { "use_relative_e_distances", true } });
    const std::vector<double> relative = extrusion_speeds(slice({ cube(20) }, config), config);

    REQUIRE(relative.size() == absolute.size());
    double largest_difference = 0.;
    for (size_t i = 0; i < relative.size(); ++i)
        largest_difference = std::max(largest_difference, std::abs(relative[i] - absolute[i]));
    // Feed rates are written in whole mm/min.
    CHECK_THAT(largest_difference, Catch::Matchers::WithinAbs(0., 1. / MM_PER_MIN));
}

// Per layer: its time as the G-code preview estimates it, with acceleration, and the part cooling fan speed of its first
// extrusion, in percent.
struct EstimatedLayer
{
    double time = 0.;
    float  fan  = -1.f;
};

static std::vector<EstimatedLayer> estimated_layers(const TriangleMesh &mesh, const DynamicPrintConfig &config,
                                                    std::string *gcode_text = nullptr)
{
    Print print;
    Model model;
    init_print({ mesh }, print, model, config);
    GCodeProcessorResult result;
    std::string text = gcode(print, &result);
    if (gcode_text)
        *gcode_text = std::move(text);
    std::vector<EstimatedLayer> layers;
    for (const GCodeProcessorResult::MoveVertex &move : result.moves) {
        if (move.layer_id >= layers.size())
            layers.resize(move.layer_id + 1);
        EstimatedLayer &layer = layers[move.layer_id];
        layer.time += move.time[static_cast<size_t>(PrintEstimatedStatistics::ETimeMode::Normal)];
        if (layer.fan < 0.f && move.type == EMoveType::Extrude)
            layer.fan = move.fan_speed;
    }
    return layers;
}

// Print speeds that a low acceleration never reaches on a small part, so its layers take several times their time at the feed rates.
static DynamicPrintConfig slowly_accelerating_config()
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "filament_max_volumetric_speed",      100 },
        { "initial_layer_print_height",         0.3 },
        { "inner_wall_speed",                   200 },
        { "internal_solid_infill_speed",        200 },
        { "layer_height",                       0.3 },
        { "machine_max_acceleration_extruding", "300,300" },
        { "outer_wall_speed",                   200 },
        { "sparse_infill_speed",                200 },
        { "top_surface_speed",                  200 },
    });
    return config;
}

TEST_CASE("Layer cooling slowdown reaches the minimum layer time with acceleration", "[Cooling]")
{
    // A little longer than most layers of the cube take, so they slow down just a little and still accelerate a lot.
    constexpr double minimum_layer_time = 8.;
    DynamicPrintConfig config = slowly_accelerating_config();
    config.set_deserialize_strict({
        { "slow_down_for_layer_cooling", false },
        { "slow_down_layer_time",        minimum_layer_time },
        { "slow_down_min_speed",         1 },
    });
    const std::vector<EstimatedLayer> unslowed = estimated_layers(cube(10), config);
    config.set_deserialize_strict({ { "slow_down_for_layer_cooling", true } });
    const std::vector<EstimatedLayer> slowed = estimated_layers(cube(10), config);
    REQUIRE(slowed.size() == unslowed.size());

    // Layer 0 holds the start G-code, and the last layer the end G-code.
    const size_t quick = std::count_if(unslowed.begin() + 1, unslowed.end() - 1,
                                       [](const EstimatedLayer &layer) { return layer.time < minimum_layer_time; });
    REQUIRE(quick > 10);
    for (size_t i = 1; i + 1 < slowed.size(); ++i) {
        if (unslowed[i].time < minimum_layer_time) {
            CHECK(slowed[i].time > 0.99 * minimum_layer_time);
            CHECK(slowed[i].time < 1.03 * minimum_layer_time);
        } else
            CHECK_THAT(slowed[i].time, Catch::Matchers::WithinRel(unslowed[i].time, 0.001));
    }
}

TEST_CASE("Fan speed follows the layer time with acceleration", "[Cooling]")
{
    constexpr double full_fan_time    = 2.;
    constexpr double minimum_fan_time = 100.;
    constexpr double full_fan         = 100.;
    constexpr double minimum_fan      = 20.;
    DynamicPrintConfig config = slowly_accelerating_config();
    config.set_deserialize_strict({
        { "close_fan_the_first_x_layers", 0 },
        { "fan_cooling_layer_time",       minimum_fan_time },
        { "fan_max_speed",                full_fan },
        { "fan_min_speed",                minimum_fan },
        { "full_fan_speed_layer",         0 },
        // A pause before the first extrusion of each layer, which counts as in the Preview.
        { "layer_change_gcode",           "G4 S3" },
        { "slow_down_for_layer_cooling",  false },
        { "slow_down_layer_time",         full_fan_time },
        { "hull_line_mitigation",         GENERATE(false, true) },
        { "hull_line_max_layer_time_variation", 5 },
    });
    // The low acceleration is the machine limit, or the one the start G-code sets when the layers set none of their own.
    if (GENERATE(false, true))
        config.set_deserialize_strict({
            { "default_acceleration",               0 },
            { "machine_max_acceleration_extruding", "20000,20000" },
            { "machine_start_gcode",                "G90\n  M204 S300 ; indented\nG92 E0" },
        });
    const std::vector<EstimatedLayer> layers = estimated_layers(cube(20), config);
    REQUIRE(layers.size() > 4);
    for (size_t i = 1; i + 1 < layers.size(); ++i) {
        REQUIRE(layers[i].time > full_fan_time);
        REQUIRE(layers[i].time < minimum_fan_time);
        const double t = (layers[i].time - full_fan_time) / (minimum_fan_time - full_fan_time);
        // The cooling rounds the speed down to a whole percent, and M106 takes it in 1/255 steps.
        CHECK_THAT(layers[i].fan, Catch::Matchers::WithinAbs(t * minimum_fan + (1. - t) * full_fan, 1.5));
    }
}

// The speeds of the outer wall extrusions, in mm/s.
static std::vector<double> outer_wall_speeds(const std::string &gcode, const DynamicPrintConfig &config)
{
    std::vector<double> speeds;
    bool outer_wall = false;
    GCodeReader parser;
    parser.apply_config(config);
    parser.parse_buffer(gcode, [&speeds, &outer_wall](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.rfind("TYPE:", 0) == 0)
            outer_wall = comment == "TYPE:Outer wall";
        if (outer_wall && line.extruding(self) && line.dist_XY(self) > 0.)
            speeds.push_back(line.new_F(self) / MM_PER_MIN);
    });
    return speeds;
}

TEST_CASE("Layer cooling slowdown keeps outer walls out of the resonance avoidance range", "[Cooling]")
{
    constexpr double min_speed = 40.;
    constexpr double max_speed = 90.;
    // With inner walls and infill to slow down instead, the outer walls stay at the top of the range. A lone outer
    // wall cannot pass its time on, so it drops to the bottom; its layers are quick, hence the shorter layer time.
    const bool   lone_wall          = GENERATE(false, true);
    const double held_speed         = lone_wall ? min_speed : max_speed;
    const double minimum_layer_time = lone_wall ? 2. : 10.;
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "bottom_shell_layers",           lone_wall ? 0 : 3 },
        { "dont_slow_down_outer_wall",     false },
        { "enable_arc_fitting",            "disabled" },
        { "enable_overhang_speed",         false },
        { "filament_max_volumetric_speed", 100 },
        { "initial_layer_print_height",    0.3 },
        // Below the range, so resonance avoidance leaves it alone.
        { "initial_layer_speed",           30 },
        { "layer_height",                  0.3 },
        { "max_resonance_avoidance_speed", max_speed },
        { "min_resonance_avoidance_speed", min_speed },
        { "outer_wall_speed",              200 },
        { "slow_down_for_layer_cooling",   true },
        { "slow_down_layer_time",          minimum_layer_time },
        { "slow_down_layers",              0 },
        { "slow_down_min_speed",           10 },
        { "sparse_infill_density",         lone_wall ? "0%" : "15%" },
        { "top_shell_layers",              lone_wall ? 0 : 3 },
        { "wall_loops",                    lone_wall ? 1 : 3 },
    });

    // A cone's layers shrink upwards, so the slowdown deepens through the range.
    std::string without_gcode;
    std::string with_gcode;
    config.set_deserialize_strict({ { "resonance_avoidance", false } });
    const std::vector<EstimatedLayer> without = estimated_layers(make_cone(15., 15.), config, &without_gcode);
    config.set_deserialize_strict({ { "resonance_avoidance", true } });
    const std::vector<EstimatedLayer> with = estimated_layers(make_cone(15., 15.), config, &with_gcode);

    std::vector<double> without_in_range;
    std::vector<double> with_in_range;
    bool                held = false;
    for (double speed : outer_wall_speeds(without_gcode, config))
        if (speed > min_speed + 0.5 && speed < max_speed - 0.5)
            without_in_range.push_back(speed);
    for (double speed : outer_wall_speeds(with_gcode, config)) {
        if (speed > min_speed + 0.5 && speed < max_speed - 0.5)
            with_in_range.push_back(speed);
        held |= std::abs(speed - held_speed) < 0.1;
    }
    REQUIRE_FALSE(without_in_range.empty());
    CHECK(with_in_range.empty());
    CHECK(held);

    // No layer gets shorter than the slowdown made it without resonance avoidance, within the slowdown's tolerance.
    REQUIRE(with.size() == without.size());
    for (size_t i = 0; i < with.size(); ++i)
        CHECK(with[i].time > 0.99 * std::min(without[i].time, minimum_layer_time));
}

TEST_CASE("Hull-line smoothing preserves outer-wall resonance avoidance", "[Cooling][HullLine][Regression]")
{
    const bool switch_filament = GENERATE(false, true);
    const auto run = [switch_filament](bool hull_smoothing, bool resonance_avoidance) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({
            { "use_relative_e_distances", true },
            { "slow_down_for_layer_cooling", false },
            { "slow_down_min_speed", 10 },
            { "dont_slow_down_outer_wall", false },
            { "hull_line_max_layer_time_variation", 25 },
            { "resonance_avoidance", resonance_avoidance },
            { "min_resonance_avoidance_speed", 40 },
            { "max_resonance_avoidance_speed", 90 },
        });
        PrintConfig print_config;
        print_config.apply(config, true);
        // An unused filament must not serialize cooling. An active second filament
        // must be able to smooth against a layer printed by the first one.
        if (switch_filament)
            print_config.hull_line_mitigation.values = {false, hull_smoothing};
        else
            print_config.hull_line_mitigation.values = {hull_smoothing, true};
        GCode generator;
        generator.apply_print_config(print_config);
        generator.writer().set_extruders(switch_filament ? std::vector<unsigned>{0, 1} : std::vector<unsigned>{0});
        CoolingBuffer cooling(generator);
        CHECK(cooling.requires_ordered_slowdown() == hull_smoothing);
        // 150 mm at 100 mm/s seeds a 1.5 s layer. The next 60 mm
        // layer must take at least 1.2 s with 25% hull smoothing: 50 mm/s.
        cooling.process_layer(";TYPE:Outer wall\nG1 F6000 ;_EXTRUDE_SET_SPEED ;_EXTERNAL_PERIMETER\n"
                              "G1 X150 E1\n;_EXTRUDE_END\n", 1, true);
        const std::string output = cooling.process_layer(
            std::string(switch_filament ? "T1\n" : "") + ";TYPE:Outer wall\nG1 F12000 ;_EXTRUDE_SET_SPEED ;_EXTERNAL_PERIMETER\n"
            "G1 X210 E1\n;_EXTRUDE_END\n", 2, true);
        return outer_wall_speeds(output, config);
    };
    const auto unchanged = run(false, false);
    const auto smoothed = run(true, false);
    const auto protected_speeds = run(true, true);
    REQUIRE(unchanged.size() == 1);
    REQUIRE(smoothed.size() == 1);
    REQUIRE(protected_speeds.size() == 1);
    CHECK_THAT(unchanged.front(), Catch::Matchers::WithinAbs(200., 1. / MM_PER_MIN));
    CHECK_THAT(smoothed.front(), Catch::Matchers::WithinAbs(50., 1. / MM_PER_MIN));
    CHECK_THAT(protected_speeds.front(), Catch::Matchers::WithinAbs(90., 1. / MM_PER_MIN));
}

// Some printers, such as the P3C, have a second auxiliary fan (P10) that has to run with the auxiliary fan (P2).
// sync_auxiliary_fan_to_second_fan gives it the auxiliary fan's speed.
TEST_CASE("The second auxiliary fan follows the auxiliary fan when synchronised", "[Cooling]")
{
    const bool sync = GENERATE(false, true);
    CAPTURE(sync);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "auxiliary_fan", 1 },
        { "additional_cooling_fan_speed", "70" },
        { "sync_auxiliary_fan_to_second_fan", sync },
    });
    std::istringstream gcode(slice({ cube(10) }, config));
    std::vector<std::string> auxiliary, second;
    for (std::string line; std::getline(gcode, line);) {
        if (line.rfind("M106 P2 S", 0) == 0)
            auxiliary.push_back(line.substr(8, line.find_first_of(" ;", 9) - 8));
        else if (line.rfind("M106 P10 S", 0) == 0)
            second.push_back(line.substr(9, line.find_first_of(" ;", 10) - 9));
    }
    REQUIRE_FALSE(auxiliary.empty());
    if (sync)
        CHECK(second == auxiliary);
    else
        CHECK(second.empty());
}
