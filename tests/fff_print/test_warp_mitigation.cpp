#include <catch2/catch_test_macros.hpp>
#include "libslic3r/Format/ProjectStrategy.hpp"
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "test_helpers.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/BrimEarsPoint.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/CoolingAssistant.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ThermalCurl.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/WarpMitigation.hpp"
#include "libslic3r/Format/bbs_3mf.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/Semver.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r/libslic3r.h"
#include "test_utils.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
#include <tbb/global_control.h>

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {
DynamicPrintConfig balanced_fill_config()
{
    return Test::multifilament_config(1, {
        {"filament_type", "ABS"}, {"chamber_temperature", "45"}, {"warp_ambient_temperature", "20"},
        {"automatic_warp_mitigation", "1"}, {"warp_balance_solid_infill", "0"},
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"}, {"wall_loops", "2"},
        {"wall_generator", "classic"}, {"internal_solid_infill_pattern", "monotonic"},
        {"internal_solid_infill_line_width", "0.45"}, {"solid_infill_direction", "45"},
        {"solid_infill_rotate_template", ""}, {"gap_fill_target", "nowhere"},
        {"top_shell_layers", "1"}, {"bottom_shell_layers", "3"},
        {"top_shell_thickness", "0"}, {"bottom_shell_thickness", "0"}});
}

std::vector<Points> filled_paths(const Print &print)
{
    std::vector<Points> paths;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const Polyline &line : region->fills.as_polylines())
                paths.push_back(line.points);
    return paths;
}
}

TEST_CASE("Balanced buried rasters shorten the longest road while preserving skins and crossed solid coverage", "[WarpMitigation][BalancedFill]")
{
    const auto material = GENERATE("ABS", "ASA", "PETG", "PLA", "HIPS", "PC", "PA6", "TPU", "ABS-CF", "Other");
    const auto pattern = GENERATE("monotonic", "rectilinear");
    CAPTURE(material, pattern);
    auto config = balanced_fill_config();
    config.set_deserialize_strict({{"filament_type", material}, {"internal_solid_infill_pattern", pattern}});
    // The default 45-degree family runs along the 100 mm side. The X/Y
    // family's longest chord should be bounded by the 20 mm width * sqrt(2).
    TriangleMesh beam = make_cube(100., 20., .8);
    beam.rotate_z(float(PI / 4.));
    Print baseline, balanced;
    Test::init_and_process_print({beam}, baseline, config);
    config.set_deserialize_strict("warp_balance_solid_infill", "1");
    Test::init_and_process_print({beam}, balanced, config);
    const auto &before = baseline.objects().front()->layers();
    const auto &after = balanced.objects().front()->layers();
    REQUIRE(before.size() == 4);
    REQUIRE(after.size() == before.size());
    double longest = 0., balanced_longest = 0.;
    int horizontal = 0, vertical = 0;
    for (size_t i = 0; i < before.size(); ++i) {
        const LayerRegion &a = *before[i]->regions().front(), &b = *after[i]->regions().front();
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        if (i == 0 || i + 1 == before.size()) {
            CHECK(a.fills.as_polylines() == b.fills.as_polylines());
            continue;
        }
        REQUIRE(a.fills.role() == erSolidInfill);
        REQUIRE(b.fills.role() == erSolidInfill);
        CHECK_THAT(b.fills.total_volume(), Catch::Matchers::WithinRel(a.fills.total_volume(), .01));
        const ExPolygons core = offset_ex(a.fill_surfaces.surfaces, -scale_(1.));
        REQUIRE_FALSE(core.empty());
        CHECK(diff(core, b.fills.polygons_covered_by_width()).empty());
        for (const Polyline &path : a.fills.as_polylines())
            for (const Line &line : path.lines())
                longest = std::max(longest, unscale<double>(line.length()));
        for (const Polyline &path : b.fills.as_polylines())
            for (const Line &line : path.lines()) {
                const double length = unscale<double>(line.length());
                balanced_longest = std::max(balanced_longest, length);
                if (length > 20.) {
                    if (std::abs(line.a.y() - line.b.y()) < scale_(.001)) ++horizontal;
                    if (std::abs(line.a.x() - line.b.x()) < scale_(.001)) ++vertical;
                }
            }
    }
    CHECK(longest > 90.);
    CHECK(balanced_longest < 20. * std::sqrt(2.));
    CHECK(horizontal > 0);
    CHECK(vertical > 0);
}

TEST_CASE("Raster balancing respects overrides and leaves unsuitable and already balanced islands alone", "[WarpMitigation][BalancedFill]")
{
    auto config = balanced_fill_config();
    std::vector<std::vector<ConfigBase::SetDeserializeItem>> overrides;
    TriangleMesh beam = make_cube(100., 20., .8);
    bool rotate = true;
    const auto check_unchanged = [&] {
        if (rotate) beam.rotate_z(float(PI / 4.));
        Print print;
        Model model;
        Test::init_print({beam}, print, model, config, overrides.empty() ? nullptr : &overrides);
        print.process();
        const auto original = filled_paths(print);
        REQUIRE_FALSE(original.empty());
        config.set_deserialize_strict("warp_balance_solid_infill", "1");
        print.apply(model, config);
        print.process();
        CHECK(filled_paths(print) == original);
    };
    SECTION("Disabled by default") {
        CHECK_FALSE(DynamicPrintConfig::full_print_config().opt_bool("warp_balance_solid_infill"));
    }
    SECTION("Automatic mitigation is off") {
        config.set_deserialize_strict("automatic_warp_mitigation", "0");
        check_unchanged();
    }
    SECTION("A short uncharacterized beam is not treated as a high-shrinkage resin") {
        beam = make_cube(15., 8., .8);
        config.set_deserialize_strict("filament_type", "Other");
        check_unchanged();
    }
    SECTION("Custom direction") {
        config.set_deserialize_strict("solid_infill_direction", "44");
        check_unchanged();
    }
    SECTION("Explicit default angle on an object") {
        overrides.push_back({{"solid_infill_direction", "45"}});
        check_unchanged();
    }
    SECTION("Custom rotation template") {
        config.set_deserialize_strict("solid_infill_rotate_template", "45,135");
        check_unchanged();
    }
    SECTION("Custom pattern") {
        config.set_deserialize_strict("internal_solid_infill_pattern", "concentric");
        check_unchanged();
    }
    SECTION("Fixed raster") {
        config.set_deserialize_strict({{"zaa_enabled", "1"}, {"zaa_dont_alternate_fill_direction", "1"}});
        check_unchanged();
    }
    SECTION("Slender strip with low mean shortening") {
        beam = make_cube(100., 5., .8);
        check_unchanged();
    }
    SECTION("Negligible thermal drive") {
        config.set_deserialize_strict("chamber_temperature", "94");
        check_unchanged();
    }
    SECTION("Already balanced") {
        rotate = false;
        check_unchanged();
    }
}

TEST_CASE("Changing thermal inputs or disabling automatic mitigation restores the original solid raster", "[WarpMitigation][BalancedFill]")
{
    const auto [key, value] = GENERATE(table<const char *, const char *>({
        {"filament_type", "PMMA"}, {"chamber_temperature", "94"},
        {"automatic_warp_mitigation", "0"}, {"warp_balance_solid_infill", "0"}}));
    CAPTURE(key, value);
    auto config = balanced_fill_config();
    TriangleMesh beam = make_cube(100., 20., .8);
    beam.rotate_z(float(PI / 4.));
    Print print;
    Model model;
    Test::init_print({beam}, print, model, config);
    print.process();
    const auto original = filled_paths(print);
    config.set_deserialize_strict("warp_balance_solid_infill", "1");
    print.apply(model, config);
    CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
    print.process();
    REQUIRE(filled_paths(print) != original);
    config.set_deserialize_strict(key, value);
    print.apply(model, config);
    CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
    print.process();
    CHECK(filled_paths(print) == original);
}

TEST_CASE("Thermal comparison of balanced and original solid raster on ABS beams", "[WarpMitigation][.BalancedFillBeamThermal]")
{
    // Compare the exported toolpaths, not the planner's free shrinkage
    // surrogate. A shorter road is not a guarantee of lower bed reactions.
    tbb::global_control execution_limit(tbb::global_control::max_allowed_parallelism, 2);
    ScopedSlic3rTemporaryDir temporary_dir("warp_beam");
    const auto previous_resources = resources_dir();
    set_resources_dir(std::string(TEST_DATA_DIR) + "/../../resources");
    const ScopeGuard restore_resources([&] { set_resources_dir(previous_resources); });
    auto config = balanced_fill_config();
    config.set_deserialize_strict({
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "100"}, {"textured_plate_temp_initial_layer", "100"},
        {"nozzle_temperature", "250"}, {"nozzle_temperature_initial_layer", "250"},
        {"bottom_shell_layers", "4"}, {"top_shell_layers", "4"}, {"sparse_infill_density", "15%"},
        {"brim_type", "outer_only"}, {"brim_width", "10"}, {"brim_object_gap", "0.1"},
        {"fan_min_speed", "0"}, {"fan_max_speed", "0"}});
    std::ostringstream summary;
    summary << "ABS beam: 100 x width x height (mm), rotation (deg), baseline then balanced: peak N, cooldown N, seconds";
    for (int rotation : {45, 35})
        for (double width : {15., 20., 32.})
            for (double height : {3., 8.}) {
                CAPTURE(rotation, width, height);
                TriangleMesh beam = make_cube(100., width, height);
                beam.rotate_z(float(PI * rotation / 180.));
                summary << '\n' << width << " x " << height << ", " << rotation;
                for (bool enabled : {false, true}) {
                    CAPTURE(enabled);
                    config.set_deserialize_strict("warp_balance_solid_infill", enabled ? "1" : "0");
                    Print print;
                    Model model;
                    Test::init_print({beam}, print, model, config);
                    GCodeProcessorResult result;
                    REQUIRE_FALSE(Test::gcode(print, &result).empty());
                    const auto heat = ThermalCurl::analyze(result, config);
                    REQUIRE(heat.state == ThermalCurl::Result::State::Ready);
                    REQUIRE_FALSE(heat.layers.empty());
                    CHECK(std::isfinite(heat.peak.peak_pull_n));
                    CHECK(std::isfinite(heat.cooldown.peak_pull_n));
                    summary << " | " << heat.peak.peak_pull_n << ", " << heat.cooldown.peak_pull_n << ", " << heat.layers.back().time_s;
                }
            }
    WARN(summary.str());
}

TEST_CASE("Balancing compares the deposited solid raster on a saved first plate", "[WarpMitigation][.BalancedFillProject]")
{
    const char *path = std::getenv("ORCA_WARP_BALANCE_3MF");
    if (!path) SKIP("Set ORCA_WARP_BALANCE_3MF to an ABS or ASA project with hidden solid infill");
    const char *threads = std::getenv("ORCA_WARP_BALANCE_THREADS");
    tbb::global_control execution_limit(tbb::global_control::max_allowed_parallelism, threads ? std::clamp(std::atoi(threads), 1, 4) : 2);
    ScopedSlic3rTemporaryDir temporary_dir("warp_rasters");
    const auto previous_resources = resources_dir();
    set_resources_dir(std::string(TEST_DATA_DIR) + "/../../resources");
    const ScopeGuard restore_resources([&] { set_resources_dir(previous_resources); });
    DynamicPrintConfig imported;
    ConfigSubstitutionContext substitutions{ForwardCompatibilitySubstitutionRule::Enable};
    PlateDataPtrs plates;
    std::vector<Preset *> presets;
    const ScopeGuard release_import([&] {
        release_PlateData_list(plates);
        for (Preset *preset : presets) delete preset;
    });
    bool is_bbl = false;
    Semver version;
    auto model = Model::read_from_file(path, &imported, &substitutions,
        LoadStrategy::LoadModel | LoadStrategy::LoadConfig | LoadStrategy::AddDefaultInstances,
        &plates, &presets, &is_bbl, &version, nullptr, nullptr, nullptr, 1);
    REQUIRE_FALSE(model.objects.empty());
    Preset::normalize(imported);
    PresetBundle bundle;
    bundle.load_config_model(path, imported, version);
    auto config = bundle.full_config(false);
    if (!plates.empty()) config.apply(plates.front()->config);
    config.set_deserialize_strict("automatic_warp_mitigation", "1");
    const char *output = std::getenv("ORCA_WARP_BALANCE_OUTPUT");
    if (output) REQUIRE(std::filesystem::create_directory(output));

    double original_volume = 0.;
    for (const bool enabled : {false, true}) {
        config.set_deserialize_strict("warp_balance_solid_infill", enabled ? "1" : "0");
        Print print;
        print.set_status_silent();
        print.apply(model, config);
        const auto start = std::chrono::steady_clock::now();
        print.process();
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        // Measure the physical fill independently, after simplification. Count
        // all solid segments, including short inter-line connectors.
        double volume = 0., longest = 0., length = 0., length_cubed = 0.;
        for (const PrintObject *object : print.objects())
            for (const Layer *layer : object->layers())
                for (const LayerRegion *region : layer->regions())
                    for_each_extrusion_path(region->fills, [&](const ExtrusionPath &road) {
                        if (road.role() != erSolidInfill) return;
                        volume += road.total_volume();
                        for (const Line &line : road.as_polyline().lines()) {
                            const double mm = unscale<double>(line.length());
                            longest = std::max(longest, mm);
                            length += mm;
                            length_cubed += mm * mm * mm;
                        }
                    });
        if (!enabled && length <= 0.) SKIP("No internal solid fill on the supplied plate");
        REQUIRE(length > 0.);
        WARN("Balanced=" << enabled << ", process " << seconds << " s, solid fill " << volume << " mm^3, longest "
             << longest << " mm, length-weighted RMS " << std::sqrt(length_cubed / length) << " mm");
        if (enabled) CHECK_THAT(volume, Catch::Matchers::WithinRel(original_volume, .01));
        else original_volume = volume;
        if (output) {
            const auto file = std::filesystem::path(output) / (enabled ? "balanced.gcode" : "original.gcode");
            REQUIRE_FALSE(print.export_gcode(file.string(), nullptr).empty());
            CHECK(std::filesystem::file_size(file) > 0);
        }
    }
}

TEST_CASE("Automatic ASA cooling preserves a supplied project's extrusion geometry", "[WarpMitigation][.CoolingProject]")
{
    const char *path = std::getenv("ORCA_WARP_REGRESSION_3MF");
    if (path == nullptr) SKIP("Set ORCA_WARP_REGRESSION_3MF to a local ASA project");
    const auto previous_resources = resources_dir();
    set_resources_dir(std::string(TEST_DATA_DIR) + "/../../resources");
    const ScopeGuard restore_resources([&] { set_resources_dir(previous_resources); });
    ScopedSlic3rTemporaryDir temporary_dir("asa_cooling_project");
    DynamicPrintConfig imported;
    ConfigSubstitutionContext substitutions{ForwardCompatibilitySubstitutionRule::Enable};
    PlateDataPtrs plates;
    std::vector<Preset *> presets;
    bool is_bbl = false;
    Semver version;
    auto model = Model::read_from_file(path, &imported, &substitutions,
        LoadStrategy::LoadModel | LoadStrategy::LoadConfig | LoadStrategy::AddDefaultInstances,
        &plates, &presets, &is_bbl, &version);
    release_PlateData_list(plates);
    for (Preset *preset : presets) delete preset;
    auto config = DynamicPrintConfig::full_print_config();
    config.apply(imported);
    const auto risk = assess_warp_risk(config, model);
    REQUIRE_FALSE(risk.cooling_review_slots.empty());
    if (std::getenv("ORCA_WARP_ANCHOR_BRIM"))
        config.set_deserialize_strict("warp_anchor_brim", "1");
    // Hold the existing process mitigations constant while toggling Auto.
    apply_warp_mitigations(config, risk);
    config.set_deserialize_strict("automatic_warp_mitigation", "0");
    Print original;
    original.apply(model, config);
    original.process();
    const auto geometry = [](const Print &print) {
        std::vector<Points> paths;
        double volume = 0.;
        for (const auto *object : print.objects())
            for (const auto *layer : object->layers())
                for (const auto *region : layer->regions())
                    for (const auto *collection : {&region->perimeters, &region->fills}) {
                        volume += collection->total_volume();
                        for (const auto &line : collection->as_polylines())
                            paths.push_back(line.points);
                    }
        return std::make_pair(volume, paths);
    };
    const auto before = geometry(original);
    config.set_deserialize_strict("automatic_warp_mitigation", "1");
    original.apply(model, config);
    for (const auto *object : original.objects()) {
        CHECK(object->is_step_done(posPerimeters));
        CHECK(object->is_step_done(posInfill));
    }
    original.process();
    const auto after = geometry(original);
    REQUIRE_FALSE(before.second.empty());
    CHECK(before.second == after.second);
    CHECK_THAT(before.first, WithinAbs(after.first, 1e-9));
    for (size_t slot : risk.cooling_review_slots)
        CHECK(original.config().reduce_fan_stop_start_freq.get_at(slot) == config.option<ConfigOptionBools>("reduce_fan_stop_start_freq")->get_at(slot));
    if (const char *output = std::getenv("ORCA_WARP_REGRESSION_GCODE")) {
        const std::string gcode = Test::gcode(original);
        REQUIRE_FALSE(gcode.empty());
        std::ofstream stream(output);
        REQUIRE(stream.is_open());
        stream << gcode;
        stream.close();
        REQUIRE(stream.good());
    }
}

TEST_CASE("Automatic ASA mitigation preserves profile fans and deposited paths", "[WarpMitigation][Cooling]")
{
    const bool short_layers = GENERATE(false, true);
    auto config = Test::multifilament_config(1, {
        {"filament_type", "ASA"}, {"brim_type", "outer_only"}, {"brim_width", "10"},
        {"brim_object_gap", "0.1"}, {"layer_height", "0.2"},
        {"initial_layer_print_height", "0.2"}, {"bottom_shell_thickness", "1"},
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "110"},
        {"chamber_temperature", "50"}, {"reduce_fan_stop_start_freq", "1"},
        {"fan_min_speed", "20"}, {"fan_max_speed", "25"},
        {"close_fan_the_first_x_layers", "0"}, {"full_fan_speed_layer", "0"},
        {"initial_layer_fan_speed", "-1"}, {"slow_down_for_layer_cooling", "0"},
        {"slow_down_layer_time", short_layers ? "100000" : "0"},
        {"fan_cooling_layer_time", short_layers ? "100001" : "0"},
        {"enable_overhang_speed", "1"}, {"slowdown_for_curled_perimeters", "1"},
        {"automatic_warp_mitigation", "0"}});
    const auto original = Test::slice({make_cube(80.,70.,1.)}, config);
    config.set_deserialize_strict("automatic_warp_mitigation", "1");
    const auto mitigated = Test::slice({make_cube(80.,70.,1.)}, config);
    const auto moves = [](const std::string &gcode) {
        std::vector<std::string> result;
        std::istringstream input(gcode);
        std::string line;
        while (std::getline(input, line))
            if (line.rfind("G0 ", 0) == 0 || line.rfind("G1 ", 0) == 0 ||
                line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0)
            {
                // Auto mode may reduce first-layer speed, but must not change
                // coordinates, extrusion amounts or their order.
                std::istringstream words(line);
                std::string word, geometry;
                while (words >> word)
                    if (word.front() != 'F') geometry += word + ' ';
                result.push_back(geometry);
            }
        return result;
    };
    CHECK(moves(original) == moves(mitigated));
    if (short_layers) {
        CHECK(original.find("M106 S63") != std::string::npos);
        CHECK(mitigated.find("M106 S63") != std::string::npos);
    } else {
        CHECK(original.find("M106 S51") != std::string::npos);
        CHECK(mitigated.find("M106 S51") != std::string::npos);
        CHECK(mitigated.find("M106 S0") != std::string::npos);
    }
    CHECK(config.option<ConfigOptionBools>("reduce_fan_stop_start_freq")->get_at(0));
    REQUIRE(apply_material_cooling(config, config, config));
    const auto profile_cooled = Test::slice({make_cube(80.,70.,1.)}, config);
    CHECK(moves(mitigated) == moves(profile_cooled));
    CHECK(profile_cooled.find("M106 S51") == std::string::npos);
    CHECK(profile_cooled.find("M106 S63") == std::string::npos);
}

TEST_CASE("Automatic ASA mitigation retains bridge fan commands", "[WarpMitigation][Cooling]")
{
    auto config = Test::multifilament_config(1, {
        {"filament_type", "ASA"}, {"automatic_warp_mitigation", "1"},
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "110"},
        {"chamber_temperature", "50"}, {"layer_height", "0.2"},
        {"bottom_shell_thickness", "1"}, {"enable_overhang_bridge_fan", "1"},
        {"overhang_fan_speed", "100"}, {"internal_bridge_fan_speed", "100"},
        {"close_fan_the_first_x_layers", "0"}, {"full_fan_speed_layer", "0"},
        {"initial_layer_fan_speed", "-1"}, {"fan_min_speed", "20"}, {"fan_max_speed", "25"}});
    Print print;
    Model model;
    auto bridge = Test::mesh(Test::TestMesh::bridge);
    bridge.scale(Vec3f(4.f, 4.f, 1.f));
    REQUIRE(apply_material_cooling(config, config, config));
    Test::init_print({bridge}, print, model, config);
    CHECK_THAT(print.config().fan_max_speed.get_at(0), WithinAbs(0., 1e-9));
    const auto gcode = Test::gcode(print);
    CHECK(gcode.find("M106 S255") != std::string::npos);
}

TEST_CASE("Automatic first layer adhesion slows screened ABS or ASA without changing later layers", "[WarpMitigation][FirstLayer]")
{
    const std::string material = GENERATE(std::string("ABS"), std::string("ASA"), std::string("TPU"));
    const bool automatic = GENERATE(false, true);
    const double span = GENERATE(2., 80.);
    auto config = Test::multifilament_config(1, {
        {"filament_type", material}, {"automatic_warp_mitigation", automatic ? "1" : "0"},
        {"brim_type", "no_brim"}, {"layer_height", "0.2"},
        {"initial_layer_print_height", "0.2"}, {"bottom_shell_thickness", "1"},
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "110"},
        {"chamber_temperature", "50"}, {"initial_layer_speed", "45"},
        {"initial_layer_infill_speed", "45"}, {"outer_wall_speed", "60"},
        {"inner_wall_speed", "60"}, {"small_perimeter_threshold", "0"},
        {"slow_down_layers", "0"}, {"slow_down_for_layer_cooling", "0"},
        {"filament_max_volumetric_speed", "100"}, {"gcode_comments", "1"}});
    const std::string output = Test::slice({make_cube(span,span,.6)}, config);
    GCodeReader reader;
    size_t first_moves = 0, later_moves = 0;
    reader.parse_buffer(output, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (!line.extruding(self) || line.dist_XY(self) <= 0. ||
            std::string(line.comment()).find("perimeter") == std::string::npos)
            return;
        const double speed = line.new_F(self) / 60.;
        if (line.new_Z(self) < .3) {
            ++first_moves;
            CHECK_THAT(speed, WithinAbs(automatic && material != "TPU" && span == 80. ? 33.75 : 45., .01));
        } else {
            ++later_moves;
            CHECK_THAT(speed, WithinAbs(60., .01));
        }
    });
    CHECK(first_moves > 0);
    CHECK(later_moves > 0);
}

TEST_CASE("Automatic warp brim stays on the elevated object and does not spill to PETG", "[WarpMitigation][Regression]")
{
    auto config = Test::multifilament_config(2, {
        {"filament_type", "ASA;PETG"}, {"brim_type", "no_brim"},
        {"brim_width", "0"}, {"automatic_warp_mitigation", "1"}});
    Model model;
    Print print;
    Test::init_print({make_cube(80., 70., 1.), make_cube(4., 4., 4.), make_cube(80., 70., 1.)}, print, model, config);
    REQUIRE(model.objects.size() == 3);
    model.objects.back()->config.set_key_value("extruder", new ConfigOptionInt(2));
    print.apply(model, config);
    const auto risk = assess_warp_risk(config, model);
    REQUIRE(risk.automatic_brim_widths.count(model.objects.front()->id()) == 1);
    CHECK(risk.automatic_brim_widths.count(model.objects[1]->id()) == 0);
    CHECK(risk.automatic_brim_widths.count(model.objects[2]->id()) == 0);
    REQUIRE(print.objects().size() == 3);
    for (const auto *object : print.objects()) {
        const bool elevated = object->model_object()->id() == model.objects.front()->id();
        CHECK(object->config().brim_type.value == (elevated ? btOuterOnly : btNoBrim));
    }
    config.set_deserialize_strict("automatic_warp_mitigation", "0");
    print.apply(model, config);
    for (const auto *object : print.objects())
        CHECK(object->config().brim_type.value == btNoBrim);
}

TEST_CASE("Automatic ABS and ASA anchors close only compatible exterior gaps", "[WarpMitigation][WarpBrim]")
{
    auto config = Test::multifilament_config(2, {
        {"filament_type", "ASA;ASA"}, {"brim_type", "outer_and_inner"}, {"brim_width", "5"},
        {"brim_object_gap", "0.2"}, {"elefant_foot_compensation", "0"}, {"brim_use_efc_outline", "0"},
        {"automatic_warp_mitigation", "1"}, {"warp_anchor_brim", "1"}, {"skirt_loops", "0"},
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"}, {"initial_layer_line_width", "0.45"}});
    Model model;
    Print print;
    Test::init_print({make_cube(80., 70., 1.)}, print, model, config, nullptr, false);
    auto hole = make_cube(20., 20., 1.);
    hole.translate(30., 20., 0.);
    model.objects.front()->add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME, false);
    const auto footprint = [&] {
        print.apply(model, config);
        print.process();
        Polygons paths;
        for (const auto &group : print.skirt_brim_groups())
            for (const auto &brim : group.brims)
                append(paths, brim.brim.polygons_covered_by_width());
        REQUIRE_FALSE(paths.empty());
        return union_(paths);
    };
    SECTION("The exterior follows first-layer compensation even without the general brim outline option") {
        const auto gap = GENERATE("0", "0.2");
        config.set_deserialize_strict({{"elefant_foot_compensation", "0.25"},
                                       {"elefant_foot_compensation_layers", "1"}, {"brim_object_gap", gap}});
        const auto anchored = footprint();
        // The outer wall has moved from y=0 to y=0.25.
        CHECK(contains(anchored, Point::new_scale(40., .15), false));
        CHECK_FALSE(contains(anchored, Point::new_scale(40., .35), false));
        config.set_deserialize_strict("warp_anchor_brim", "0");
        CHECK_FALSE(contains(footprint(), Point::new_scale(40., .15), false));
    }
    const auto check_brim = [&](bool anchor) {
        const auto brim = footprint();
        CHECK(contains(brim, Point::new_scale(40., -.1), false) == anchor);
        CHECK(contains(brim, Point::new_scale(40., -.6), false));
        CHECK_FALSE(contains(brim, Point::new_scale(40., .1), false));
        CHECK_FALSE(contains(brim, Point::new_scale(40., 20.1), false));
        CHECK(contains(brim, Point::new_scale(40., 20.6), false));
        CHECK(print.objects().front()->config().brim_object_gap.value == .2);
        config.set_deserialize_strict("warp_anchor_brim", "0");
        CHECK_FALSE(contains(footprint(), Point::new_scale(40., -.1), false));
    };
    SECTION("The supplied gap is retained inside the hole") { check_brim(true); }
    SECTION("ABS and a different colour of ABS") {
        config.set_deserialize_strict({{"filament_type", "ABS;ABS"}, {"brim_filament", "2"}});
        check_brim(true);
    }
    SECTION("Incompatible brim material") {
        config.set_deserialize_strict({{"filament_type", "ASA;TPU"}, {"brim_filament", "2"}});
        check_brim(false);
    }
    SECTION("Explicit gap on the object") {
        model.objects.front()->config.set_key_value("brim_object_gap", new ConfigOptionFloat(.2));
        check_brim(false);
    }
    SECTION("The option alone cannot override a manual brim") {
        config.set_deserialize_strict("automatic_warp_mitigation", "0");
        check_brim(false);
    }
}

TEST_CASE("Automatic warp mitigation changes effective adhesion without changing the project", "[WarpMitigation]")
{
    auto config = Test::multifilament_config(3, {
        {"filament_type", "ASA;ASA;TPU"}, {"brim_type", "painted"},
        {"brim_width", "0"}, {"brim_object_gap", "0.2"},
        {"automatic_warp_mitigation", "1"}});
    config.set_key_value("reduce_fan_stop_start_freq", new ConfigOptionBools({true, true, true}));
    Model model;
    Print print;
    Test::init_print({make_cube(80., 70., 1.)}, print, model, config);
    REQUIRE(assess_warp_risk(config, model).elevated());
    REQUIRE(print.objects().size() == 1);
    CHECK(print.config().reduce_fan_stop_start_freq.get_at(0));
    CHECK(print.config().reduce_fan_stop_start_freq.get_at(1));
    CHECK(print.config().reduce_fan_stop_start_freq.get_at(2));
    CHECK(config.option<ConfigOptionBools>("reduce_fan_stop_start_freq")->get_at(0));
    CHECK(print.objects().front()->config().brim_type.value == btOuterOnly);
    CHECK_THAT(print.objects().front()->config().brim_width.value,
        WithinAbs(assess_warp_risk(config, model).brim_mm(), 1e-6));
    CHECK(config.option<ConfigOptionEnum<BrimType>>("brim_type")->value == btPainted);
    CHECK_THAT(config.opt_float("brim_width"), WithinAbs(0., 1e-6));
    print.process();
    CHECK(print.has_brim());
    REQUIRE_FALSE(print.skirt_brim_groups().empty());
    CHECK_FALSE(print.skirt_brim_groups().front().brims.empty());
    std::vector<StringObjectException> mitigated_warnings;
    print.validate(&mitigated_warnings);
    CHECK(std::any_of(mitigated_warnings.begin(), mitigated_warnings.end(), [](const auto &warning) {
        return warning.opt_key == "automatic_warp_mitigation" && !warning.is_warning;
    }));

    // The plate dialog displays derived values, but commits only the user's edits.
    // Unchecking Auto must not bake the displayed automatic brim into the project.
    auto displayed = config;
    apply_warp_mitigations(displayed, assess_warp_risk(config, model));
    auto edited = displayed;
    edited.set_key_value("automatic_warp_mitigation", new ConfigOptionBool(false));
    config.apply_only(edited, displayed.diff(edited));
    print.apply(model, config);
    CHECK(print.config().reduce_fan_stop_start_freq.get_at(0));
    CHECK(print.objects().front()->config().brim_type.value == btPainted);
    CHECK_THAT(print.objects().front()->config().brim_width.value, WithinAbs(0., 1e-6));
    CHECK_THAT(print.objects().front()->config().brim_object_gap.value, WithinAbs(0.2, 1e-6));
    print.process();
    CHECK_FALSE(print.has_brim());
    std::vector<StringObjectException> warnings;
    print.validate(&warnings);
    CHECK(std::any_of(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.opt_key == "automatic_warp_mitigation" && warning.is_warning;
    }));
}

TEST_CASE("Private mitigation candidates preserve explicit settings without repeating Auto policy", "[WarpMitigation][PrivateCandidate]")
{
    const auto brim = GENERATE(btPainted, btEar);
    auto config = Test::multifilament_config(1, {
        {"filament_type", "ASA"}, {"automatic_warp_mitigation", "1"},
        {"brim_width", "1"}, {"brim_object_gap", "0.2"},
        {"enable_overhang_speed", "0"}, {"slowdown_for_curled_perimeters", "0"}});
    config.set_key_value("brim_type", new ConfigOptionEnum<BrimType>(brim));
    Model model;
    Print normal;
    Test::init_print({make_cube(80., 70., 1.)}, normal, model, config);
    const auto risk = assess_warp_risk(config, model);
    REQUIRE(risk.elevated());
    REQUIRE(risk.brim_mm() > 1.);
    model.objects.front()->brim_points.emplace_back(0.f, 0.f, 0.f, 3.f);
    const auto original_config = config;
    const Model original_model(model);
    Print candidate;
    candidate.set_status_silent();
    candidate.apply(model, config, false, Print::ApplyPurpose::PrivateCandidate);
    REQUIRE(candidate.objects().size() == 1);
    CHECK(candidate.config().automatic_warp_mitigation.value);
    CHECK(candidate.objects().front()->config().brim_type.value == brim);
    CHECK_THAT(candidate.objects().front()->config().brim_width.value, WithinAbs(1., 1e-9));
    CHECK_THAT(candidate.objects().front()->config().brim_object_gap.value, WithinAbs(.2, 1e-9));
    CHECK_FALSE(candidate.full_print_config().option<ConfigOptionBoolsNullable>("enable_overhang_speed")->get_at(0));
    CHECK_FALSE(candidate.full_print_config().option<ConfigOptionBoolsNullable>("slowdown_for_curled_perimeters")->get_at(0));
    CHECK(candidate.model().objects.front()->brim_points == original_model.objects.front()->brim_points);

    // The purpose is per-call, not sticky state: the existing virtual entry
    // point must still run the normal policy on this very same Print.
    PrintBase &normal_entry = candidate;
    normal_entry.apply(model, config);
    CHECK(candidate.config().automatic_warp_mitigation.value);
    CHECK_THAT(candidate.objects().front()->config().brim_width.value, WithinAbs(risk.brim_mm(), 1e-9));
    CHECK(candidate.objects().front()->config().brim_type.value == (brim == btEar ? btEar : btOuterOnly));
    CHECK(candidate.full_print_config().option<ConfigOptionBoolsNullable>("enable_overhang_speed")->get_at(0));
    CHECK(candidate.full_print_config().option<ConfigOptionBoolsNullable>("slowdown_for_curled_perimeters")->get_at(0));
    CHECK(config.diff(original_config).empty());
    CHECK(model.objects.front()->config.get().diff(original_model.objects.front()->config.get()).empty());
    CHECK(model.objects.front()->brim_points == original_model.objects.front()->brim_points);
    CHECK(model.objects.front()->volumes.front()->mesh().its.vertices == original_model.objects.front()->volumes.front()->mesh().its.vertices);
    CHECK(model.objects.front()->volumes.front()->mesh().its.indices == original_model.objects.front()->volumes.front()->mesh().its.indices);
    CHECK_FALSE(candidate.is_step_done(psSlicingFinished));
}

TEST_CASE("Unused susceptible filament does not change PLA adhesion", "[WarpMitigation]")
{
    auto config = Test::multifilament_config(2, {
        {"filament_type", "PLA;ASA"}, {"brim_type", "no_brim"},
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "60;100"},
        {"chamber_temperature", "20;20"}, {"bottom_shell_thickness", "1"},
        {"brim_width", "0"}, {"automatic_warp_mitigation", "1"}});
    Model model;
    Print print;
    Test::init_print({Test::cube(10.)}, print, model, config);
    CHECK_FALSE(assess_warp_risk(config, model).elevated());
    REQUIRE(print.objects().size() == 1);
    CHECK(print.objects().front()->config().brim_type.value == btNoBrim);
    std::vector<StringObjectException> warnings;
    print.validate(&warnings);
    CHECK(std::none_of(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.opt_key == "automatic_warp_mitigation";
    }));
}

TEST_CASE("Warp risk remains with a brim or raft and clears when the gradient disappears", "[WarpMitigation]")
{
    const int raft_layers = GENERATE(0, 3);
    auto config = Test::multifilament_config(1, {
        {"filament_type", "ASA"}, {"brim_type", "outer_only"},
        {"brim_width", "12"}, {"brim_object_gap", "0"},
        {"raft_layers", raft_layers}, {"automatic_warp_mitigation", "0"}});
    Model model;
    Print print;
    Test::init_print({make_cube(80., 70., 1.)}, print, model, config);
    std::vector<StringObjectException> warnings;
    print.validate(&warnings);
    CHECK(std::count_if(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.opt_key == "automatic_warp_mitigation";
    }) == 1);

    config.set_deserialize_strict("chamber_temperature", "150");
    print.apply(model, config);
    warnings.clear();
    print.validate(&warnings);
    CHECK(std::none_of(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.opt_key == "automatic_warp_mitigation";
    }));
}

TEST_CASE("New material families apply geometry based mitigation without editing saved settings", "[WarpMitigation]")
{
    const auto type = GENERATE("PLA", "PP", "PA", "PA6", "PA11", "PA12", "POM", "PPS", "PEEK", "PPS-CF", "PA-GF");
    auto config = Test::multifilament_config(1, {
        {"filament_type", type}, {"brim_type", "no_brim"}, {"brim_width", "0"},
        {"curr_bed_type", "Textured PEI Plate"}, {"textured_plate_temp", "100"},
        {"chamber_temperature", "20"}, {"nozzle_temperature", "400"},
        {"bottom_shell_thickness", "1"}, {"layer_height", "0.2"},
        {"automatic_warp_mitigation", "1"}});
    Model model;
    Print print;
    Test::init_print({make_cube(80., 70., 1.)}, print, model, config);
    const auto risk = assess_warp_risk(config, model);
    CHECK(risk.unknown_materials.empty());
    CHECK(risk.elevated());
    CHECK(risk.crystallization_contraction_mm > 0.);
    REQUIRE(print.objects().size() == 1);
    CHECK(print.objects().front()->config().brim_type.value == btOuterOnly);
    CHECK(config.option<ConfigOptionEnum<BrimType>>("brim_type")->value == btNoBrim);
    config.set_deserialize_strict("automatic_warp_mitigation", "0");
    print.apply(model, config);
    CHECK(print.objects().front()->config().brim_type.value == btNoBrim);
}
