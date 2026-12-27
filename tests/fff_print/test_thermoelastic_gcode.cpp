#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ThermoelasticGCode.hpp"
#include "libslic3r/ThermoelasticMesh.hpp"
#include "libslic3r/ThermalAirflow.hpp"
#include "test_helpers.hpp"
#include <Eigen/Core>
#include <boost/nowide/fstream.hpp>
#include <cstddef>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <ios>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

TEST_CASE("Configured mechanics reports explicit airflow coverage independently of geometry", "[ThermoelasticGCode][ThermalAirflow]")
{
    using namespace Thermoelastic;
    using ThermalHistory::FanRole;
    using ThermalHistory::FirmwareFanPolicy;
    GCodeProcessorResult gcode;
    auto config = DynamicPrintConfig::full_print_config();
    std::istringstream source("M106 S0\nM106 P6 S255\nM191 S40\nG1 X2 E1\n");
    AirflowTraceInput input{source, {{0,FanRole::Part},{3,FanRole::Exhaust},{6,FanRole::Dock}}, FirmwareFanPolicy::RmeLegacy};
    const auto result = analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input);
    CHECK(result.state == AnalysisState::InvalidGeometry);
    CHECK(result.airflow.state == AirflowTraceState::Complete);
    CHECK(result.airflow.source_lines == 4);
    REQUIRE(result.airflow.decoded_events.size() == result.airflow.events);
    REQUIRE_FALSE(result.airflow.decoded_events.empty());
    CHECK(result.airflow.decoded_events.front().line_id == 1);
    CHECK(result.airflow.decoded_events.back().state == result.airflow.final_state);
    CHECK(source.eof());
    CHECK_FALSE(result.airflow.incorporated_in_thermal_scenarios);
    CHECK_FALSE(result.airflow.unresolved_during_motion[static_cast<unsigned>(FanRole::Part)]);
    CHECK_FALSE(result.airflow.unresolved_during_motion[static_cast<unsigned>(FanRole::Dock)]);
    CHECK(result.airflow.unresolved_during_motion[static_cast<unsigned>(FanRole::Exhaust)]);
    CHECK(result.airflow.final_state.pwm[static_cast<unsigned>(FanRole::Dock)].value() == 255.);
    CHECK(analyze_configured_gcode(gcode, config).airflow.state == AirflowTraceState::NotProvided);

    SECTION("Byte budget fails without claiming a complete source") {
        source.clear(); source.seekg(0);
        input.max_bytes = 9; // First fan command fits, the next does not.
        const auto trace = analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input).airflow;
        CHECK(trace.state == AirflowTraceState::BudgetExceeded);
        CHECK(trace.events == 1);
        CHECK(trace.decoded_events.empty());
    }
    SECTION("Event exhaustion never publishes a partial timeline") {
        source.clear(); source.seekg(0);
        input.max_events = 1;
        const auto trace = analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input).airflow;
        CHECK(trace.state == AirflowTraceState::BudgetExceeded);
        CHECK(trace.decoded_events.empty());
    }
    SECTION("Oversized source line is bounded") {
        source.str(std::string(70000, 'x')); source.clear();
        CHECK(analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input).airflow.state == AirflowTraceState::BudgetExceeded);
    }
    SECTION("Bad source remains unavailable") {
        source.clear(std::ios::badbit);
        CHECK(analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input).airflow.state == AirflowTraceState::ReadError);
    }
    SECTION("Cancellation propagates and old stress is cleared") {
        gcode.thermal_stress_mpa = {1.f};
        CHECK_THROWS_AS(analyze_configured_gcode(gcode, config, {}, {}, [] { throw std::runtime_error("cancel"); }, {}, &input), std::runtime_error);
        CHECK(gcode.thermal_stress_mpa.empty());
    }
    SECTION("Exception-enabled EOF is successful and stream starts at current position") {
        source.str("discard\nM106 S123"); source.clear(); source.seekg(8);
        source.exceptions(std::ios::failbit | std::ios::badbit);
        const auto trace = analyze_configured_gcode(gcode, config, {}, {}, {}, {}, &input).airflow;
        CHECK(trace.state == AirflowTraceState::Complete);
        CHECK(trace.source_lines == 1);
        REQUIRE(trace.decoded_events.size() == 1);
        CHECK(trace.decoded_events.front().line_id == 1);
        CHECK(trace.final_state.pwm[0].value() == 123.);
    }
}

// Optional user-file coverage audit, not a physical validation or an adhesion
// test. No output files are produced and the mesh resource limits stay fixed.
TEST_CASE("Mixed material case coverage remains unavailable around the observed print height", "[.][ThermoelasticGCodeProject]")
{
    const char *path = std::getenv("ORCA_MECHANICAL_GCODE");
    if (!path) SKIP("Set ORCA_MECHANICAL_GCODE to the mixed ASA/TPU case export.");
    auto config = DynamicPrintConfig::full_print_config();
    // Read only the scenario inputs, avoiding unrelated GUI preset migration
    // in the complete configuration loader. Require every consumed field.
    std::set<std::string> required{"filament_type", "chamber_temperature", "nozzle_temperature",
        "curr_bed_type", "hot_plate_temp"};
    boost::nowide::ifstream input(path);
    REQUIRE(input.good());
    bool in_config = false;
    std::size_t source_line = 0, layer_start = 0, layer_end = 0;
    std::string line;
    while (std::getline(input, line)) {
        ++source_line;
        if (line.rfind(";Z:", 0) == 0) {
            const double layer_z = std::stod(line.substr(3));
            if (layer_start == 0 && std::abs(layer_z - 11.4) < 1e-4) layer_start = source_line;
            else if (layer_start != 0 && layer_end == 0 && layer_z > 11.4 + 1e-4) layer_end = source_line;
        }
        if (line == "; CONFIG_BLOCK_START") { in_config = true; continue; }
        if (line == "; CONFIG_BLOCK_END") break;
        if (!in_config || line.rfind("; ", 0) != 0) continue;
        const auto equals = line.find(" = ");
        if (equals == std::string::npos) continue;
        const auto key = line.substr(2, equals - 2);
        if (required.erase(key)) config.set_deserialize_strict(key, line.substr(equals + 3));
    }
    REQUIRE(required.empty());
    REQUIRE(layer_start > 0);
    REQUIRE(layer_end > layer_start);
    GCodeProcessor processor;
    processor.process_file(path);
    auto &gcode = processor.result();
    const auto deposited = [](const GCodeProcessorResult::MoveVertex &move) {
        return move.type == EMoveType::Extrude && move.extrusion_role != erWipeTower &&
            move.extrusion_role != erCustom && move.extrusion_role != erNone;
    };
    std::size_t before = gcode.moves.size(), through = before;
    for (std::size_t i = 1; i < gcode.moves.size(); ++i) {
        if (before == gcode.moves.size() && gcode.moves[i].gcode_id >= layer_start) before = i;
        if (gcode.moves[i].gcode_id >= layer_end) { through = i; break; }
    }
    REQUIRE(before < through);
    REQUIRE(through < gcode.moves.size());
    const auto audit = [&](const char *label) {
        std::map<unsigned, std::size_t> material_counts;
        std::size_t count = 0, sloped = 0, first_sloped_line = 0;
        for (std::size_t i = 1; i < gcode.moves.size(); ++i) {
            const auto &move = gcode.moves[i];
            if (!deposited(move)) continue;
            ++count;
            ++material_counts[move.extruder_id];
            if (std::abs(double(move.position.z()) - double(gcode.moves[i-1].position.z())) > 1e-6) {
                if (sloped++ == 0) first_sloped_line = move.gcode_id;
            }
        }
        REQUIRE(count > Thermoelastic::AnalysisLimits{}.max_segments);
        const auto bounded = Thermoelastic::analyze_configured_gcode(gcode, config);
        CHECK(bounded.state == Thermoelastic::AnalysisState::BudgetExceeded);
        CHECK(bounded.scenarios.empty());
        CHECK(gcode.thermal_stress_mpa.empty());
        // Admit the already parsed segment count only to expose material
        // coverage. This does not increase nodes, raster work or refinement.
        Thermoelastic::AnalysisLimits diagnostic_limits;
        diagnostic_limits.max_segments = count;
        const auto diagnostic = Thermoelastic::analyze_configured_gcode(gcode, config, diagnostic_limits);
        CHECK(diagnostic.state == Thermoelastic::AnalysisState::UnsupportedMaterial);
        CHECK(diagnostic.scenarios.empty());
        CHECK(gcode.thermal_stress_mpa.empty());
        REQUIRE_FALSE(diagnostic.unsupported_filaments.empty());
        std::cout << "Mechanical coverage " << label << ": deposited=" << count
                  << " nonplanar=" << sloped << " first_nonplanar_gcode_id=" << first_sloped_line
                  << " default=BudgetExceeded admitted=UnsupportedMaterial material_counts=";
        for (const auto &[id, n] : material_counts) std::cout << ' ' << id << ':' << n;
        std::cout << " unsupported=";
        for (const auto id : diagnostic.unsupported_filaments) std::cout << ' ' << id;
        std::cout << " (zero-based IDs; no force or detachment prediction)" << std::endl;
    };
    audit("complete export");
    // Chronological prefixes retain every predecessor/travel/event vertex.
    // They bracket the observed layer; its actual execution point is unknown.
    gcode.moves.resize(through);
    audit("through deposition at Z11.4mm");
    gcode.moves.resize(before);
    audit("before deposition at Z11.4mm");
}

TEST_CASE("Configured mechanical scenarios never substitute properties for unsupported filaments", "[ThermoelasticGCode]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"filament_type", "TPU"}, {"chamber_temperature", "50"},
        {"nozzle_temperature", "265"}, {"curr_bed_type", "Textured PEI Plate"},
        {"textured_plate_temp", "110"}});
    GCodeProcessorResult gcode;
    gcode.moves.resize(2);
    gcode.moves[0].position = Eigen::Vector3f(0.f, 0.f, .2f);
    gcode.moves[1] = gcode.moves[0];
    gcode.moves[1].position.x() = 1.f;
    gcode.moves[1].type = EMoveType::Extrude;
    gcode.moves[1].extrusion_role = erPerimeter;
    gcode.moves[1].width = .4f;
    gcode.moves[1].height = .2f;
    gcode.thermal_stress_mpa = {123.f, 123.f};
    auto result = Thermoelastic::analyze_configured_gcode(gcode, config);
    CHECK(result.state == Thermoelastic::AnalysisState::UnsupportedMaterial);
    REQUIRE(result.unsupported_filaments.size() == 1);
    CHECK(result.unsupported_filaments.front() == 0);
    CHECK(gcode.thermal_stress_mpa.empty());
    config.set_deserialize_strict({{"filament_type", "ASA"}, {"chamber_temperature", "0"}});
    result = Thermoelastic::analyze_configured_gcode(gcode, config);
    CHECK(result.state == Thermoelastic::AnalysisState::InvalidThermalInputs);
    config.set_deserialize_strict({{"chamber_temperature", "50"}});
    Thermoelastic::AnalysisLimits limits;
    limits.max_nodes = 4;
    result = Thermoelastic::analyze_configured_gcode(gcode, config, limits);
    CHECK(result.state == Thermoelastic::AnalysisState::BudgetExceeded);
    CHECK(result.scenarios.empty());
    CHECK(gcode.thermal_stress_mpa.empty());
    // A glassy modulus above Tg is outside the model, not a zero-risk result.
    config.set_deserialize_strict({{"chamber_temperature", "110"}});
    result = Thermoelastic::analyze_configured_gcode(gcode, config);
    CHECK(result.state == Thermoelastic::AnalysisState::InvalidThermalInputs);
    CHECK(gcode.thermal_stress_mpa.empty());
    CHECK_THROWS_AS(Thermoelastic::analyze_configured_gcode(gcode, config, {}, {},
        [] { throw std::runtime_error("cancelled"); }), std::runtime_error);
}

TEST_CASE("Equivalent ASA colors share cells only with identical thermal scenario inputs", "[ThermoelasticGCode]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"filament_type", "ASA;ASA"}, {"chamber_temperature", "50,50"},
        {"nozzle_temperature", "265,265"}, {"curr_bed_type", "Textured PEI Plate"},
        {"textured_plate_temp", "110,110"}});
    GCodeProcessorResult gcode;
    gcode.moves.resize(4);
    gcode.moves[0].position = Eigen::Vector3f(0.f, 0.f, .2f);
    gcode.moves[1] = gcode.moves[0];
    gcode.moves[1].position.x() = 1.f;
    gcode.moves[1].type = EMoveType::Extrude;
    gcode.moves[1].extrusion_role = erPerimeter;
    gcode.moves[1].width = .4f;
    gcode.moves[1].height = .2f;
    gcode.moves[2] = gcode.moves[0];
    gcode.moves[2].type = EMoveType::Travel;
    gcode.moves[3] = gcode.moves[1];
    gcode.moves[3].extruder_id = 1;
    Thermoelastic::AnalysisLimits limits;
    limits.max_subdivisions = 1;
    auto result = Thermoelastic::analyze_configured_gcode(gcode, config, limits);
    CHECK(result.state == Thermoelastic::AnalysisState::Unconverged);
    config.set_deserialize_strict({{"chamber_temperature", "50,55"}});
    result = Thermoelastic::analyze_configured_gcode(gcode, config, limits);
    CHECK(result.state == Thermoelastic::AnalysisState::InvalidGeometry);
    // A shared chamber command supersedes the differing profile values. With
    // no bed command, the common configured sheet setting is still required.
    gcode.temperature_targets.resize(1);
    gcode.temperature_targets.front().chamber = 51.f;
    result = Thermoelastic::analyze_configured_gcode(gcode, config, limits);
    CHECK(result.state == Thermoelastic::AnalysisState::Unconverged);
}

TEST_CASE("Static stress uses shared operating targets at the last deposition for an elevated interface", "[ThermoelasticGCode]")
{
    using namespace Thermoelastic;
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"filament_type", "ASA;ASA"}, {"chamber_temperature", "45,45"},
        {"nozzle_temperature", "265,265"}, {"curr_bed_type", "Textured PEI Plate"},
        {"textured_plate_temp", "85,85"}});
    GCodeProcessorResult gcode;
    gcode.moves.resize(5);
    for (std::size_t i = 0; i < 4; ++i) {
        auto &m = gcode.moves[i];
        m.position = Eigen::Vector3f(i % 2 ? .4f : 0.f, 0.f, i < 2 ? .2f : .4f);
        m.type = i % 2 ? EMoveType::Extrude : EMoveType::Travel;
        m.extrusion_role = i < 2 ? erPerimeter : erSupportMaterialInterface;
        m.extruder_id = i < 2 ? 0 : 1;
        m.width = .4f;
        m.height = .2f;
    }
    gcode.moves.back().type = EMoveType::Travel;
    AnalysisLimits limits;
    limits.max_subdivisions = 1; // Scenario identity does not require refinement.
    const auto reference = analyze_configured_gcode(gcode, config, limits);
    REQUIRE(reference.state == AnalysisState::Unconverged);
    REQUIRE_FALSE(reference.scenario_parameters.empty());

    gcode.temperature_targets.resize(3);
    gcode.temperature_targets[0].bed = 100.f;
    gcode.temperature_targets[0].chamber = 48.f;
    auto &operating = gcode.temperature_targets[1];
    operating.bed = 85.f;
    operating.chamber = 45.f;
    gcode.moves[3].temperature_targets_id = 1;
    // Shutdown commands followed by travel must not replace printing targets.
    gcode.temperature_targets[2].bed = 0.f;
    gcode.temperature_targets[2].chamber = 0.f;
    gcode.moves.back().temperature_targets_id = 2;

    const auto check_reference = [&] {
        const auto result = analyze_configured_gcode(gcode, config, limits);
        REQUIRE(result.state == reference.state);
        REQUIRE(result.scenario_parameters.size() == reference.scenario_parameters.size());
        for (std::size_t i = 0; i < result.scenario_parameters.size(); ++i)
            CHECK_THAT(result.scenario_parameters[i], WithinAbs(reference.scenario_parameters[i], 1.e-9));
    };
    SECTION("A hotter interface preset cannot raise the bed or chamber")
    {
        config.set_deserialize_strict({{"textured_plate_temp", "95,120"}, {"chamber_temperature", "50,65"}});
        check_reference();
    }
    SECTION("An interface without a plate setting cannot invalidate a commanded bed")
    {
        config.set_deserialize_strict({{"textured_plate_temp", "95,0"}});
        operating.chamber.reset();
        check_reference();
        operating.bed.reset();
        CHECK(analyze_configured_gcode(gcode, config, limits).state == AnalysisState::InvalidThermalInputs);
    }
    SECTION("Heater off is not a missing command")
    {
        operating.bed = 0.f;
        CHECK(analyze_configured_gcode(gcode, config, limits).state == AnalysisState::InvalidThermalInputs);
        operating.bed = 85.f;
        operating.chamber = 0.f;
        CHECK(analyze_configured_gcode(gcode, config, limits).state == AnalysisState::InvalidThermalInputs);
    }
    SECTION("A missing temperature snapshot is not a valid fallback")
    {
        gcode.moves[3].temperature_targets_id = 3;
        CHECK(analyze_configured_gcode(gcode, config, limits).state == AnalysisState::InvalidThermalInputs);
    }
}

TEST_CASE("Explicit mixed-material studies require matching complete material scenarios", "[ThermoelasticGCode]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"filament_type", "ASA;TPU"}, {"chamber_temperature", "50,50"},
        {"nozzle_temperature", "265,220"}, {"curr_bed_type", "Textured PEI Plate"},
        {"textured_plate_temp", "110,110"}});
    GCodeProcessorResult gcode;
    gcode.moves.resize(4);
    gcode.moves[0].position = Eigen::Vector3f(0.f, 0.f, .2f);
    gcode.moves[1] = gcode.moves[0];
    gcode.moves[1].position.x() = .4f;
    gcode.moves[1].type = EMoveType::Extrude;
    gcode.moves[1].extrusion_role = erPerimeter;
    gcode.moves[1].width = .4f;
    gcode.moves[1].height = .2f;
    gcode.moves[2] = gcode.moves[0];
    gcode.moves[2].position.x() = 2.f;
    gcode.moves[2].type = EMoveType::Travel;
    gcode.moves[3] = gcode.moves[1];
    gcode.moves[3].position.x() = 2.4f;
    gcode.moves[3].extruder_id = 1;
    // Deliberately synthetic zero-eigenstrain controls; these constants are
    // NOT claimed to describe printed TPU or the user's materials.
    std::vector<std::optional<Thermoelastic::MaterialScenario>> materials{
        Thermoelastic::MaterialScenario{"ASA", "Synthetic zero-strain fixture", 2.e9, .35, 0., 0., 100., 90.},
        Thermoelastic::MaterialScenario{"TPU", "Synthetic zero-strain fixture", 2.e7, .3, 0., 0., 100., 90.}};
    auto result = Thermoelastic::analyze_configured_gcode(gcode, config, {}, {}, {}, materials);
    REQUIRE(result.state == Thermoelastic::AnalysisState::Converged);
    REQUIRE(result.scenarios.size() == 4);
    REQUIRE(gcode.thermal_stress_mpa.size() == gcode.moves.size());
    CHECK_THAT(gcode.thermal_stress_mpa[1], WithinAbs(0., 1e-8));
    CHECK_THAT(gcode.thermal_stress_mpa[3], WithinAbs(0., 1e-8));
    materials[1]->filament_type = "PETG";
    result = Thermoelastic::analyze_configured_gcode(gcode, config, {}, {}, {}, materials);
    CHECK(result.state == Thermoelastic::AnalysisState::UnsupportedMaterial);
    CHECK(gcode.thermal_stress_mpa.empty());
    materials[1]->filament_type = "TPU";
    materials[1]->provenance.clear();
    CHECK_THROWS_AS(Thermoelastic::analyze_configured_gcode(gcode, config, {}, {}, {}, materials), std::invalid_argument);
    materials[1]->provenance = "Synthetic fixture";
    materials[1]->poisson = .5;
    CHECK_THROWS_AS(Thermoelastic::analyze_configured_gcode(gcode, config, {}, {}, {}, materials), std::invalid_argument);
    materials[1]->poisson = .3;
    materials[1]->maximum_chamber_temperature_c = 40.;
    result = Thermoelastic::analyze_configured_gcode(gcode, config, {}, {}, {}, materials);
    CHECK(result.state == Thermoelastic::AnalysisState::InvalidThermalInputs);
    CHECK(gcode.thermal_stress_mpa.empty());
}

TEST_CASE("Mechanical candidate ranking requires improvement beyond uncertainty in every scenario", "[ThermoelasticGCode]")
{
    Thermoelastic::ConfiguredAnalysis baseline, candidate;
    baseline.state = candidate.state = Thermoelastic::AnalysisState::Converged;
    baseline.scenario_parameters = candidate.scenario_parameters = {1., 2.e9, .35};
    baseline.scenario_sources = candidate.scenario_sources = {"Synthetic comparator fixture"};
    baseline.scenarios = {{10., 2.}, {20., 4.}};
    candidate.scenarios = {{8., 1.5}, {15., 3.}};
    CHECK(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    candidate.scenario_parameters.back() = .34;
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    candidate.scenario_parameters = baseline.scenario_parameters;
    candidate.scenario_sources = {"Different assumptions"};
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    candidate.scenario_sources = baseline.scenario_sources;
    candidate.scenarios[1].tensile_force_n = 19.9;
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    candidate.scenarios[1].tensile_force_n = 15.;
    candidate.state = Thermoelastic::AnalysisState::Unconverged;
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    candidate.state = Thermoelastic::AnalysisState::Converged;
    candidate.scenarios.pop_back();
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, candidate, .05));
    CHECK_FALSE(Thermoelastic::mechanically_improves(baseline, baseline, .05));
}

TEST_CASE("Mechanical preview status follows result assignment and is cleared on reset", "[ThermoelasticGCode]")
{
    using Status = GCodeProcessorResult::ThermalAnalysis::Status;
    GCodeProcessorResult source;
    source.thermal_stress_mpa = {1.f, 2.f};
    source.thermal_analysis = {Status::Converged, 3., 4., 2};
    GCodeProcessorResult copied;
    copied = source;
    CHECK(copied.thermal_analysis.status == Status::Converged);
    CHECK_THAT(copied.thermal_analysis.tensile_force_n, WithinAbs(3., 1e-12));
    CHECK_THAT(copied.thermal_analysis.elastic_energy_j, WithinAbs(4., 1e-12));
    CHECK(copied.thermal_analysis.scenario_count == 2);
    CHECK(copied.thermal_stress_mpa == source.thermal_stress_mpa);
    GCodeProcessorResult moved;
    moved = std::move(copied);
    CHECK(moved.thermal_analysis.status == Status::Converged);
    REQUIRE(moved.thermal_stress_mpa.size() == 2);
    moved.reset();
    CHECK(moved.thermal_analysis.status == Status::NotRun);
    CHECK(moved.thermal_analysis.scenario_count == 0);
    CHECK(moved.thermal_stress_mpa.empty());
}

TEST_CASE("Mechanical G-code analysis excludes travel and prime tower and publishes only converged samples", "[ThermoelasticGCode]")
{
    GCodeProcessorResult gcode;
    gcode.moves.resize(4);
    gcode.moves[0].position = Eigen::Vector3f(0.f, 0.f, .2f);
    auto &line = gcode.moves[1];
    line.position = Eigen::Vector3f(1.f, 0.f, .2f);
    line.type = EMoveType::Extrude;
    line.extrusion_role = erPerimeter;
    line.width = .4f;
    line.height = .2f;
    gcode.moves[2].position = Eigen::Vector3f(10.f, 10.f, .2f);
    gcode.moves[2].type = EMoveType::Travel;
    gcode.moves[3] = line;
    gcode.moves[3].position = Eigen::Vector3f(11.f, 10.f, .2f);
    gcode.moves[3].extrusion_role = erWipeTower;
    // Zero eigenstrain is an exact equilibrium control, not an assumed ASA
    // load case. Geometry still comes from the actual processor move data.
    const std::vector<Thermoelastic::Voxel> materials{{{0,0,0}, 2.9e9, .35}};
    const Eigen::Vector3d spacing(.0002,.0002,.0001);
    const auto analysis = Thermoelastic::analyze_gcode(gcode, materials, spacing, 0., 50000, 4, .05);
    REQUIRE(analysis.converged);
    REQUIRE(gcode.thermal_stress_mpa.size() == gcode.moves.size());
    CHECK_THAT(gcode.thermal_stress_mpa[1], WithinAbs(0., 1e-8));
    CHECK(gcode.thermal_stress_mpa[0] < 0.f);
    CHECK(gcode.thermal_stress_mpa[2] < 0.f);
    CHECK(gcode.thermal_stress_mpa[3] < 0.f);
    const auto coarse = Thermoelastic::analyze_gcode(gcode, materials, spacing, 0., 50000, 1, .05);
    CHECK_FALSE(coarse.converged);
    CHECK(gcode.thermal_stress_mpa.empty());
    auto contracting = materials;
    contracting[0].eigenstrain.head<3>().setConstant(-.005);
    const auto loaded = Thermoelastic::analyze_gcode(gcode, contracting, spacing, 0., 50000, 1, .05);
    CHECK(loaded.bed.equilibrium.elastic_energy_j > 0.);
    CHECK(loaded.bed.tensile_force_n > 0.);
    contracting[0].young_pa *= .5;
    const auto softer = Thermoelastic::analyze_gcode(gcode, contracting, spacing, 0., 50000, 1, .05);
    CHECK_THAT(softer.bed.equilibrium.elastic_energy_j,
        WithinAbs(loaded.bed.equilibrium.elastic_energy_j * .5, 1e-14));
    CHECK_THAT(softer.bed.tensile_force_n, WithinAbs(loaded.bed.tensile_force_n * .5, 1e-10));
    gcode.thermal_stress_mpa.assign(4, 123.f);
    CHECK_THROWS_AS(Thermoelastic::analyze_gcode(gcode, materials, spacing, 0., 50000, 4, .05,
        {}, [] { throw std::runtime_error("cancelled"); }), std::runtime_error);
    CHECK(gcode.thermal_stress_mpa.empty());
}

TEST_CASE("Sliced extrusion geometry can be assembled into a bonded mechanical mesh", "[ThermoelasticGCode]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"nozzle_diameter", "0.4"}, {"brim_type", "no_brim"}, {"skirt_loops", "0"}});
    Print print;
    Model model;
    Test::init_print({Test::cube(1.)}, print, model, config);
    GCodeProcessorResult gcode;
    REQUIRE_FALSE(Test::gcode(print, &gcode).empty());
    const std::vector<Thermoelastic::Voxel> materials{{{0,0,0}, 2.9e9, .35}};
    const auto analysis = Thermoelastic::analyze_gcode(gcode, materials, {.0001,.0001,.0001}, 0., 50000, 1, .05);
    CHECK_FALSE(analysis.mesh.elements.empty());
    CHECK(analysis.bed.contact_area_total_m2 > 0.);
    CHECK_FALSE(analysis.converged);
    CHECK(gcode.thermal_stress_mpa.empty());
}

TEST_CASE("Display subdivisions and seam markers do not change mechanical deposition", "[ThermoelasticGCode]")
{
    GCodeProcessorResult clean;
    clean.moves.resize(2);
    clean.moves[0].position = Eigen::Vector3f(0.f, 0.f, .2f);
    clean.moves[1] = clean.moves[0];
    clean.moves[1].position.x() = 1.f;
    clean.moves[1].type = EMoveType::Extrude;
    clean.moves[1].extrusion_role = erPerimeter;
    clean.moves[1].width = .4f;
    clean.moves[1].height = .2f;
    GCodeProcessorResult displayed;
    displayed = clean;
    auto internal = clean.moves[1];
    internal.internal_only = true;
    internal.position = Eigen::Vector3f(500.f, 500.f, 500.f);
    internal.extruder_id = 200;
    auto seam = internal;
    seam.internal_only = false;
    seam.type = EMoveType::Seam;
    displayed.moves.insert(displayed.moves.begin() + 1, {internal, seam});
    const std::vector<Thermoelastic::Voxel> materials{{{0,0,0}, 2.9e9, .35}};
    const Eigen::Vector3d spacing(.0002,.0002,.0001);
    const auto reference = Thermoelastic::analyze_gcode(clean, materials, spacing, 0., 50000, 4, .05);
    const auto result = Thermoelastic::analyze_gcode(displayed, materials, spacing, 0., 50000, 4, .05);
    REQUIRE(reference.converged);
    REQUIRE(result.converged);
    REQUIRE(result.mesh.nodes_m.size() == reference.mesh.nodes_m.size());
    CHECK(result.mesh.elements.size() == reference.mesh.elements.size());
    for (std::size_t i = 0; i < result.mesh.nodes_m.size(); ++i)
        CHECK_THAT((result.mesh.nodes_m[i] - reference.mesh.nodes_m[i]).norm(), WithinAbs(0., 1e-15));
    REQUIRE(displayed.thermal_stress_mpa.size() == displayed.moves.size());
    CHECK(displayed.thermal_stress_mpa[1] < 0.f);
    CHECK(displayed.thermal_stress_mpa[2] < 0.f);
    CHECK_THAT(displayed.thermal_stress_mpa.back(), WithinAbs(clean.thermal_stress_mpa.back(), 1e-8));

    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"filament_type", "ASA"}, {"chamber_temperature", "50"},
        {"nozzle_temperature", "265"}, {"curr_bed_type", "Textured PEI Plate"},
        {"textured_plate_temp", "110"}});
    Thermoelastic::AnalysisLimits limits;
    limits.max_nodes = 4;
    const auto configured = Thermoelastic::analyze_configured_gcode(displayed, config, limits);
    CHECK(configured.state == Thermoelastic::AnalysisState::BudgetExceeded);
    CHECK(configured.unsupported_filaments.empty());
    displayed.moves.erase(displayed.moves.begin(), displayed.moves.end() - 1);
    CHECK(Thermoelastic::analyze_configured_gcode(displayed, config).state ==
        Thermoelastic::AnalysisState::InvalidGeometry);
}
