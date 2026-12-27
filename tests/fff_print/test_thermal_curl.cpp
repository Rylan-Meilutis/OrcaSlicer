#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Machine.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/ThermalCurl.hpp"
#include "libslic3r/BedSurface.hpp"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace Slic3r;
using Catch::Matchers::WithinAbs;

namespace {
using State = ThermalCurl::Result::State;

DynamicPrintConfig abs_settings()
{
    auto cfg = DynamicPrintConfig::full_print_config();
    cfg.set_deserialize_strict({{"filament_type", "ABS"}, {"chamber_temperature", "45"},
        {"curr_bed_type", "High Temp Plate"}, {"hot_plate_temp", "85"},
        {"hot_plate_temp_initial_layer", "85"}, {"nozzle_temperature", "245"}});
    return cfg;
}

void strip(GCodeProcessorResult &data, unsigned layer, float z, int steps = 1, float y = 1.5f)
{
    GCodeProcessorResult::MoveVertex move;
    move.type = EMoveType::Travel;
    move.layer_id = layer;
    move.position = {0.f, y, z};
    data.moves.push_back(move);
    move.type = EMoveType::Extrude;
    move.extrusion_role = erSolidInfill;
    move.height = .2f;
    move.width = .45f;
    move.mm3_per_mm = .08f;
    move.temperature = 245.f;
    for (int i = 1; i <= steps; ++i) {
        move.time[0] = 20.f / steps;
        move.position.x() = 30.f * i / steps;
        data.moves.push_back(move);
    }
}
}

TEST_CASE("Bed work is measured at the footprint, independent of the thermal loads", "[ThermalCurl][BedType]")
{
    auto cfg = abs_settings();
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    const auto plain = ThermalCurl::analyze(data, cfg);
    REQUIRE(plain.state == State::Ready);
    REQUIRE_FALSE(plain.layers[0].bed_bond);
    BedSurface sheet;
    sheet.name = "Test sheet";
    sheet.materials["ABS"] = {0, 17.5};
    cfg.set_key_value(bed_surface_key, new ConfigOptionString(sheet.serialize()));
    REQUIRE(resolve_bed_surface(cfg));
    const auto measured = ThermalCurl::analyze(data, cfg);
    REQUIRE(measured.state == State::Ready);
    CHECK(plain.pull_n == measured.pull_n);
    CHECK(plain.stress_mpa == measured.stress_mpa);
    const auto &layer = measured.layers.front();
    REQUIRE(layer.bed_bond);
    CHECK(layer.bed_bond->measured_j_m2 == 17.5);
    CHECK_THAT(layer.bed_bond->stored_j_m2,
               WithinAbs(1000. * .2 * layer.peak_mpa * layer.peak_mpa / (2. * 2650.), 1.e-5));
    REQUIRE(measured.cooldown.bed_bond);
    CHECK(measured.cooldown.bed_bond->stored_j_m2 >= layer.bed_bond->stored_j_m2);
}

TEST_CASE("Thermal column matches the implicit heat balance and an equilibrated strip", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    const auto cfg = abs_settings();
    const auto result = ThermalCurl::analyze(data, cfg);
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.layers.size() == 1);
    REQUIRE(result.stress_mpa.size() == 11);
    REQUIRE(result.pull_n.size() == 11);
    // One nominal column: volume .24 mm³, footprint 1.2 mm². The end
    // exposes three additional faces. The layer heat is added at t = 10 s.
    const double c = .24 * 1050. * 2080.e-9 / 10.;
    const double g_bed = 1.2 * .1777e-3 / .1;
    const double g_air = (1.2 + (3. + 3. + .4) * .2) * 10.e-6;
    const double t = (245. * c + 85. * g_bed + 45. * g_air) / (c + g_bed + g_air);
    const double stress = 2650. * 100.8e-6 * (94. - t);
    REQUIRE(stress > 0.);
    CHECK_THAT(result.stress_mpa[1], WithinAbs(stress, 1.e-5));
    REQUIRE(result.pull_n[1] > 0.f);
    CHECK_THAT(result.pull_n[1], WithinAbs(result.pull_n.back(), 1.e-6));
    CHECK(result.pull_n[5] < result.pull_n[1] * .001);
    CHECK(result.pull_n[0] < 0.f);
    CHECK(result.stress_mpa[0] < 0.f);
    CHECK(result.peak.layer == 1);
    CHECK(result.peak.time_s == 20.);
    CHECK_FALSE(result.partial);
    CHECK_FALSE(result.estimated_chamber);
    CHECK_FALSE(result.estimated_timing);
}

TEST_CASE("A narrower facing layer leaves the shoulder or soffit exchanging heat with chamber air", "[ThermalCurl]")
{
    const bool rib_above = GENERATE(true, false);
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    strip(data, 1, .4f, 10);
    for (auto &move : data.moves) {
        if (move.type != EMoveType::Extrude) continue;
        move.time[0] = 12.f;
        if (bool(move.layer_id) != rib_above) {
            move.mm3_per_mm = .6f;
            move.width = 3.f;
        }
    }
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"hot_plate_temp", "60"}, {"hot_plate_temp_initial_layer", "60"}});
    ThermalCurl::Limits limits;
    limits.band_mm = .2;
    const auto result = ThermalCurl::analyze(data, cfg, limits);
    REQUIRE(result.state == State::Ready);

    // Independent two-node energy balance for an end column at t=240 s.
    // Each sheet occupies a 3 mm run and their overlap is the 0.4 mm rib.
    const double bottom = rib_above ? 9. : 1.2, top = rib_above ? 1.2 : 9.;
    const double c = .2 * 1050. * 2080.e-9 / 60.;
    const double bed = bottom * .1777e-3 / .1, contact = 1.2 * .1777e-3 / .2;
    const double bottom_side = (6. + bottom / 3.) * .2, top_side = (6. + top / 3.) * .2;
    double temp = 245.;
    const double initial_air = (bottom_side + bottom) * 1.e-5;
    for (int i = 0; i < 2; ++i)
        temp = (c * bottom * temp + 60. * bed + 45. * initial_air) / (c * bottom + bed + initial_air);
    const double b_air = (bottom_side + bottom - 1.2) * 1.e-5;
    const double t_air = (top_side + top + top - 1.2) * 1.e-5;
    const double a = c * bottom + bed + contact + b_air, b = c * top + contact + t_air;
    const double p = c * bottom * temp + 60. * bed + 45. * b_air, q = c * top * 245. + 45. * t_air;
    const double surface = (a * q + p * contact) / (a * b - contact * contact);
    REQUIRE(surface < 94.);
    CHECK_THAT(result.stress_mpa.back(), WithinAbs(2650. * 100.8e-6 * (94. - surface), 1.e-5));
}

TEST_CASE("The footprint resolves both pulling edges within one long extrusion", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    const auto result = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.map_cols == 10);
    REQUIRE(result.map_rows == 1);
    CHECK(result.map_pitch_mm == result.pitch_mm);
    for (const auto *map : {&result.layers.front(), &result.cooldown}) {
        REQUIRE(map->footprint.size() == 10);
        CHECK(map->footprint.front().peak_pull_n > 0.f);
        CHECK_THAT(map->footprint.front().peak_pull_n, WithinAbs(map->footprint.back().peak_pull_n, 1.e-6));
        CHECK(map->footprint[5].peak_pull_n < .001 * map->footprint.front().peak_pull_n);
        CHECK_THAT(map->footprint.front().peak_pull_n, WithinAbs(map->peak_pull_n, 1.e-6));
    }
}

TEST_CASE("A non-planar road deposits its full XYZ volume across band boundaries", "[ThermalCurl]")
{
    const int steps = GENERATE(1, 60);
    const bool up = GENERATE(true, false);
    GCodeProcessorResult data;
    strip(data, 0, .2f, steps);
    for (auto &move : data.moves)
        move.position.z() += .5f * (up ? move.position.x() : 30.f - move.position.x());
    const auto result = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(result.state == State::Ready);
    CHECK_THAT(result.deposited_mm3, WithinAbs(.08 * std::hypot(30., 15.), 1.e-6));
}

TEST_CASE("Thermal preview resolves a variable-height course on a level support interface", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    for (auto &move : data.moves) move.extrusion_role = erSupportMaterialInterface;
    strip(data, 1, .3f, 10);
    for (auto &move : data.moves) {
        if (move.layer_id == 0 || move.type != EMoveType::Extrude) continue;
        move.position.z() += move.position.x() / 100.f;
        const double h = .1 + move.position.x() / 100.;
        move.deposition_design_heights = std::array<double, 2>{h - .03, h};
        move.deposition_design_width = .45f;
    }
    const auto cfg = abs_settings();
    const auto result = ThermalCurl::analyze(data, cfg);
    REQUIRE(result.state == State::Ready);
    CHECK_THAT(result.deposited_mm3, WithinAbs(.08 * std::hypot(30., .3), 1.e-6));
    CHECK(result.sampled_paths == 20);
    for (size_t i = 12; i < data.moves.size(); ++i) {
        CHECK(result.support_curl_per_m[i] >= 0.f);
        CHECK(result.pull_n[i] < 0.f);
    }
    const auto preview = ThermalCurl::prepare_preview(data, cfg)({}, {});
    CHECK(preview.stress_mpa == result.stress_mpa);
    CHECK(preview.support_curl_per_m == result.support_curl_per_m);
}

TEST_CASE("Layer readouts follow source moves across empty layers and repeated layer numbers", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    data.moves.emplace_back(); // startup, not a printed layer
    strip(data, 2, .2f);
    strip(data, 6, .4f);
    strip(data, 2, .2f, 1, 13.5f);
    const auto result = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.layers.size() == 3);
    CHECK_FALSE(result.layer_at_move(0));
    CHECK(result.layer_at_move(1) == &result.layers[0]);
    CHECK(result.layer_at_move(2) == &result.layers[0]);
    CHECK(result.layer_at_move(3) == &result.layers[1]);
    CHECK(result.layer_at_move(6) == &result.layers[2]);
    CHECK_FALSE(result.layer_at_move(7));
    CHECK(result.layers[0].has_bed_load);
}

TEST_CASE("Bed demand matches a shear-flexible strip at uniform temperature", "[ThermalCurl]")
{
    // Exactly solvable reference: a 30 mm bar of height H is cooled to
    // 65 C uniformly. End moment is zero, base displacement is zero.
    // Rotation is proportional to sinh((x-L/2)/ell). Its integral gives
    // the end reaction on the first two segments, averaged at the grid node.
    const unsigned layers = GENERATE(1u, 10u, 40u);
    const double h = .2 * layers;
    GCodeProcessorResult data;
    for (unsigned i = 0; i < layers; ++i) strip(data, i, .2f * (i + 1), 10);
    for (auto &m : data.moves)
        if (m.type == EMoveType::Extrude) m.time[0] = 1.e8f; // equilibrate
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"chamber_temperature", "65"}, {"hot_plate_temp", "65"},
                                {"hot_plate_temp_initial_layer", "65"}});
    const auto result = ThermalCurl::analyze(data, cfg);
    REQUIRE(result.state == State::Ready);
    const double ell = h * std::sqrt(2.7 / 3.);
    const double stress = 2650. * 100.8e-6 * (94. - 65.);
    const double moment = stress * (.24 * layers) * (.5 * h);
    const double edge = moment * (1. - std::cosh(9. / ell) / std::cosh(15. / ell)) / 18.;
    CHECK_THAT(result.pull_n.back(), WithinAbs(edge, edge * .0001));
}

TEST_CASE("Deposition history resolves upward curvature without borrowing a bed reaction", "[ThermalCurl]")
{
    const double band = GENERATE(.2, 1.);
    const float base = GENERATE(1.f, 21.f);
    CAPTURE(band, base);
    ThermalCurl::Limits limits;
    limits.band_mm = band;
    auto cfg = abs_settings();
    GCodeProcessorResult data;
    // Two equal plies in free air, held flat during deposition. Let each
    // equilibrate to 45 C before adding the next. No temperature gradient
    // survives; the upper ply was deposited on a shorter lower ply.
    strip(data, 0, base + .2f);
    data.moves.back().time[0] = 1.e6f;
    strip(data, 1, base + .4f);
    data.moves.back().time[0] = 1.e6f;
    const auto trace = ThermalCurl::analyze(data, cfg, limits);
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.pull_n[1] < 0.f);
    CHECK(trace.pull_n[3] < 0.f);
    // Equal-modulus bilayer: k=3 delta_strain/(4 ply_thickness).
    const double expected = 1000. * .75 * 100.8e-6 * (94. - 45.) / .2;
    CHECK_THAT(trace.printing_curl_per_m[1], WithinAbs(expected, .02));
    CHECK_THAT(trace.printing_curl_per_m[3], WithinAbs(expected, .02));
    CHECK(trace.cooling_curl_per_m[1] >= trace.printing_curl_per_m[1] - .02);
    CHECK(trace.support_curl_per_m[1] < 0.f);
    CHECK(trace.peak_stress_mpa[1] >= trace.stress_mpa[1]);
    CHECK(trace.peak_stress_mpa[3] >= trace.stress_mpa[3]);

    // Simultaneous cooling does not generate bending in a homogeneous slab.
    for (auto &move : data.moves) move.layer_id = 0;
    const auto single = ThermalCurl::analyze(data, cfg, limits);
    REQUIRE(single.state == State::Ready);
    CHECK_THAT(single.printing_curl_per_m[1], WithinAbs(0., .005));
    CHECK_THAT(single.printing_curl_per_m[3], WithinAbs(0., .005));
}

TEST_CASE("A detachable HIPS interface has heat and stress but no rigid load path", "[ThermalCurl]")
{
    const auto [gap, dy] = GENERATE(table<float, float>({{0.f, 0.f}, {.2f, 0.f}, {0.f, 1.2f}}));
    CAPTURE(gap, dy);
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"filament_type", "ABS;HIPS"}, {"chamber_temperature", "45;45"}});
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    auto &hip = data.moves.back();
    hip.extrusion_role = erSupportMaterialInterface;
    hip.extruder_id = 1;
    for (int j = 0; j < 4; ++j) {
        strip(data, j + 1, .4f + gap + .2f * j, 1, 1.5f + dy);
        data.moves.back().time[0] = 300.f; // Cool through the locking range between passes.
    }
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.stress_mpa[1] >= 0.f);
    CHECK(trace.peak_stress_mpa[1] > 0.f);
    CHECK(trace.stress_mpa[3] >= 0.f);
    CHECK(trace.pull_n[3] < 0.f);
    CHECK(trace.cooldown_pull_n[3] < 0.f);
    CHECK(trace.printing_curl_per_m[3] >= 0.f);
    if (gap == 0.f && dy == 0.f) {
        CHECK(trace.support_curl_per_m[3] > 0.f);
        CHECK_THAT(trace.support_curl.z_mm, WithinAbs(.2, .00001));
        CHECK(trace.support_p90_per_m > 0.);
        CHECK(trace.support_p90_per_m <= trace.support_curl.value + 1.e-5);
        REQUIRE(trace.support_curl.footprint.size() == size_t(trace.map_cols) * trace.map_rows);
        CHECK_THAT(*std::max_element(trace.support_curl.footprint.begin(), trace.support_curl.footprint.end()),
                   WithinAbs(trace.support_curl.value, .0001));
    } else {
        CHECK(trace.support_curl_per_m[3] < 0.f);
        CHECK(trace.support_curl.value < 0.);
        CHECK(trace.support_p90_per_m < 0.);
        CHECK(trace.support_curl.footprint.empty());
    }
}

TEST_CASE("Only overlapping diagonal roads on the underside sample the support contact", "[ThermalCurl]")
{
    // A 1 mm shift in Y separates these parallel 0.45 mm beads by 0.71 mm
    // along their normal. Their axis-aligned boxes overlap in a 3 mm cell.
    const float offset = GENERATE(0.f, 1.f);
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    data.moves.back().extrusion_role = erSupportMaterialInterface;
    for (unsigned i = 1; i <= 8; ++i)
        strip(data, i, .2f * (i + 1), 1, 1.5f + offset);
    for (auto &move : data.moves)
        move.position.y() += move.position.x();
    const auto trace = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(trace.state == State::Ready);
    CHECK((trace.support_curl_per_m[3] >= 0.f) == (offset == 0.f));
    CHECK((trace.support_p90_per_m >= 0.) == (offset == 0.f));
    for (size_t i = 5; i < data.moves.size(); i += 2) {
        CHECK(trace.stress_mpa[i] >= 0.f);
        CHECK(trace.support_curl_per_m[i] < 0.f);
    }
    ThermalCurl::Limits budget;
    budget.max_contact_checks = 1;
    const auto limited = ThermalCurl::analyze(data, abs_settings(), budget);
    CHECK(limited.state == State::BudgetExceeded);
    CHECK(limited.support_curl_per_m.empty());
}

TEST_CASE("A long dwell equilibrates a detachable interface with the bed", "[ThermalCurl]")
{
    const float gap = GENERATE(0.f, .2f);
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"filament_type", "ABS;HIPS"}, {"chamber_temperature", "45;45"}});
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    for (auto &move : data.moves) {
        move.extrusion_role = erSupportMaterialInterface;
        move.extruder_id = 1;
    }
    strip(data, 1, .4f + gap, 10);
    data.moves.back().time[0] = 1.e6f;
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);

    // Interior 3 x 0.4 mm cell, 0.2 mm plies. Thermal resistances
    // of the two half-thicknesses add in series across the contact.
    const double bed = 1.2 * .00016 / .1;
    const double joint = gap == 0.f ? 1.2 / (.1 / .00016 + .1 / .0001777) : 0.;
    const double side = 2. * 3. * .2 * 1.e-5;
    const double top = side + 1.2 * 1.e-5;
    const double support = 45. + 40. * bed / (bed + side + joint * top / (joint + top));
    const double model = 45. + (support - 45.) * joint / (joint + top);
    CHECK_THAT(trace.stress_mpa[16], WithinAbs(2650. * 100.8e-6 * (94. - model), .002));
    CHECK(trace.pull_n[16] < 0.f);
}

TEST_CASE("Thermal curl trace on an exported print", "[.ThermalCurlProject]")
{
    const char *path = std::getenv("ORCA_THERMAL_CURL_GCODE");
    if (!path) SKIP("Set ORCA_THERMAL_CURL_GCODE to a local exported G-code file");
    auto cfg = DynamicPrintConfig::full_print_config();
    cfg.load_from_gcode_file(path, ForwardCompatibilitySubstitutionRule::EnableSilent);
    ThermalCurl::Limits limits;
    if (const char *pitch = std::getenv("ORCA_THERMAL_CURL_PITCH")) limits.pitch_mm = std::stod(pitch);
    if (const char *band = std::getenv("ORCA_THERMAL_CURL_BAND")) limits.band_mm = std::stod(band);
    if (std::getenv("ORCA_THERMAL_CURL_REFINED")) limits.max_band_steps = 150000000;
    if (const char *air = std::getenv("ORCA_THERMAL_CURL_AIR"))
        cfg.set_deserialize_strict({{"chamber_temperature", air}});
    if (const char *hold = std::getenv("ORCA_THERMAL_CURL_HOLD"))
        cfg.set_deserialize_strict({{"warp_chamber_half_time", hold}});
    if (const char *radius = std::getenv("ORCA_THERMAL_CURL_RADIUS"))
        cfg.set_deserialize_strict("warp_part_fan_radius", radius);
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(false));
    processor.process_file(path);
    auto &data = processor.result();
    // The what-if run changes explicit operating targets as well as the
    // config fallback. Never rewrite the user's source G-code.
    if (const char *air = std::getenv("ORCA_THERMAL_CURL_AIR"))
        for (auto &target : data.temperature_targets)
            if (target.chamber && *target.chamber > 0.f) target.chamber = std::stof(air);
    const auto result = ThermalCurl::analyze(data, cfg, limits);
    std::cout << "Moves=" << data.moves.size() << " state=" << int(result.state)
              << " partial=" << result.partial << " estimated timing=" << result.estimated_timing
              << " assumed air=" << result.estimated_chamber << " circulation=" << result.used_circulation
              << " timed dock seconds=" << result.timed_dock_s << '\n';
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.pull_n.size() == data.moves.size());
    struct Coverage { size_t moves = 0, stress = 0, bed = 0, cooldown = 0, bend = 0, contacts = 0; };
    std::map<std::pair<int, int>, Coverage> coverage;
    std::map<unsigned, std::pair<double, double>> walls;
    Eigen::Vector3f last = Eigen::Vector3f::Zero();
    for (size_t i = 0; i < data.moves.size(); ++i) {
        const auto &m = data.moves[i];
        if (m.internal_only || m.type == EMoveType::Seam) continue;
        const auto from = last;
        last = m.position;
        if (m.type != EMoveType::Extrude) continue;
        auto &c = coverage[{int(m.extruder_id), int(m.extrusion_role)}];
        ++c.moves;
        c.stress += result.stress_mpa[i] >= 0;
        c.bed += result.pull_n[i] >= 0;
        c.cooldown += result.cooldown_pull_n[i] >= 0;
        c.bend += result.printing_curl_per_m[i] >= 0;
        c.contacts += result.support_curl_per_m[i] >= 0;
        if (m.extrusion_role == erExternalPerimeter && result.stress_mpa[i] >= 0.) {
            const double length = (last - from).norm();
            auto &wall = walls[m.layer_id];
            wall.first += result.stress_mpa[i] * length;
            wall.second += length;
        }
        if (result.stress_mpa[i] < 0 && c.moves - c.stress < 6)
            std::cout << "sample missing: move=" << i << " role=" << int(m.extrusion_role)
                      << " dxy=" << (last - from).head<2>().norm() << " z=" << last.z() << '\n';
    }
    for (const auto &[key, c] : coverage)
        std::cout << "coverage T" << key.first << " role=" << key.second << " paths=" << c.moves
                  << " stress=" << c.stress << " bed=" << c.bed << " cooldown=" << c.cooldown
                  << " bend=" << c.bend << " contacts=" << c.contacts << '\n';
    for (const auto &[layer, values] : walls)
        if (values.second > 0.)
            std::cout << "wall layer " << layer << " mean stress " << values.first / values.second << '\n';
    const auto peak = [](const char *field, const ThermalCurl::Result::Peak &p) {
        std::cout << "peak " << field << "=" << p.value << " layer=" << p.layer << " xyz="
                  << p.x_mm << "," << p.y_mm << "," << p.z_mm << '\n';
    };
    peak("stress", result.peak_stress);
    peak("bend", result.printing_curl);
    peak("cooling", result.cooling_curl);
    peak("above support", result.support_curl);
    std::cout << "peak support P90=" << result.support_p90_per_m << " sampled=" << result.sampled_paths
              << "/" << result.eligible_paths << '\n';
    auto report = [](const char *name, const ThermalCurl::Observation &r) {
        std::cout << name << " layer=" << r.layer << " z=" << r.height_mm << " t=" << r.time_s
                  << " bed=" << r.bed_c << " chamber=" << r.chamber_c << " MPa=" << r.peak_mpa
                  << " N=" << r.peak_pull_n << " x=" << r.x_mm << " y=" << r.y_mm << '\n';
    };
    for (const auto &obs : result.layers) report("layer", obs);
    report("peak", result.peak);
    report("cool", result.cooldown);
    if (result.slower_cooldown) report("slow", *result.slower_cooldown);
    if (const char *duration = std::getenv("ORCA_THERMAL_CURL_MATCH_MINUTES")) {
        ThermalCurl::CoolingTrial trial;
        trial.matched_cooldown_minutes = std::stod(duration);
        const auto other = ThermalCurl::prepare_preview(data, cfg, limits, trial)({}, {});
        REQUIRE(other.state == State::Ready);
        CHECK_THAT(other.cooldown_final_air_c, WithinAbs(result.cooldown_final_air_c, 1.e-6));
        CHECK_THAT(other.cooldown_final_bed_c, WithinAbs(result.cooldown_final_bed_c, 1.e-6));
        CHECK(other.peak.peak_pull_n == result.peak.peak_pull_n);
        report("matched", other.cooldown);
    }
}

TEST_CASE("Thermal loads track chamber air, separate cooldown rates and part fan", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (unsigned i = 0; i < 40; ++i) strip(data, i, float(i + 1) * .2f, 10);
    auto cfg = abs_settings();
    const auto still = ThermalCurl::analyze(data, cfg);
    REQUIRE(still.state == State::Ready);
    REQUIRE(still.layers.size() == 40);
    CHECK(still.layers.back().peak_pull_n > still.layers.front().peak_pull_n);
    CHECK(still.cooldown.peak_pull_n > still.layers.back().peak_pull_n);
    const double dt = still.cooldown.time_s - still.layers.back().time_s;
    CHECK_THAT(still.cooldown.bed_c, WithinAbs(20. + 65. * std::exp2(-dt / 600.), 1.e-8));
    CHECK_THAT(still.cooldown.chamber_c, WithinAbs(20. + 25. * std::exp2(-dt / 1200.), 1.e-8));
    CHECK(still.cooldown_pull_n.back() > still.pull_n.back());
    REQUIRE(still.slower_cooldown.has_value());
    CHECK(still.slower_half_time_minutes == 40.);
    cfg.set_deserialize_strict({{"warp_chamber_half_time", "40"}});
    const auto slow = ThermalCurl::analyze(data, cfg);
    REQUIRE(slow.state == State::Ready);
    CHECK_THAT(still.slower_cooldown->peak_pull_n, WithinAbs(slow.cooldown.peak_pull_n, 1.e-9));
    CHECK(still.cooldown.peak_pull_n > slow.cooldown.peak_pull_n);
    CHECK(still.pull_n == slow.pull_n);
    CHECK(still.stress_mpa == slow.stress_mpa);

    cfg.set_deserialize_strict({{"warp_chamber_half_time", "0"}, {"warp_bed_half_time", "0"}});
    const auto held = ThermalCurl::analyze(data, cfg);
    REQUIRE(held.state == State::Ready);
    CHECK(held.cooldown.peak_pull_n < still.cooldown.peak_pull_n);
    CHECK(held.cooldown.bed_c == 85.);
    CHECK(held.cooldown.chamber_c == 45.);
    CHECK(held.pull_n == still.pull_n);
    CHECK_FALSE(held.slower_cooldown.has_value());

    cfg.set_deserialize_strict({{"chamber_temperature", "65"}});
    const auto warm = ThermalCurl::analyze(data, cfg);
    REQUIRE(warm.state == State::Ready);
    CHECK(warm.peak.peak_pull_n < held.peak.peak_pull_n);
    CHECK(warm.cooldown.peak_pull_n < held.cooldown.peak_pull_n);
    cfg.set_deserialize_strict({{"warp_chamber_convection", "40"}});
    const auto mixed = ThermalCurl::analyze(data, cfg);
    REQUIRE(mixed.state == State::Ready);
    CHECK(mixed.peak.peak_pull_n > warm.peak.peak_pull_n);
    for (auto &m : data.moves) m.fan_speed = 100.f;
    const auto fan = ThermalCurl::analyze(data, cfg);
    REQUIRE(fan.state == State::Ready);
    CHECK(fan.peak.peak_pull_n > mixed.peak.peak_pull_n);
    cfg.set_deserialize_strict({{"warp_cooldown_minutes", "0"}});
    const auto immediate = ThermalCurl::analyze(data, cfg);
    REQUIRE(immediate.state == State::Ready);
    CHECK(immediate.cooldown_pull_n.empty());
    CHECK(immediate.stress_mpa == fan.stress_mpa);
    CHECK_FALSE(immediate.slower_cooldown.has_value());
}

TEST_CASE("Moving a part or splitting a line does not change the thermal demand", "[ThermalCurl]")
{
    const auto cfg = abs_settings();
    GCodeProcessorResult a, b;
    for (unsigned layer = 0; layer < 20; ++layer) {
        strip(a, layer, (layer + 1) * .2f);
        strip(b, layer, (layer + 1) * .2f, 60);
    }
    for (auto &m : b.moves) {
        m.position.x() += 113.75f;
        m.position.y() -= 5.125f;
    }
    const auto first = ThermalCurl::analyze(a, cfg);
    const auto moved = ThermalCurl::analyze(b, cfg);
    REQUIRE(first.state == State::Ready);
    REQUIRE(moved.state == State::Ready);
    REQUIRE(first.layers.size() == moved.layers.size());
    for (size_t i = 0; i < first.layers.size(); ++i) {
        CHECK_THAT(first.layers[i].peak_pull_n, WithinAbs(moved.layers[i].peak_pull_n, 1.e-6));
        CHECK_THAT(first.layers[i].peak_mpa, WithinAbs(moved.layers[i].peak_mpa, 1.e-6));
    }
    CHECK_THAT(first.cooldown.peak_pull_n, WithinAbs(moved.cooldown.peak_pull_n, 1.e-6));
    CHECK_THAT(first.peak.y_mm, WithinAbs(moved.peak.y_mm + 5.125, 1.e-6));
}

TEST_CASE("Only declared fans affect chamber heat transfer; fan commands are weighted by time", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (unsigned layer = 0; layer < 20; ++layer) strip(data, layer, (layer + 1) * .2f, 10);
    data.temperature_targets.resize(2);
    auto &on = data.temperature_targets[1];
    on.fan_p2 = on.fan_p3 = on.fan_p6 = 1.f;
    for (auto &m : data.moves)
        if (m.position.x() > 15.f) m.temperature_targets_id = 1;
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"auxiliary_fan", "0"}, {"support_air_filtration", "0"},
                                {"support_rme_indx_dock_fan_cooldown", "0"}});
    const auto still = ThermalCurl::analyze(data, cfg);
    REQUIRE(still.state == State::Ready);
    REQUIRE_FALSE(still.used_circulation);
    const auto fan = GENERATE("auxiliary_fan", "support_air_filtration", "support_rme_indx_dock_fan_cooldown");
    cfg.set_deserialize_strict(fan, "1");
    const auto forced = ThermalCurl::analyze(data, cfg);
    REQUIRE(forced.state == State::Ready);
    CHECK(forced.used_circulation);
    CHECK(forced.peak.peak_pull_n > still.peak.peak_pull_n);
    cfg.set_deserialize_strict({{"warp_chamber_convection", "15"}, {"warp_fan_convection", "15"}});
    const auto mean = ThermalCurl::analyze(data, cfg);
    REQUIRE(mean.state == State::Ready);
    CHECK_FALSE(mean.used_circulation);
    CHECK(mean.pull_n == forced.pull_n);
    on.chamber = 60.f;
    const auto hotter = ThermalCurl::analyze(data, cfg);
    REQUIRE(hotter.state == State::Ready);
    CHECK(hotter.layers.back().chamber_c == 60.);
    CHECK(hotter.peak.peak_pull_n < mean.peak.peak_pull_n);
}

TEST_CASE("A second dock park restarts the timer without double-counting or editing PWM", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    data.temperature_targets.resize(3);
    for (unsigned i = 0; i < 3; ++i) {
        auto &target = data.temperature_targets[i];
        target.dock_automatic = target.dock_pwm_unknown = true;
        target.dock_cooldown_s = 30;
        target.dock_park_id = i;
    }
    for (unsigned i = 0; i < 5; ++i) {
        strip(data, i, (i + 1) * .2f);
        data.moves.back().temperature_targets_id = std::min(i, 2u);
        data.moves[data.moves.size() - 2].temperature_targets_id = std::min(i, 2u);
    }
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("support_rme_indx_dock_fan_cooldown", "1");
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.used_circulation);
    CHECK(trace.unknown_dock_duty); // Startup before the first known park.
    CHECK(trace.timed_dock_s == 50.); // [20, 50] and [40, 70] overlap.
    CHECK(ThermalCurl::prepare_preview(data, cfg)({}, {}).pull_n == trace.pull_n);
    ThermalCurl::CoolingTrial trial;
    trial.ignore_enclosure_fans = true;
    const auto still = ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {});
    REQUIRE(still.state == State::Ready);
    CHECK(still.timed_dock_s == 0.);
    CHECK_FALSE(still.used_circulation);
    // The timer is active on layers 2 and 3, not during the cooldown
    // after layer 5. A long cooldown can erase the temperature difference.
    REQUIRE(still.layers.size() == 5);
    REQUIRE(trace.layers.size() == 5);
    CHECK(still.layers[0].peak_mpa == trace.layers[0].peak_mpa);
    CHECK(still.layers[1].peak_mpa < trace.layers[1].peak_mpa);
    CHECK(still.layers[2].peak_pull_n < trace.layers[2].peak_pull_n);
}

TEST_CASE("Local part cooling follows neighboring TPU and support roads, not the whole layer", "[ThermalCurl]")
{
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"filament_type", "ABS;TPU"}, {"warp_part_fan_radius", "6"}});
    const auto run = [&](float y, float fan, int steps, ExtrusionRole role, float z = 4.2f) {
        GCodeProcessorResult data;
        for (int i = 0; i < 20; ++i) strip(data, i, (i + 1) * .2f);
        const auto begin = data.moves.size();
        strip(data, 20, z, steps, y);
        for (size_t i = begin; i < data.moves.size(); ++i) {
            auto &m = data.moves[i];
            m.fan_speed = fan;
            m.extruder_id = 1;
            if (m.type == EMoveType::Extrude) m.extrusion_role = role;
        }
        return ThermalCurl::analyze(data, cfg);
    };
    const auto role = GENERATE(erSolidInfill, erSupportMaterialInterface);
    const auto still = run(4.5f, 0.f, 1, role);
    const auto near = run(4.5f, 78.f, 1, role);
    const auto split = run(4.5f, 78.f, 12, role);
    REQUIRE(near.state == State::Ready);
    REQUIRE(near.used_part_fan);
    CHECK(near.layers.back().peak_pull_n > still.layers.back().peak_pull_n);
    CHECK(near.deposited_mm3 == still.deposited_mm3);
    CHECK_THAT(near.layers.back().peak_pull_n, WithinAbs(split.layers.back().peak_pull_n, 1.e-6));
    for (const auto &outside : {run(12.f, 78.f, 1, role), run(1.5f, 78.f, 1, role, 12.f),
                                run(4.5f, 78.f, 1, erWipeTower)}) {
        REQUIRE(outside.state == State::Ready);
        CHECK_FALSE(outside.used_part_fan);
        CHECK(outside.layers.back().peak_pull_n == still.layers.back().peak_pull_n);
    }
    cfg.set_deserialize_strict("warp_part_fan_radius", "0");
    const auto off = run(4.5f, 78.f, 1, role);
    CHECK_FALSE(off.used_part_fan);
    CHECK(off.cooldown_pull_n == still.cooldown_pull_n);
}

TEST_CASE("Thermal coverage excludes service paths, unknown resins and unsupported columns", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    strip(data, 1, .4f, 1, 14.f);
    strip(data, 2, .6f, 1, 30.f);
    strip(data, 3, .8f, 1, 50.f);
    data.moves[5].extrusion_role = erSupportMaterial;
    data.moves[7].extruder_id = 1;
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"filament_type", "ABS;TPU"}, {"chamber_temperature", "0"},
                                {"warp_ambient_temperature", "28"}});
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.partial);
    CHECK(trace.estimated_chamber);
    CHECK(trace.layers.back().time_s == 80.);
    CHECK(trace.layers.back().chamber_c == 28.);
    REQUIRE(trace.pull_n.size() == 8);
    CHECK(trace.pull_n[1] > 0.f);
    CHECK(trace.stress_mpa[3] >= 0.f);
    CHECK(trace.pull_n[3] < 0.f);
    CHECK(trace.cooldown_pull_n[3] < 0.f);
    // An elevated support still cools, but cannot borrow a bed contact.
    CHECK(trace.stress_mpa[5] >= 0.f);
    CHECK(trace.pull_n[5] < 0.f);
    CHECK(trace.cooldown_pull_n[5] < 0.f);
    CHECK(trace.stress_mpa[7] < 0.f);
    CHECK(trace.pull_n[7] < 0.f);
    CHECK(trace.cooldown_pull_n[7] < 0.f);
    cfg.set_deserialize_strict("filament_type", "TPU");
    CHECK(ThermalCurl::analyze(data, cfg).state == State::NoMaterial);
}

TEST_CASE("One dense layer retains the cooling history of its earlier roads", "[ThermalCurl][HullLine]")
{
    const auto role = GENERATE(erSolidInfill, erInternalBridgeInfill);
    const bool reverse = GENERATE(false, true);
    GCodeProcessorResult data;
    // Same symmetric layout in both directions. After deposition the first
    // road has had time to cool; the last one has only just been laid down.
    for (int i = 0; i < 12; ++i) {
        strip(data, 0, .2f, 1, 1.5f + 3.f * (reverse ? 11 - i : i));
        data.moves.back().extrusion_role = role;
    }
    const auto cfg = abs_settings();
    const auto result = ThermalCurl::analyze(data, cfg);
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.layers.size() == 1);
    CHECK_THAT(result.layers.front().time_s, WithinAbs(240., 1.e-6));
    CHECK_THAT(result.deposited_mm3, WithinAbs(28.8, 1.e-5));
    REQUIRE(result.stress_mpa.size() == data.moves.size());
    CHECK(result.stress_mpa[1] > result.stress_mpa.back());
    CHECK(result.stress_mpa.back() >= 0.f);
    CHECK(result.layer_at_move(23) == &result.layers.front());
}

TEST_CASE("Common filament previews use the appropriate restrained-stress reference", "[ThermalCurl]")
{
    const auto [type, k, capacity, modulus, alpha, lock] = GENERATE(
        std::make_tuple("PLA", .13e-3, .002232, 2800., 41.e-6, 57.),
        std::make_tuple("PETG", .196e-3, .196e-3 / .091, 2100., 51.e-6, 80.),
        std::make_tuple("PC", .2902e-3, .2902e-3 / .159, 2130., 49.19e-6, 142.53));
    CAPTURE(type);
    GCodeProcessorResult data;
    strip(data, 0, .2f, 10);
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"filament_type", type}, {"hot_plate_temp_initial_layer", "40"},
                                {"hot_plate_temp", "40"}, {"chamber_temperature", "20"}});
    const auto result = ThermalCurl::prepare_preview(data, cfg)({}, {});
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.stress_mpa.size() == 11);
    const double c = .24 * capacity / 10.;
    const double bed = 1.2 * k / .1;
    const double air = (1.2 + (3. + 3. + .4) * .2) * 10.e-6;
    const double temperature = (245. * c + 40. * bed + 20. * air) / (c + bed + air);
    CHECK_THAT(result.stress_mpa[1], WithinAbs(modulus * alpha * (lock - temperature), 1.e-5));
    CHECK(result.pull_n[1] > 0.f);
}

TEST_CASE("Different reference resins share a thermal band without sharing a stress law", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("filament_type", "PLA;PETG;PC;ASA;ABS;Other");
    for (unsigned i = 0; i < 6; ++i) {
        strip(data, 0, .2f, 1, 1.f + .2f * i);
        data.moves.back().extruder_id = i;
    }
    const auto result = ThermalCurl::analyze(data, cfg);
    REQUIRE(result.state == State::Ready);
    REQUIRE(result.stress_mpa.size() == 12);
    CHECK(result.partial);
    CHECK_THAT(result.deposited_mm3, WithinAbs(5. * 30. * .08, 1.e-5));
    // At this bed temperature the PLA and PETG references are both above
    // their lock point. PC still contracts, even though they share cells.
    CHECK(result.stress_mpa[1] == 0.f);
    CHECK(result.stress_mpa[3] == 0.f);
    CHECK(result.stress_mpa[5] > 0.f);
    CHECK(result.stress_mpa[11] < 0.f);
}

TEST_CASE("Startup time precedes the first road and a preview owns only its input", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    auto cfg = abs_settings();
    const auto normal = ThermalCurl::analyze(data, cfg);
    data.moves.front().time[0] = 720.f;
    const auto delayed = ThermalCurl::analyze(data, cfg);
    REQUIRE(delayed.state == State::Ready);
    CHECK(delayed.layers.front().time_s == 740.);
    CHECK(delayed.stress_mpa == normal.stress_mpa);
    CHECK(delayed.pull_n == normal.pull_n);
    data.temperature_targets.resize(1);
    data.temperature_targets[0].chamber = 52.f;
    data.temperature_targets[0].fan_p6 = 1.f;
    data.temperature_targets[0].dock_pwm_unknown = true;
    cfg.set_deserialize_strict("support_rme_indx_dock_fan_cooldown", "1");
    const auto source = ThermalCurl::analyze(data, cfg);
    const auto task = ThermalCurl::prepare_preview(data, cfg);
    data.reset();
    cfg.set_deserialize_strict("filament_type", "PLA");
    std::vector<int> progress;
    const auto preview = task({}, [&](int value) { progress.push_back(value); });
    REQUIRE(preview.state == State::Ready);
    REQUIRE_FALSE(progress.empty());
    CHECK(std::is_sorted(progress.begin(), progress.end()));
    CHECK(progress.front() >= 0);
    CHECK(progress.back() == 99);
    CHECK_THROWS_AS(task([] { throw std::runtime_error("Canceled"); }, {}), std::runtime_error);
    CHECK(preview.layers.front().chamber_c == 52.);
    CHECK(preview.unknown_dock_duty);
    CHECK_FALSE(preview.used_circulation);
    CHECK(preview.stress_mpa == source.stress_mpa);
    CHECK(preview.pull_n == source.pull_n);
    CHECK(preview.cooldown_pull_n == source.cooldown_pull_n);
}

TEST_CASE("Cooling comparison changes only the chosen boundary, not the source or timing", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (unsigned layer = 0; layer < 12; ++layer) strip(data, layer, (layer + 1) * .2f, 10);
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("auxiliary_fan", "1");
    data.temperature_targets.resize(1);
    data.temperature_targets.front().chamber = 52.f;
    data.temperature_targets.front().fan_p2 = 1.f;
    for (auto &move : data.moves) move.fan_speed = 100.f;
    const auto original = ThermalCurl::analyze(data, cfg);
    REQUIRE(original.state == State::Ready);
    REQUIRE(original.used_part_fan);
    REQUIRE(original.used_circulation);

    using Trial = ThermalCurl::CoolingTrial;
    const auto trial = GENERATE(Trial{60.}, Trial{{}, true}, Trial{{}, false, true},
                                Trial{{}, false, false, true}, Trial{std::numeric_limits<double>::quiet_NaN()});
    CAPTURE(trial.chamber_c, trial.ignore_part_fan, trial.ignore_enclosure_fans, trial.hold_chamber_after_print);
    if (trial.chamber_c && !std::isfinite(*trial.chamber_c)) {
        CHECK(ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {}).state == State::MissingInput);
        return;
    }
    const auto run = ThermalCurl::prepare_preview(data, cfg, {}, trial);
    const auto compared = run({}, {});
    REQUIRE(compared.state == State::Ready);
    CHECK(compared.stress_mpa.empty());
    CHECK(compared.pull_n.empty());
    CHECK(compared.cooldown_pull_n.empty());
    CHECK(compared.cooldown.footprint.empty());
    CHECK(compared.layer_at_move(data.moves.size()) == nullptr);
    CHECK(ThermalCurl::analyze(data, cfg).pull_n == original.pull_n);
    if (trial.chamber_c) data.temperature_targets.front().chamber = float(*trial.chamber_c);
    if (trial.ignore_part_fan)
        for (auto &move : data.moves) move.fan_speed = 0.f;
    if (trial.ignore_enclosure_fans) data.temperature_targets.front().fan_p2 = 0.f;
    if (trial.hold_chamber_after_print) cfg.set_deserialize_strict("warp_chamber_half_time", "0");
    const auto expected = ThermalCurl::analyze(data, cfg);
    REQUIRE(expected.state == State::Ready);
    CHECK(compared.cooldown.peak_pull_n == expected.cooldown.peak_pull_n);
    CHECK(compared.cooldown_final_air_c == expected.cooldown_final_air_c);
    if (trial.hold_chamber_after_print) {
        CHECK(compared.peak.peak_pull_n == original.peak.peak_pull_n);
        CHECK(compared.cooldown_final_air_c == 52.);
        CHECK(compared.cooldown_final_air_c > original.cooldown_final_air_c);
        CHECK(compared.cooldown.peak_pull_n < original.cooldown.peak_pull_n);
    } else {
        CHECK(compared.peak.peak_pull_n != original.peak.peak_pull_n);
    }
    REQUIRE(compared.layers.size() == expected.layers.size());
    for (const auto &layer : expected.layers) {
        const auto *at = compared.layer_at_move(layer.first_move);
        REQUIRE(at);
        CHECK(at->footprint.empty());
        CHECK(at->peak_pull_n == layer.peak_pull_n);
        CHECK(at->peak_mpa == layer.peak_mpa);
        CHECK(at->time_s == layer.time_s);
    }
}

TEST_CASE("Trial bed and chamber cooling rates affect only the post-print window", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (unsigned i = 0; i < 12; ++i)
        strip(data, i, (i + 1) * .2f, 10.);
    auto cfg = abs_settings();
    const auto original = ThermalCurl::analyze(data, cfg);
    REQUIRE(original.state == State::Ready);
    ThermalCurl::CoolingTrial trial;
    trial.bed_half_minutes = 20.;
    trial.chamber_half_minutes = 10.;
    const auto comparison = ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {});
    REQUIRE(comparison.state == State::Ready);
    REQUIRE(comparison.layers.size() == original.layers.size());
    CHECK(comparison.layers.back().time_s == original.layers.back().time_s);
    CHECK(comparison.peak.peak_pull_n == original.peak.peak_pull_n);
    CHECK(comparison.cooldown_final_bed_c > original.cooldown_final_bed_c);
    CHECK(comparison.cooldown_final_air_c < original.cooldown_final_air_c);
    cfg.set_deserialize_strict({{"warp_bed_half_time", 20.}, {"warp_chamber_half_time", 10.}});
    const auto rerun = ThermalCurl::analyze(data, cfg);
    CHECK(comparison.cooldown.peak_pull_n == rerun.cooldown.peak_pull_n);
    CHECK(comparison.cooldown_final_bed_c == rerun.cooldown_final_bed_c);
    CHECK(comparison.cooldown_final_air_c == rerun.cooldown_final_air_c);
    trial.bed_half_minutes = GENERATE(-1., 0., 241., std::numeric_limits<double>::quiet_NaN());
    CHECK(ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {}).state == State::MissingInput);
}

TEST_CASE("Matched cooldown changes the clock without changing either boundary endpoint", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (unsigned i = 0; i < 12; ++i)
        strip(data, i, (i + 1) * .2f);
    // A park on the last layer leaves ten seconds of cooling after printing.
    data.temperature_targets.resize(2);
    auto &park = data.temperature_targets.back();
    park.dock_automatic = park.dock_pwm_unknown = true;
    park.dock_cooldown_s = 30;
    park.dock_park_id = 1;
    data.moves.back().temperature_targets_id = 1;
    auto cfg = abs_settings();
    const double air = GENERATE(0., 20.);
    cfg.set_deserialize_strict({{"warp_cooldown_minutes", 10.}, {"warp_bed_half_time", 10.},
                                {"warp_chamber_half_time", air}, {"support_rme_indx_dock_fan_cooldown", true}});
    const auto original = ThermalCurl::analyze(data, cfg);
    REQUIRE(original.state == State::Ready);
    ThermalCurl::CoolingTrial trial;
    trial.matched_cooldown_minutes = 20.;
    const auto matched = ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {});
    REQUIRE(matched.state == State::Ready);
    CHECK(matched.cooldown_minutes == 20.);
    CHECK(matched.cooldown_final_bed_c == original.cooldown_final_bed_c);
    CHECK(matched.cooldown_final_air_c == original.cooldown_final_air_c);
    CHECK(matched.layers.back().time_s == original.layers.back().time_s);
    CHECK(matched.peak.peak_pull_n == original.peak.peak_pull_n);
    CHECK(matched.timed_dock_s == original.timed_dock_s);
    CHECK(matched.timed_dock_s > 0.);
    cfg.set_deserialize_strict({{"warp_cooldown_minutes", 20.}, {"warp_bed_half_time", 20.},
                                {"warp_chamber_half_time", 2. * air}});
    const auto rerun = ThermalCurl::analyze(data, cfg);
    REQUIRE(rerun.state == State::Ready);
    CHECK(matched.cooldown.peak_pull_n == rerun.cooldown.peak_pull_n);
    trial.hold_chamber_after_print = true;
    CHECK(ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {}).state == State::MissingInput);
    trial.hold_chamber_after_print = false;
    trial.matched_cooldown_minutes = GENERATE(0., 241., std::numeric_limits<double>::quiet_NaN());
    CHECK(ThermalCurl::prepare_preview(data, cfg, {}, trial)({}, {}).state == State::MissingInput);
}

TEST_CASE("Short transverse roads cannot borrow an unloaded long axis", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    for (int n = 0; n < 10; ++n) {
        strip(data, 0, .2f, 1, 3.f * n);
        data.moves.back().position.x() = 5.f;
    }
    const auto trace = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.partial);
    CHECK_FALSE(trace.layers.front().has_bed_load);
    CHECK(trace.pull_n[1] < 0.);
    CHECK(trace.cooldown_pull_n[1] < 0.);
}

TEST_CASE("A separated roof cannot inherit the reaction of the bed contact below it", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    const auto [z, y] = GENERATE(table<float, float>({{.8f, 1.5f}, {2.2f, 1.5f}, {.4f, 3.5f}}));
    CAPTURE(z, y);
    strip(data, 1, z, 1, y);
    const auto trace = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.partial);
    CHECK(trace.stress_mpa[3] >= 0.f);
    CHECK(trace.pull_n[1] > 0.f);
    CHECK(trace.cooldown_pull_n[1] > 0.f);
    CHECK(trace.pull_n[3] < 0.f);
    CHECK(trace.cooldown_pull_n[3] < 0.f);
}

TEST_CASE("Late support temperatures enter the cooling history without model deposition", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    strip(data, 1, .4f);
    data.moves.back().extrusion_role = erSupportMaterial;
    data.temperature_targets.resize(2);
    data.temperature_targets[1].chamber = 35.f;
    data.temperature_targets[1].bed = 60.f;
    data.moves.back().temperature_targets_id = 1;
    auto cfg = abs_settings();
    cfg.set_deserialize_strict({{"warp_chamber_half_time", "0"}, {"warp_bed_half_time", "0"}});
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);
    REQUIRE(trace.layers.size() == 2);
    CHECK_THAT(trace.deposited_mm3, WithinAbs(2.4, 1.e-6));
    CHECK(trace.layers.front().chamber_c == 45.);
    CHECK(trace.layers.front().bed_c == 85.);
    CHECK(trace.cooldown.chamber_c == 35.);
    CHECK(trace.cooldown.bed_c == 60.);
}

TEST_CASE("Printing peak includes cooling during a pause before the next reheating", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    strip(data, 1, .4f);
    data.moves[1].time[0] = data.moves[3].time[0] = 1.f;
    data.moves[2].time[0] = 60.f;
    const auto trace = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(trace.state == State::Ready);
    REQUIRE(trace.layers.size() == 2);
    CHECK(trace.layers.front().peak_pull_n == 0.);
    CHECK(trace.layers.back().peak_pull_n == 0.);
    CHECK(trace.peak.peak_pull_n > 0.);
    CHECK(trace.peak.time_s == 61.5);
}

TEST_CASE("Occupying adjacent grid cells cannot bridge empty space between models", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    strip(data, 0, .2f);
    data.moves[1].position.x() = 3.1f;
    data.moves[2].position.x() = 8.9f;
    data.moves[3].position.x() = 12.f;
    const auto trace = ThermalCurl::analyze(data, abs_settings());
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.partial);
    CHECK_FALSE(trace.layers.front().has_bed_load);
    CHECK(trace.pull_n[1] < 0.);
    CHECK(trace.pull_n[3] < 0.);
}

TEST_CASE("Thermal screening respects cancellation and fails without partial fields", "[ThermalCurl]")
{
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    auto cfg = abs_settings();
    int checks = 0;
    CHECK_THROWS_AS(ThermalCurl::analyze(data, cfg, {}, [&] {
        if (++checks == 3) throw std::runtime_error("cancel");
    }), std::runtime_error);
    using Limits = ThermalCurl::Limits;
    Limits limits;
    SECTION("Exceeding any work limit rejects the entire field") {
        const auto [field, value] = GENERATE(table<std::size_t Limits::*, std::size_t>({
            {&Limits::max_moves, 1}, {&Limits::max_cells, 3}, {&Limits::max_bands, 2},
            {&Limits::max_band_steps, 5}, {&Limits::max_segments, 15}, {&Limits::max_fan_checks, 0}}));
        CAPTURE(value);
        limits.*field = value;
        if (field == &Limits::max_fan_checks) data.moves.back().fan_speed = 100.f;
        const auto trace = ThermalCurl::analyze(data, cfg, limits);
        CHECK(trace.state == State::BudgetExceeded);
        CHECK(trace.layers.empty());
        CHECK(trace.pull_n.empty());
        CHECK(trace.stress_mpa.empty());
        CHECK(trace.cooldown_pull_n.empty());
    }
    SECTION("Optional comparison alone need not fit") {
        limits.max_band_steps = 170;
        const auto trace = ThermalCurl::analyze(data, cfg, limits);
        REQUIRE(trace.state == State::Ready);
        REQUIRE_FALSE(trace.slower_cooldown);
        const auto reference = ThermalCurl::analyze(data, cfg);
        CHECK(trace.cooldown_pull_n == reference.cooldown_pull_n);
    }
    SECTION("An invalid road must not silently disappear from an otherwise valid map") {
        strip(data, 1, .4f);
        auto &road = data.moves.back();
        auto reject = [&](auto &value) {
            value = std::numeric_limits<float>::quiet_NaN();
            const auto invalid = ThermalCurl::analyze(data, cfg);
            CHECK(invalid.state == State::MissingInput);
            CHECK(invalid.layers.empty());
            CHECK(invalid.pull_n.empty());
        };
        SECTION("Time") { reject(road.time[0]); }
        SECTION("Position") { reject(road.position.x()); }
        SECTION("Width") { reject(road.width); }
        SECTION("Volume") { reject(road.mm3_per_mm); }
    }
}

TEST_CASE("Build sheet guidance distinguishes smooth films from coatings and unknown bonds", "[ThermalCurl]")
{
    using Advice = ThermalCurl::SurfaceGuide::Advice;
    using ThermalCurl::surface_guide;
    const auto asa = surface_guide(WarpSurface::PrusaSmooth, true);
    CHECK(asa.advice == Advice::FirstAndLater);
    CHECK(asa.a_c == 105);
    CHECK(asa.b_c == 110);
    CHECK(asa.film_mm == .175);
    const auto abs = surface_guide(WarpSurface::PrusaSatin, false);
    CHECK(abs.advice == Advice::Range);
    CHECK(abs.a_c == 80);
    CHECK(abs.b_c == 110);
    CHECK(abs.film_mm == 0.);
    CHECK(surface_guide(WarpSurface::PrusaTextured, false).film_mm == 0.);
    CHECK(surface_guide(WarpSurface::BambuSmooth, false).film_mm == .125);
    CHECK(surface_guide(WarpSurface::BambuTextured, true).film_mm == 0.);
    CHECK(surface_guide(WarpSurface::BambuSuperTack, false).advice == Advice::Unverified);
    CHECK(surface_guide(WarpSurface::GoldGrip, false).film_mm == .25);
    CHECK(surface_guide(WarpSurface::BiquFrostbite, true).advice == Advice::Unverified);
    CHECK(surface_guide(WarpSurface::BiquFrostbite, false).advice == Advice::StandardABS);
    CHECK(surface_guide(WarpSurface::BiquGlacier, true).advice == Advice::StandardABSOrASA);

    GCodeProcessorResult data;
    strip(data, 0, .2f);
    auto cfg = abs_settings();
    const auto uncoated = ThermalCurl::analyze(data, cfg);
    cfg.set_deserialize_strict("warp_surface_reference", "bambu_textured");
    const auto textured = ThermalCurl::analyze(data, cfg);
    cfg.set_deserialize_strict("warp_surface_reference", "prusa_smooth");
    const auto smooth = ThermalCurl::analyze(data, cfg);
    REQUIRE(uncoated.state == State::Ready);
    REQUIRE(textured.state == State::Ready);
    REQUIRE(smooth.state == State::Ready);
    CHECK(uncoated.stress_mpa == textured.stress_mpa);
    CHECK(smooth.stress_mpa[1] < uncoated.stress_mpa[1]);
    CHECK(smooth.layers.front().bed_c == uncoated.layers.front().bed_c);
}

TEST_CASE("A wait or a preceding tool pass on the same layer does not cool a future road", "[ThermalCurl]")
{
    const auto [role, slot, wait] = GENERATE(table<ExtrusionRole, unsigned, float>({
        {erBrim, 0, 0.f}, {erSolidInfill, 1, 0.f}, {erSupportMaterialInterface, 1, 120.f}, {erSolidInfill, 0, 120.f}}));
    CAPTURE(role, slot, wait);
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("filament_type", "ABS;HIPS");
    GCodeProcessorResult data;
    strip(data, 0, .2f, 1, 13.5f);
    data.moves.back().extrusion_role = role;
    data.moves.back().extruder_id = slot;
    strip(data, 0, .2f);
    data.moves[2].time[0] = wait;
    data.moves.back().time[0] = 1.f;
    const auto trace = ThermalCurl::analyze(data, cfg);
    REQUIRE(trace.state == State::Ready);
    REQUIRE(trace.layers.size() == 1);
    CHECK_THAT(trace.layers.front().time_s, WithinAbs(21. + wait, 1.e-6));
    CHECK(trace.stress_mpa[1] > 0.f);
    // Half a second after deposition the ABS is still above its locking temperature.
    CHECK_THAT(trace.stress_mpa[3], WithinAbs(0., 1.e-6));
}

TEST_CASE("The longest wait still separates roads on a layer with many tool changes", "[ThermalCurl]")
{
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("filament_type", "ABS;HIPS");
    GCodeProcessorResult data;
    for (unsigned i = 0; i < 11; ++i) {
        strip(data, 0, .2f, 1, 1.5f + 3.f * i);
        data.moves.back().extruder_id = i % 2;
        data.moves.back().extrusion_role = erPerimeter;
    }
    data.moves[20].time[0] = 120.f;
    data.moves.back().time[0] = 1.f;
    const auto trace = ThermalCurl::prepare_preview(data, cfg)({}, {});
    REQUIRE(trace.state == State::Ready);
    REQUIRE(trace.layers.size() == 1);
    CHECK_THAT(trace.layers.front().time_s, WithinAbs(321., 1.e-6));
    CHECK_THAT(trace.deposited_mm3, WithinAbs(11. * 30. * .08, 1.e-5));
    CHECK_THAT(trace.stress_mpa.back(), WithinAbs(0., 1.e-6));
}

TEST_CASE("Bed heater shutdown invalidates active deposition but not trailing motion", "[ThermalCurl]")
{
    const auto cfg = abs_settings();
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    data.temperature_targets.resize(2);
    data.temperature_targets[0].bed = 75.f;
    data.temperature_targets[1].bed = 0.f;
    auto travel = data.moves.front();
    travel.temperature_targets_id = 1;
    travel.time[0] = 2.f;
    data.moves.push_back(travel);
    const auto complete = ThermalCurl::analyze(data, cfg);
    REQUIRE(complete.state == State::Ready);
    CHECK_THAT(complete.layers.back().bed_c, WithinAbs(75., 1.e-6));
    data.moves[1].temperature_targets_id = 1;
    const auto invalid = ThermalCurl::analyze(data, cfg);
    CHECK(invalid.state == State::MissingInput);
    CHECK(invalid.layers.empty());
}

TEST_CASE("A model-only fan sweep does not spend checks on nonexistent support columns", "[ThermalCurl]")
{
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("warp_part_fan_radius", "6");
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    data.moves.back().fan_speed = 100.f;
    ThermalCurl::Limits limits;
    limits.pitch_mm = 3.;
    limits.max_fan_checks = 10; // One sweep over at most ten columns of this 30 mm road.
    const auto trace = ThermalCurl::analyze(data, cfg, limits);
    REQUIRE(trace.state == State::Ready);
    CHECK(trace.used_part_fan);
}

TEST_CASE("Zero-duration layers count their observations against the thermal work budget", "[ThermalCurl]")
{
    auto cfg = abs_settings();
    cfg.set_deserialize_strict("warp_cooldown_minutes", "0");
    GCodeProcessorResult data;
    strip(data, 0, .2f);
    ThermalCurl::Limits limits;
    limits.pitch_mm = 3.;
    limits.max_band_steps = 20; // Ten bands, one timed layer and one observation.
    GCodeProcessorResult::MoveVertex marker;
    marker.layer_id = 1;
    data.moves.push_back(marker);
    REQUIRE(ThermalCurl::analyze(data, cfg, limits).state == State::Ready);
    marker.layer_id = 2;
    data.moves.push_back(marker);
    const auto limited = ThermalCurl::analyze(data, cfg, limits);
    CHECK(limited.state == State::BudgetExceeded);
    CHECK(limited.layers.empty());
}
