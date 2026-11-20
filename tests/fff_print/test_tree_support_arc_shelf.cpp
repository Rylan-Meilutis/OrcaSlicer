#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers.hpp>

#include "test_helpers.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include <cstddef>
#include <sstream>
#include <string>

using namespace Slic3r;

namespace {
TriangleMesh recessed_roof()
{
    TriangleMesh result = make_cube(10., 10., 3.);
    TriangleMesh column = make_cube(4., 4., 8.);
    column.translate(-4., 5.5, 0.);
    result.merge(column);
    TriangleMesh roof = make_cube(25., 25., 3.);
    roof.translate(-5., -5., 7.);
    result.merge(roof);
    return result;
}

DynamicPrintConfig shelf_config(bool enabled)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"enable_support", "1"}, {"support_type", "tree(auto)"}, {"support_style", "tree_slim"},
        {"support_on_build_plate_only", "0"}, {"support_threshold_angle", "30"},
        {"support_interface_bottom_layers", "1"}, {"support_interface_top_layers", "2"},
        {"support_bottom_z_distance", "0.4"}, {"support_top_z_distance", "0.2"},
        {"tree_support_branch_angle", "0"}, {"tree_support_branch_diameter", "2"},
        {"tree_support_branch_distance", "2"}, {"support_line_width", "0.4"},
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"max_bridge_length", "0"}, {"brim_type", "no_brim"}, {"skirt_loops", "0"},
        {"support_tree_arc_shelf_max_span", "5"}
    });
    config.set_key_value("support_tree_arc_shelves", new ConfigOptionBool(enabled));
    return config;
}

size_t shelf_paths(const ExtrusionEntity &entity)
{
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
        if (path->support_arc_shelf) {
            CHECK(is_support(path->role()));
            CHECK_FALSE(path->can_reverse());
        }
        return path->support_arc_shelf;
    }
    size_t count = 0;
    if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
        for (const auto *child : collection->entities) count += shelf_paths(*child);
    return count;
}

double support_volume(const Print &print)
{
    double volume = 0.;
    for (const auto *object : print.objects())
        for (const auto *layer : object->support_layers()) volume += layer->support_fills.total_volume();
    return volume;
}

std::string moves_and_fans(const std::string &gcode)
{
    std::istringstream input(gcode);
    std::string result, line;
    while (std::getline(input, line))
        if (line.rfind("G0 ", 0) == 0 || line.rfind("G1 ", 0) == 0 ||
            line.rfind("G2 ", 0) == 0 || line.rfind("G3 ", 0) == 0 ||
            line.rfind("M106 ", 0) == 0 || line.rfind("M107", 0) == 0)
            result += line.substr(0, line.find(';')) + '\n';
    return result;
}
}

TEST_CASE("Insufficient arc shelf reach leaves original support geometry unchanged", "[TreeSupportArcShelf]")
{
    const double reach = GENERATE(0., 0.1);
    Print original, bounded;
    Model original_model, bounded_model;
    Test::init_print({recessed_roof()}, original, original_model, shelf_config(false));
    auto config = shelf_config(true);
    config.set_key_value("support_tree_arc_shelf_max_span", new ConfigOptionFloat(reach));
    Test::init_print({recessed_roof()}, bounded, bounded_model, config);
    original.set_status_silent(); bounded.set_status_silent();
    original.process(); bounded.process();
    REQUIRE(support_volume(original) > 0.);
    CHECK_THAT(support_volume(bounded), Catch::Matchers::WithinAbs(support_volume(original), 1e-8));
    for (const auto *layer : bounded.objects().front()->support_layers())
        CHECK(shelf_paths(layer->support_fills) == 0);
    CHECK(moves_and_fans(Test::gcode(original)) == moves_and_fans(Test::gcode(bounded)));
}

TEST_CASE("A model resting tree start can grow an anchored sacrificial arc shelf", "[TreeSupportArcShelf]")
{
    Print print;
    Model model;
    auto config = shelf_config(true);
    config.set_deserialize_strict({{"fan_min_speed", "0"}, {"fan_max_speed", "0"},
        {"support_tree_arc_shelf_max_span", "8"},
        {"part_cooling_fan_min_pwm", "0"}, {"gcode_flavor", "marlin2"},
        {"close_fan_the_first_x_layers", "0"}, {"arc_overhang_cooling", "25%"},
        {"support_material_interface_fan_speed", "80%"}, {"filament_arc_auto_cooling", "0"}});
    Test::init_print({recessed_roof()}, print, model, config);
    print.set_status_silent();
    print.process();
    size_t count = 0;
    for (const auto *layer : print.objects().front()->support_layers())
        count += shelf_paths(layer->support_fills);
    INFO("Sacrificial support arc paths: " << count);
    REQUIRE(count > 0);
    const std::string gcode = Test::gcode(print);
    CHECK(gcode.find(";TYPE:Support") != std::string::npos);
    CHECK(gcode.find(";TYPE:Arc") == std::string::npos);
    // GCodeWriter truncates 255.5 * duty / 100 to the integer PWM value.
    const unsigned shelf_pwm = unsigned(255.5 * 25. / 100.);
    bool support = false, shelf_deposition = false, shelf_fan_on_model = false;
    float fan = 0.;
    GCodeReader reader;
    reader.apply_config(config);
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.raw().rfind(";TYPE:", 0) == 0)
            support = line.raw().rfind(";TYPE:Support", 0) == 0;
        if (line.cmd_is("M106")) line.has_value('S', fan);
        else if (line.cmd_is("M107")) fan = 0.;
        if (line.extruding(state) && unsigned(fan) == shelf_pwm) {
            shelf_deposition |= support;
            shelf_fan_on_model |= !support;
        }
    });
    CHECK(shelf_deposition);
    CHECK_FALSE(shelf_fan_on_model);
}
