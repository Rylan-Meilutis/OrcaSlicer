#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "libslic3r/Config.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "test_helpers.hpp"
#include "libslic3r/CutPlaneSegmentation.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include <algorithm>
#include <cmath>
#include <string>

using namespace Slic3r;

TEST_CASE("A directed part cannot silently print flat when the printer disables nonplanar motion", "[CutPlaneSegmentation]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_key_value("enable_nonplanar", new ConfigOptionBool(false));
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 10.)}, print, model, config);
    model.objects.front()->volumes.front()->config.set("layer_rotation_b", 10.);
    print.apply(model, config);
    const auto error = print.validate();
    CHECK_FALSE(error.string.empty());
    CHECK(error.opt_key == "enable_nonplanar");
}

TEST_CASE("Cut planes produce distinct reusable print objects and clipped layers", "[CutPlaneSegmentation]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_key_value("enable_nonplanar", new ConfigOptionBool(true));
    config.set_key_value("layer_height", new ConfigOptionFloat(0.2));
    config.set_key_value("initial_layer_print_height", new ConfigOptionFloat(0.3));
    Print print;
    Model model;
    Test::init_print({make_cube(10., 10., 10.)}, print, model, config);
    ModelObject &object = *model.objects.front();
    object.cut_planes.enabled = true;
    CutPlane plane;
    // init_print centers mesh vertices; pick the middle in object-local space.
    const BoundingBoxf3 box = object.volumes.front()->mesh().transformed_bounding_box(object.volumes.front()->get_matrix());
    plane.point = box.center();
    object.cut_planes.planes.push_back(plane);
    print.apply(model, config);
    REQUIRE(print.objects().size() == 2);
    const PrintObject *first = print.objects()[0];
    const PrintObject *second = print.objects()[1];
    REQUIRE(first->cut_segment());
    REQUIRE(second->cut_segment());
    CHECK(first->cut_segment()->is_root());
    CHECK_FALSE(second->cut_segment()->is_root());
    print.apply(model, config);
    CHECK(print.objects()[0] == first);
    CHECK(print.objects()[1] == second);
    for (PrintObject *segment : print.objects()) {
        segment->slice();
        REQUIRE_FALSE(segment->layers().empty());
        CHECK_THAT(segment->layers().back()->print_z, Catch::Matchers::WithinAbs(5., 0.21));
        CHECK_THAT(segment->layers().front()->height,
            Catch::Matchers::WithinAbs(segment->cut_segment()->is_root() ? 0.3 : 0.2, 1e-6));
    }
    object.cut_planes.enabled = false;
    print.apply(model, config);
    REQUIRE(print.objects().size() == 1);
    CHECK(print.objects().front()->cut_segment() == nullptr);
    object.cut_planes.enabled = true;
    print.apply(model, config);
    REQUIRE(print.objects().size() == 2);
    config.set_key_value("enable_nonplanar", new ConfigOptionBool(false));
    print.apply(model, config);
    REQUIRE(print.objects().size() == 1);
    CHECK(print.objects().front()->cut_segment() == nullptr);
    config.set_key_value("enable_nonplanar", new ConfigOptionBool(true));
    print.apply(model, config);
    REQUIRE(print.objects().size() == 2);
    CHECK(print.objects().back()->cut_segment() != nullptr);
}

TEST_CASE("Tilted child export follows its root and emits only bounded Cartesian extrusion", "[CutPlaneSegmentation]")
{
    const bool replay_cache = GENERATE(false, true);
    const bool cylindrical = GENERATE(false, true);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"enable_nonplanar", "1"}, {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"skirt_loops", "0"}, {"brim_type", "no_brim"}, {"use_relative_e_distances", "1"},
        {"retraction_length", "0"}, {"wipe", "0"}, {"enable_arc_fitting", "enabled"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.01,-0.01;0.01,-0.01;0.01,0.01;-0.01,0.01"]},
            {"height":2,"polygons":["-0.1,-0.1;0.1,-0.1;0.1,0.1;-0.1,0.1"]},
            {"height":15,"type":"box","polygons":["-10,-10;10,-10;10,10;-10,10"]}]})"}
    });
    Print print;
    Model model;
    Test::init_print({cylindrical ? make_cylinder(5., 10.) : make_cube(10., 10., 10.)}, print, model, config);
    auto &object = *model.objects.front();
    Vec3d placement = object.instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    object.instances.front()->set_offset(placement);
    object.cut_planes.enabled = true;
    CutPlane plane;
    plane.point = object.volumes.front()->mesh().transformed_bounding_box(object.volumes.front()->get_matrix()).center();
    plane.normal = Vec3d(0.1, 0., 1.).normalized();
    object.cut_planes.planes.push_back(plane);
    print.apply(model, config);
    REQUIRE(print.objects().size() == 2);
    if (replay_cache) {
        print.process();
        print.process(nullptr, true);
    }
    const std::string gcode = Test::gcode(print);
    for (const PrintObject *segment : print.objects()) {
        CHECK(segment->get_shared_object() == nullptr);
        REQUIRE_FALSE(segment->layers().empty());
        CHECK(segment->layers().front()->object() == segment);
    }
    const BoundingBoxf3 machine_bounds = object.instance_bounding_box(0);
    bool tilted_extrusion = false;
    double preceding_root_height = 0.;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        CHECK_FALSE(line.cmd_is("G2"));
        CHECK_FALSE(line.cmd_is("G3"));
        const auto height_tag = line.raw().find(";HEIGHT:");
        if (height_tag != std::string::npos)
            CHECK(std::stod(line.raw().substr(height_tag + 8)) > 0.);
        if (line.cmd_is("G0") || line.cmd_is("G1") || line.cmd_is("G2") || line.cmd_is("G3")) {
            CHECK_FALSE(line.has('A'));
            CHECK_FALSE(line.has('B'));
            CHECK_FALSE(line.has('C'));
        }
        if (!line.cmd_is("G1") || !line.has_e() || line.e() <= 0. || (!line.has_x() && !line.has_y()))
            return;
        const double z = line.new_Z(state);
        CHECK(line.new_X(state) >= machine_bounds.min.x() - 0.25);
        CHECK(line.new_X(state) <= machine_bounds.max.x() + 0.25);
        CHECK(line.new_Y(state) >= machine_bounds.min.y() - 0.25);
        CHECK(line.new_Y(state) <= machine_bounds.max.y() + 0.25);
        CHECK(z >= -0.001);
        CHECK(z <= 10.21);
        if (std::abs(line.dist_Z(state)) > 1e-4) {
            if (!tilted_extrusion)
                CHECK(preceding_root_height > 4.5);
            tilted_extrusion = true;
        }
        if (!tilted_extrusion)
            preceding_root_height = std::max(preceding_root_height, z);
    });
    CHECK(tilted_extrusion);
}
