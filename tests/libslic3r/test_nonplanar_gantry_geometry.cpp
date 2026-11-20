#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/Config.hpp"
#include "libslic3r/NonplanarGantryGeometry.hpp"
#include "libslic3r/NonplanarTop.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/Utils.hpp"
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include <limits>
#include <string>

using namespace Slic3r;

TEST_CASE("Curved clearance cone starts at the flat tip and stays below every head slab", "[NonplanarGantryGeometry]")
{
    const auto diamond = [](double radius) {
        return Polygons{Polygon{Points{Point::new_scale(radius, 0.), Point::new_scale(0., radius),
            Point::new_scale(-radius, 0.), Point::new_scale(0., -radius)}}};
    };
    SequentialGantryGeometry geometry;
    // Deliberately unordered: the tip need not be the first supplied band.
    geometry.slices = {{1., false, diamond(2.)}, {.025, false, diamond(1.025)},
                       {0., false, diamond(1.)}, {.01, true, diamond(100.)}};
    const double tangent = nonplanar_clearance_cone_tangent(geometry, 1.);
    CHECK_THAT(tangent, Catch::Matchers::WithinAbs(1., 1e-10));
    for (const auto &band : geometry.slices) {
        if (band.is_box) continue;
        for (const Polygon &polygon : band.polygons)
            for (size_t i = 0; i < polygon.points.size(); ++i)
                for (int sample = 0; sample <= 10; ++sample) {
                    const Vec2d point = (1. - sample / 10.) * polygon.points[i].cast<double>() +
                        (sample / 10.) * polygon.points[(i + 1) % polygon.points.size()].cast<double>();
                    const double cone_height = tangent * std::max(0., unscale<double>(point.norm()) - 1.);
                    CHECK(cone_height <= band.height + 1e-10);
                }
    }
    // A very broad low obstruction must not be rounded up to a one-degree cone.
    geometry.slices.push_back({.001, false, diamond(101.)});
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, 1.), Catch::Matchers::WithinAbs(.00001, 1e-12));
}

TEST_CASE("Curved candidate angles require geometry and honor explicit limits before local clearance", "[NonplanarGantryGeometry]")
{
    auto config = DynamicPrintConfig::full_print_config();
    PrintRegionConfig region;
    CHECK(region.nonplanar_max_angle.value == 0.);
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":1,"polygons":["-10,-10;10,-10;10,10;-10,10"]}]})");
    CHECK_THAT(nonplanar_effective_max_angle(region, config), Catch::Matchers::WithinAbs(30., 1e-6));
    region.nonplanar_max_angle.value = 25.;
    CHECK_THAT(nonplanar_effective_max_angle(region, config), Catch::Matchers::WithinAbs(25., 1e-6));
    region.nonplanar_max_angle.value = 2.;
    CHECK_THAT(nonplanar_effective_max_angle(region, config), Catch::Matchers::WithinAbs(2., 1e-6));
    region.nonplanar_max_angle.value = 0.;
    config.set_deserialize_strict("nonplanar_virtual_max_angle", "1");
    CHECK_THAT(nonplanar_effective_max_angle(region, config), Catch::Matchers::WithinAbs(1., 1e-6));
    config.set_deserialize_strict("nonplanar_virtual_max_angle", "0");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    CHECK_THAT(nonplanar_effective_max_angle(region, config), Catch::Matchers::WithinAbs(30., 1e-6));
    config.set_deserialize_strict("sequential_print_gantry_geometry", "");
    CHECK(nonplanar_effective_max_angle(region, config) == 0.);
}

namespace {
TriangleMesh sloping_toolhead()
{
    TriangleMesh mesh = make_cube(2., 2., 10.);
    mesh.translate(-1., -1., 0.);
    for (Vec3f &vertex : mesh.its.vertices) {
        const float factor = vertex.z() < 1.f ? 0.2f : 5.f;
        vertex.x() *= factor;
        vertex.y() *= factor;
    }
    return mesh;
}
}

TEST_CASE("Long sloping toolhead triangles do not inflate the nozzle tip", "[NonplanarGantryGeometry]")
{
    const auto geometry = process_nonplanar_gantry_mesh(sloping_toolhead());
    REQUIRE(geometry.validation_error().empty());
    REQUIRE_THAT(geometry.slices.front().height, Catch::Matchers::WithinAbs(0., 1e-10));
    double reach = 0.;
    for (const auto &polygon : geometry.slices.front().polygons)
        for (const Point &point : polygon.points)
            reach = std::max(reach, std::max(std::abs(unscale<double>(point.x())), std::abs(unscale<double>(point.y()))));
    // At 0.025 mm the true sloping square reaches 0.212 mm, not the
    // 5 mm extent of the triangle's upper vertices.
    CHECK(reach >= 0.2);
    CHECK(reach < 0.22);
    CHECK(geometry.maximum_xy_reach() >= 5.);
}

TEST_CASE("Fine nozzle bands retain real upper toolhead collisions", "[NonplanarGantryGeometry]")
{
    const auto geometry = process_nonplanar_gantry_mesh(sloping_toolhead());
    const std::vector<PrintedToolpathObstacle> low{
        make_printed_toolpath_obstacle({Vec3d(1., -0.1, 0.02), Vec3d(1., 0.1, 0.02)}, 0.1)};
    CHECK_FALSE(bool(check_toolhead_clearance(Vec3d::Zero(), Vec3d::Zero(), geometry, low)));
    const std::vector<PrintedToolpathObstacle> tall{
        make_printed_toolpath_obstacle({Vec3d(2., -0.1, 6.), Vec3d(2., 0.1, 6.)}, 0.1)};
    CHECK(bool(check_toolhead_clearance(Vec3d::Zero(), Vec3d::Zero(), geometry, tall)));
}

TEST_CASE("Explicit nonplanar collision envelopes are not silently replaced", "[NonplanarGantryGeometry]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.2,-0.2;0.2,-0.2;0.2,0.2;-0.2,0.2"]},
        {"height":2,"type":"box","polygons":["-3,-3;3,-3;3,3;-3,3"]}]})");
    const auto geometry = load_nonplanar_gantry_geometry(config);
    REQUIRE(geometry.slices.size() == 2);
    CHECK_THAT(geometry.slices[1].height, Catch::Matchers::WithinAbs(2., 1e-10));
    CHECK(geometry.slices[1].is_box);
}

TEST_CASE("Nonplanar toolhead import preserves the nozzle origin convention", "[NonplanarGantryGeometry]")
{
    TriangleMesh mesh = sloping_toolhead();
    const auto original = process_nonplanar_gantry_mesh(mesh);
    mesh.translate(0., 0., 7.);
    const auto elevated = process_nonplanar_gantry_mesh(mesh);
    REQUIRE(elevated.validation_error().empty());
    REQUIRE(elevated.slices.size() == original.slices.size());
    CHECK(elevated.slices.front().polygons == original.slices.front().polygons);
    mesh.translate(20., 0., 0.);
    CHECK(process_nonplanar_gantry_mesh(mesh).empty());
    mesh.its.vertices.front().x() = std::numeric_limits<float>::quiet_NaN();
    CHECK(process_nonplanar_gantry_mesh(mesh).empty());
}

TEST_CASE("Bundled INDX nonplanar geometry uses its real tip and retains its gantry", "[NonplanarGantryGeometry]")
{
    const auto resource_path = boost::filesystem::path(__FILE__).parent_path().parent_path().parent_path() / "resources";
    if (!boost::filesystem::exists(resource_path / "data/printer_gantries/prusa3d_coreone_indx_gantry.stl"))
        SKIP("Bundled INDX geometry is not available in this test package");
    struct ResourcesGuard {
        std::string original = resources_dir();
        ~ResourcesGuard() { set_resources_dir(original); }
    } guard;
    set_resources_dir(resource_path.string());
    FullPrintConfig config;
    config.printer_notes.value = "SEQ_ARRANGE_MODEL_COREONE_INDX";
    const auto ordinary = load_sequential_gantry_geometry(config);
    const auto precise = load_nonplanar_gantry_geometry(config);
    INFO("Registered model: " << ordinary.model_path);
    INFO("Precise model: " << precise.model_path << "; " << precise.validation_error());
    REQUIRE(precise.validation_error().empty());
    CHECK(precise.maximum_xy_reach(0.05) < 1.);
    CHECK(ordinary.maximum_xy_reach(0.05) > 5.);
    CHECK(std::any_of(precise.slices.begin(), precise.slices.end(), [](const auto &slice) {
        return slice.is_box && std::abs(slice.height - 29.) < 1e-6;
    }));
}
