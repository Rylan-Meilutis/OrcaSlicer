#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/NonplanarClearanceGrid.hpp"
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

TEST_CASE("Nested nozzle corridors reproduce the full swept union at each depth", "[NonplanarGantryGeometry]")
{
    const auto box = [](double x, double r) {
        return Polygon::new_scale({{x - r, -r}, {x + r, -r}, {x + r, r}, {x - r, r}});
    };
    SequentialGantryGeometry geometry;
    geometry.slices = {
        {0., false, {box(0., 0.25)}}, {0.025, false, {box(0., 0.5)}}, {0.05, false, {box(0., 0.75)}},
        {0.1, false, {box(3., 1.)}}, {0.2, false, {box(5., 0.5), box(-5., 0.5)}}};
    geometry.slices[0].polygons[0] = Polygon::new_scale({
        {-0.25,-0.25}, {0.,-0.25}, {0.25,-0.25}, {0.25,0.25}, {0.,0.}, {-0.25,0.25}});
    const auto bands = nonplanar_corridor_bands(geometry);
    REQUIRE(bands.size() == geometry.slices.size());
    CHECK(bands[0].ceiling == 0.025);
    CHECK(bands[1].ceiling == 0.05);
    CHECK(std::isinf(bands[2].ceiling));
    CHECK(std::isinf(bands[3].ceiling));
    CHECK(std::isinf(bands[4].ceiling));
    const Point start = Point::new_scale(-1., 2.);
    for (const Point &end : {start, Point::new_scale(4., 1.), Point::new_scale(-5., -2.)}) {
        for (double depth : {0.01, 0.025, 0.03, 0.05, 0.09, 0.1, 0.15, 0.3}) {
            Polygons full, reduced;
            for (size_t i = 0; i < geometry.slices.size(); ++i) {
                const auto &slice = geometry.slices[i];
                if (slice.height >= depth) continue;
                REQUIRE(bands[i].hulls.size() == slice.polygons.size());
                for (size_t j = 0; j < slice.polygons.size(); ++j) {
                    full.push_back(swept_toolhead_polygon(slice.polygons[j], start, end));
                    const auto prepared = swept_toolhead_polygon(bands[i].hulls[j], start, end);
                    CHECK(prepared == full.back());
                    if (depth <= bands[i].ceiling) reduced.push_back(prepared);
                }
            }
            CHECK(diff(union_(full), union_(reduced)).empty());
            CHECK(diff(union_(reduced), union_(full)).empty());
        }
    }
}

TEST_CASE("A nozzle bore cannot enlarge a swept transition or erase a separate shroud", "[NonplanarGantryGeometry]")
{
    Polygon bore = Polygon::new_scale({{-.16,0.}, {0.,.16}, {.16,0.}, {0.,-.16}});
    const auto tip = Polygon::new_scale({{-.5,-.4}, {.45,-.5}, {.5,.4}, {-.4,.5}});
    const auto cone = Polygon::new_scale({{-.7,-.7}, {.7,-.7}, {.7,.7}, {-.7,.7}});
    const auto shroud = Polygon::new_scale({{2.,0.}, {3.,0.}, {2.,1.}});
    SequentialGantryGeometry geometry;
    geometry.slices = {{0., false, {bore, tip}}, {.025, false, {cone, bore}}, {.05, false, {cone, bore, shroud}}};
    const auto bands = nonplanar_corridor_bands(geometry);
    REQUIRE(bands.size() == 3);
    REQUIRE(bands[0].hulls.size() == 1);
    REQUIRE(bands[1].hulls.size() == 1);
    CHECK(bands[0].ceiling == .025);
    REQUIRE(geometry.slices[0].polygons.size() == 2);
    CHECK(geometry.slices[0].polygons.front().area() < 0.);
    const Point start = Point::new_scale(-1.4, 0.15);
    for (const Point &end : {start, Point::new_scale(1.2, 0.15), Point::new_scale(-1.4, 3.2), Point::new_scale(-.9, -.17)})
        for (double depth : {.025, .026, .051}) {
            Polygons original, reduced;
            for (size_t i = 0; i < bands.size(); ++i) {
                if (depth <= bands[i].height) continue;
                for (const Polygon &shape : geometry.slices[i].polygons)
                    original.push_back(swept_toolhead_polygon(shape, start, end));
                if (depth <= bands[i].ceiling)
                    for (const Polygon &shape : bands[i].hulls)
                        reduced.push_back(swept_toolhead_polygon(shape, start, end));
            }
            const auto mask = [](const Polygons &swept) {
                return offset(swept.size() > 1 ? union_(swept) : swept, float(2. * ClipperSafetyOffset + 4.), jtSquare);
            };
            const Polygons expected = mask(original), actual = mask(reduced);
            CHECK(diff(expected, actual).empty());
            CHECK(diff(actual, expected).empty());
        }
}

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

    // Only include the shroud and rails once the host descends far enough
    // to reach each of them. The unbounded query must still include both.
    geometry.slices = {{30., false, diamond(400.5)}, {0., false, diamond(.5)}, {3., false, diamond(30.5)},
                       {.25, false, diamond(1.)}};
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5, 1.), Catch::Matchers::WithinAbs(.5, 1e-9));
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5, 3.), Catch::Matchers::WithinAbs(.1, 1e-9));
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5, 5.), Catch::Matchers::WithinAbs(.1, 1e-9));
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5), Catch::Matchers::WithinAbs(.075, 1e-9));
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5, -1.), Catch::Matchers::WithinAbs(0., 1e-9));
    CHECK_THAT(nonplanar_clearance_cone_tangent(geometry, .5, std::numeric_limits<double>::quiet_NaN()),
               Catch::Matchers::WithinAbs(0., 1e-9));
}

TEST_CASE("Only reachable shroud bands constrain a curved candidate above the tip cone",
          "[NonplanarGantryGeometry][NonplanarClearanceGrid]")
{
    const auto diamond = [](double r) {
        return Polygon::new_scale({{r, 0.}, {0., r}, {-r, 0.}, {0., -r}});
    };
    SequentialGantryGeometry geometry;
    geometry.slices = {
        {3., false, {diamond(40.)}}, {0., false, {diamond(.5)}},
        {2., false, {Polygon::new_scale({{-25., -75.}, {27., -75.}, {27., 18.}, {-25., 18.}})}},
        {.25, false, {diamond(1.)}}, {.1, true, {diamond(200.)}}};
    const NonplanarClearanceProfile profile(geometry, .5, 1., 200);
    for (double depth : {0., .25, 1.9}) {
        const auto lower = profile.at(depth);
        CHECK_THAT(lower.upper_height, Catch::Matchers::WithinAbs(0., 1e-10));
        CHECK_THAT(lower.tangent, Catch::Matchers::WithinAbs(
            nonplanar_clearance_cone_tangent(geometry, .5, depth), 1e-10));
    }
    // A 2 mm-high duct still sees the rear obstruction. It cannot touch
    // material lower than 2 mm, nor reach 25 mm in front of the nozzle.
    constexpr int width = 5, height = 141, cy = 75;
    const auto at = [](int dy) { return (cy + dy) * width + 2; };
    std::vector<int> queue;
    std::vector<float> scratch(width * height);
    for (double depth : {2., 3.}) {
        const auto head = profile.at(depth);
        CHECK_THAT(head.upper_height, Catch::Matchers::WithinAbs(2., 1e-10));
        CHECK_THAT(head.tangent, Catch::Matchers::WithinAbs(.5, 1e-10));
        std::vector<float> field(width * height, -1e30f);
        field[at(25)] = 2.75f;
        field[at(-60)] = 1.5f;
        const auto clearance = [&] {
            head.filter_upper(field.data(), scratch.data(), width, height, {2, 2, cy, cy}, queue, -1e30f);
            return head.upper_height - field[at(0)];
        };
        CHECK_THAT(clearance(), Catch::Matchers::WithinAbs(depth < 3. ? .5 : -.75, 1e-10));
        field[at(-60)] = 2.5f;
        CHECK(clearance() < 0.);
    }
}

TEST_CASE("Asymmetric upper clearance matches the full rectangular stencil at clipped host boundaries",
          "[NonplanarGantryGeometry][NonplanarClearanceGrid]")
{
    constexpr int nx = 13, ny = 9;
    constexpr float empty = -1e30f;
    std::vector<int> queue;
    std::vector<float> original(nx * ny), scratch(nx * ny);
    for (size_t i = 0; i < original.size(); ++i)
        original[i] = i % 5 == 0 ? empty : float(int(i * 17 % 31) - 15);
    for (const NonplanarGridRect target : {NonplanarGridRect{0, 12, 0, 8}, {1, 9, 3, 6}, {8, 8, 1, 8}, {5, 12, 6, 6}}) {
        for (const NonplanarGridRect offset : {NonplanarGridRect{-5, 1, -2, 3}, {-50, 25, -17, 28},
                                               {2, 6, -7, -1}, {-6, -1, 3, 5}, {0, 0, 0, 0}, {3, 4, -15, -10}}) {
            const NonplanarClearanceEnvelope head{.5, 2., offset};
            auto actual = original, expected = original;
            head.filter_upper(actual.data(), scratch.data(), nx, ny, target, queue, empty);
            for (int y = target.y0; y <= target.y1; ++y)
                for (int x = target.x0; x <= target.x1; ++x) {
                    float v = empty;
                    for (int sy = 0; sy < ny; ++sy)
                        for (int sx = 0; sx < nx; ++sx)
                            if (sx - x >= offset.x0 && sx - x <= offset.x1 &&
                                sy - y >= offset.y0 && sy - y <= offset.y1)
                                v = std::max(v, original[sy * nx + sx]);
                    expected[y * nx + x] = v;
                }
            // Exact max of input values, including untouched exterior cells.
            CHECK(actual == expected);
        }
    }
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
    const double tip = precise.maximum_xy_reach(0.);
    const NonplanarClearanceProfile profile(precise, tip, .25, 1000);
    const auto head = profile.at(2.1);
    REQUIRE(head.upper_height > 0.);
    CHECK(head.tangent > nonplanar_clearance_cone_tangent(precise, tip, 2.1));
    CHECK(-head.offset.y0 > head.offset.y1);
    // Every reachable vertex remains covered by either the lower cone or
    // the conservative elevated rectangle, including the retained registry.
    for (const auto &slab : precise.slices) {
        if (slab.is_box || slab.height > 2.1) continue;
        for (const Polygon &shape : slab.polygons)
            for (const Point &p : shape.points) {
                const double x = unscale<double>(p.x()), y = unscale<double>(p.y());
                const bool cone = head.tangent * (std::hypot(x, y) - tip) <= slab.height + 1e-9;
                const bool upper = head.upper_height <= slab.height &&
                    x >= .25 * head.offset.x0 && x <= .25 * head.offset.x1 &&
                    y >= .25 * head.offset.y0 && y <= .25 * head.offset.y1;
                CHECK((cone || upper));
            }
    }
    CHECK(std::any_of(precise.slices.begin(), precise.slices.end(), [](const auto &slice) {
        return slice.is_box && std::abs(slice.height - 29.) < 1e-6;
    }));
}
