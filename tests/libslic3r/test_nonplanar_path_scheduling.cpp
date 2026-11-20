#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/NonplanarPathScheduling.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;

namespace {
SequentialGantryGeometry head()
{
    SequentialGantryGeometry geometry;
    const Polygons footprint{Polygon::new_scale({{-0.54, -0.54}, {0.54, -0.54}, {0.54, 0.54}, {-0.54, 0.54}})};
    geometry.slices.push_back({0., false, footprint});
    geometry.slices.push_back({0.025, false, footprint});
    return geometry;
}

ExtrusionPath path(const std::vector<Vec3d> &points)
{
    ExtrusionPath result(erTopSolidInfill, 0.08, 0.4f, 0.2f);
    result.z_contoured = result.nonplanar_shell = true;
    for (const Vec3d &p : points)
        result.polyline.points.emplace_back(scale_(p.x()), scale_(p.y()), scale_(p.z()));
    return result;
}

double volume(const ExtrusionPath &path)
{
    double value = 0.;
    for (size_t i = 1; i < path.polyline.points.size(); ++i) {
        const Vec3d delta = path.polyline.points[i].cast<double>() - path.polyline.points[i - 1].cast<double>();
        value += unscale_(delta.head<2>().norm()) * path.mm3_per_mm * (path.np_flow.empty() ? 1. : path.np_flow[i - 1]);
    }
    return value;
}
}

TEST_CASE("Height bands preserve curved geometry and deposited volume", "[NonplanarPathScheduling]")
{
    const double quantum = GENERATE(0.001, 0.0001);
    const double owner = 4.00037;
    ExtrusionPath source = path({{0., 0., 0.}, {5.123457, 0.987653, 0.6}, {0., 0., 0.}});
    source.np_flow = {0.8f, 1.2f};
    CHECK(check_toolpath_self_clearance({{0., 0., owner}, {5.123457, 0.987653, owner + 0.6},
        {0., 0., owner}}, source.width, head(), source.height));
    const auto scheduled = schedule_nonplanar_course_bands({&source}, owner, head(), quantum, 1000);
    REQUIRE(scheduled);
    CHECK(scheduled->band_height + 2. * quantum < 0.0251);
    double total = 0.;
    std::vector<PrintedToolpathObstacle> deposited;
    for (const auto &fragment : scheduled->paths) {
        CHECK(fragment.source_index == 0);
        CHECK(fragment.path.role() == source.role());
        CHECK(fragment.path.nonplanar_shell);
        CHECK(fragment.path.z_contoured);
        CHECK_THAT(fragment.path.width, Catch::Matchers::WithinAbs(source.width, 0.));
        total += volume(fragment.path);
        std::vector<Vec3d> points;
        for (const Point3 &p : fragment.path.polyline.points) {
            const Vec3d original = p.cast<double>() * SCALING_FACTOR;
            const Vec3d direction(5.123457, 0.987653, 0.6);
            const double t = std::clamp(original.dot(direction) / direction.squaredNorm(), 0., 1.);
            CHECK((original - t * direction).norm() <= 2. * SCALING_FACTOR);
            Vec3d physical = original;
            // A fractional global translation changes the writer rounding phase.
            physical.z() = std::round((owner + original.z() + 0.00029) / quantum) * quantum;
            points.push_back(physical);
        }
        CHECK_FALSE(check_toolpath_self_clearance(points, fragment.path.width, head(), fragment.path.height));
        for (size_t i = 1; i < points.size(); ++i)
            CHECK_FALSE(check_nonplanar_deposition_clearance(points[i - 1], points[i], head(), deposited, fragment.path.height));
        deposited.push_back(make_printed_toolpath_obstacle(points, fragment.path.width));
    }
    CHECK_THAT(total, Catch::Matchers::WithinRel(volume(source), 2e-7));
    CHECK(source.polyline.points.size() == 3);
    CHECK(source.np_flow.size() == 2);
}

TEST_CASE("Band scheduling declines unsafe or overbudget courses without mutation", "[NonplanarPathScheduling]")
{
    ExtrusionPath source = path({{0., 0., 0.}, {5., 0., 1.}});
    const Points3 original = source.polyline.points;
    CHECK_FALSE(schedule_nonplanar_course_bands({&source}, 0., head(), 0.001, 2));
    CHECK_FALSE(schedule_nonplanar_course_bands({&source}, 0., head(), 0.1, 1000));
    CHECK(source.polyline.points == original);
    ExtrusionPath many_segments = path({{0., 0., 0.}, {1., 0., 0.}, {2., 0., 0.}, {3., 0., 0.}});
    CHECK_FALSE(schedule_nonplanar_course_bands({&many_segments}, 0., head(), 0.001, 2));
    const ExtrusionPath near_grid = path({{0., 0., 0.}, {0.0001, 0.00007, 0.6}});
    CHECK_FALSE(schedule_nonplanar_course_bands({&near_grid}, 0., head(), 0.001, 1000));
    source.np_flow = {1.f, 1.f};
    CHECK_FALSE(schedule_nonplanar_course_bands({&source}, 0., head(), 0.001, 1000));
    source.np_flow.clear();
    CHECK_THROWS_AS(schedule_nonplanar_course_bands({&source}, 0., head(), 0.001, 1000,
        [] { throw std::runtime_error("canceled"); }), std::runtime_error);
    ExtrusionPath ironing(erIroning, 0.08, 0.4f, 0.2f);
    ironing.polyline = source.polyline;
    ironing.nonplanar_shell = ironing.z_contoured = true;
    CHECK_FALSE(schedule_nonplanar_course_bands({&ironing}, 0., head(), 0.001, 1000));
}

TEST_CASE("Band scheduling chooses a smaller positive band at an exact margin boundary", "[NonplanarPathScheduling]")
{
    auto geometry = head();
    constexpr double quantum = 0.001;
    geometry.slices[1].height = 10. * quantum + 2. * quantum + 8. * SCALING_FACTOR - 1e-4;
    const ExtrusionPath source = path({{0., 0., 0.}, {1., 0., 0.01}});
    const auto schedule = schedule_nonplanar_course_bands({&source}, 0., geometry, quantum, 100);
    REQUIRE(schedule);
    CHECK(schedule->band_height + 2. * quantum + 8. * SCALING_FACTOR < geometry.slices[1].height + 1e-4);
}

TEST_CASE("Course repair detects obstruction by a separate individually clear path", "[NonplanarPathScheduling][Regression]")
{
    const std::vector<Vec3d> high_points{{0., 0., 0.1}, {10., 0., 0.2}};
    const std::vector<Vec3d> low_points{{0., 0.5, 0.}, {10., 0.5, 0.1}};
    ExtrusionPath high = path(high_points), low = path(low_points);
    high.np_flow = {0.8f};
    low.np_flow = {1.2f};
    // The former per-path repair trigger sees neither obstruction.
    CHECK_FALSE(check_toolpath_self_clearance(high_points, high.width, head(), high.height));
    CHECK_FALSE(check_toolpath_self_clearance(low_points, low.width, head(), low.height));
    const auto collision = nonplanar_course_has_interpath_collision({&high, &low}, 0., head(), 1000, 100000);
    REQUIRE(collision.has_value());
    REQUIRE(*collision);
    const auto schedule = schedule_nonplanar_course_bands({&high, &low}, 0., head(), 0.001, 1000);
    REQUIRE(schedule);
    REQUIRE(schedule->paths.size() == 2);
    CHECK_THAT(schedule->band_height, Catch::Matchers::WithinAbs(0., 0.));
    CHECK(schedule->paths[0].source_index == 1);
    CHECK(schedule->paths[1].source_index == 0);
    CHECK(schedule->paths[0].path.polyline.points == low.polyline.points);
    CHECK(schedule->paths[1].path.polyline.points == high.polyline.points);
    CHECK(schedule->paths[0].path.np_flow == low.np_flow);
    CHECK(schedule->paths[1].path.np_flow == high.np_flow);
    std::vector<PrintedToolpathObstacle> deposited;
    double volumes[2] = {0., 0.};
    for (const auto &fragment : schedule->paths) {
        REQUIRE(fragment.source_index < 2);
        const ExtrusionPath &source = fragment.source_index == 0 ? high : low;
        CHECK_THAT(fragment.path.width, Catch::Matchers::WithinAbs(source.width, 0.));
        CHECK(fragment.path.role() == source.role());
        volumes[fragment.source_index] += volume(fragment.path);
        std::vector<Vec3d> points;
        for (const Point3 &point : fragment.path.polyline.points)
            points.emplace_back(point.cast<double>() * SCALING_FACTOR);
        CHECK_FALSE(check_toolpath_self_clearance(points, fragment.path.width, head(), fragment.path.height));
        for (size_t i = 1; i < points.size(); ++i)
            CHECK_FALSE(check_nonplanar_deposition_clearance(points[i - 1], points[i], head(), deposited, fragment.path.height));
        deposited.push_back(make_printed_toolpath_obstacle(points, fragment.path.width));
    }
    CHECK_THAT(volumes[0], Catch::Matchers::WithinRel(volume(high), 2e-7));
    CHECK_THAT(volumes[1], Catch::Matchers::WithinRel(volume(low), 2e-7));
    const auto clear = nonplanar_course_has_interpath_collision({&low, &high}, 0., head(), 1000, 100000);
    REQUIRE(clear.has_value());
    CHECK_FALSE(*clear);
}

TEST_CASE("Whole-path ordering retains band repair for self-collision or exhausted work budget", "[NonplanarPathScheduling][Regression]")
{
    const bool over_budget = GENERATE(false, true);
    ExtrusionPath high = path({{0., 0., 0.1}, {10., 0., 0.2}});
    ExtrusionPath low = path({{0., 0.5, 0.}, {5., 0.5, 0.6}, {0., 0.5, 0.}});
    if (over_budget) {
        high.polyline.points.clear();
        low.polyline.points.clear();
        // Even individually clear paths cannot bypass the exact-check budget.
        for (int i = 0; i <= 400; ++i) {
            high.polyline.points.emplace_back(scale_(i * 0.1), 0., scale_(0.1));
            low.polyline.points.emplace_back(scale_(i * 0.1), scale_(0.5), 0.);
        }
    }
    const Points3 original_high = high.polyline.points, original_low = low.polyline.points;
    const auto schedule = schedule_nonplanar_course_bands({&high, &low}, 0., head(), 0.001, 2000);
    REQUIRE(schedule);
    CHECK(schedule->band_height > 0.);
    CHECK(high.polyline.points == original_high);
    CHECK(low.polyline.points == original_low);
    double total = 0.;
    for (const auto &fragment : schedule->paths) total += volume(fragment.path);
    CHECK_THAT(total, Catch::Matchers::WithinRel(volume(high) + volume(low), 2e-7));
}

TEST_CASE("Interpath repair detection declines exhausted budgets and honors cancellation", "[NonplanarPathScheduling]")
{
    const ExtrusionPath first = path({{0., 0., 0.}, {1., 0., 0.}});
    const ExtrusionPath second = path({{0., 5., 0.}, {1., 5., 0.}});
    CHECK_FALSE(nonplanar_course_has_interpath_collision({&first, &second}, 0., head(), 1, 100).has_value());
    CHECK_FALSE(nonplanar_course_has_interpath_collision({&first, &second}, 0., head(), 2, 0).has_value());
    CHECK_FALSE(nonplanar_course_has_interpath_collision({nullptr}, 0., head(), 2, 100).has_value());
    CHECK_THROWS_AS(nonplanar_course_has_interpath_collision({&first, &second}, 0., head(), 2, 100,
        [] { throw std::runtime_error("canceled"); }), std::runtime_error);
}

TEST_CASE("Interpath repair detection rejects geometry outside arithmetic bounds", "[NonplanarPathScheduling]")
{
    ExtrusionPath source = path({{0., 0., 0.}, {1., 0., 0.}});
    source.width = std::numeric_limits<float>::max();
    CHECK_FALSE(nonplanar_course_has_interpath_collision({&source}, 0., head(), 10, 100).has_value());
    source.width = 0.4f;
    source.polyline.points.front().x() = std::numeric_limits<coord_t>::max();
    CHECK_FALSE(nonplanar_course_has_interpath_collision({&source}, 0., head(), 10, 100).has_value());
    source.polyline.points.front().x() = 0;
    auto oversized = head();
    // A translated, valid rectangle still exceeds the safe arithmetic range.
    const coord_t shift = std::numeric_limits<coord_t>::max() / 8;
    for (auto &slice : oversized.slices)
        for (Polygon &polygon : slice.polygons)
            for (Point &point : polygon.points) point.x() += shift;
    REQUIRE(oversized.validation_error().empty());
    CHECK_FALSE(nonplanar_course_has_interpath_collision({&source}, 0., oversized, 10, 100).has_value());
}
