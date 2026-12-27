#include <catch2/catch_all.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <array>
#include <algorithm>
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <stdexcept>
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/libslic3r.h"
#include <string>
#include <vector>
#include <utility>

#include <boost/filesystem.hpp>

#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/NonplanarCollision.hpp"
#include "libslic3r/NonplanarSelfClearance.hpp"
#include "libslic3r/Format/STL.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Utils.hpp"
#include "test_utils.hpp"

using namespace Slic3r;

namespace {

Polygon rectangle(double min_x, double min_y, double max_x, double max_y)
{
    return Polygon::new_scale({{min_x, min_y}, {max_x, min_y},
                               {max_x, max_y}, {min_x, max_y}});
}

PrintedToolpathObstacle obstacle(double top_z, double min_x, double min_y,
                                 double max_x, double max_y)
{
    return {top_z, {rectangle(min_x, min_y, max_x, max_y)}};
}

SequentialGantryGeometry square_toolhead(double height, double radius)
{
    SequentialGantryGeometry geometry;
    geometry.slices.push_back({height, false,
        {rectangle(-radius, -radius, radius, radius)}});
    return geometry;
}

} // namespace

TEST_CASE("Rejected moves retain their tested head band and obstacle for inspection", "[SequentialGantryGeometry][NonplanarCollision]")
{
    auto gantry = square_toolhead(0., .2);
    gantry.slices.push_back({1., false, {rectangle(-2., -2., 2., 2.)}});
    const Vec3d a(10., 5., 5.), b(10., 9., 5.);
    std::vector<PrintedToolpathObstacle> material{obstacle(6.5, 11., 6., 11.5, 7.)};
    const auto hit = check_nonplanar_deposition_clearance(a, b, gantry, material, .2);
    REQUIRE(hit);
    REQUIRE(hit.slice_index == 1);
    const NonplanarCollision retained(a, b, gantry, hit.slice_index, material.at(hit.obstacle_index));
    material.clear();
    gantry.slices.clear();
    CHECK(retained.from.isApprox(a));
    CHECK(retained.to.isApprox(b));
    CHECK_THAT(retained.band_height, Catch::Matchers::WithinAbs(1., 1e-8));
    const BoundingBox head_bounds = get_extents(retained.head_band);
    CHECK(head_bounds.min == Point::new_scale(-2., -2.));
    CHECK(head_bounds.max == Point::new_scale(2., 2.));
    CHECK_THAT(retained.obstacle_top, Catch::Matchers::WithinAbs(6.5, 1e-8));
    const BoundingBox obstacle_bounds = get_extents(retained.obstacle);
    CHECK(obstacle_bounds.min == Point::new_scale(11., 6.));
    CHECK(obstacle_bounds.max == Point::new_scale(11.5, 7.));
}

TEST_CASE("Swept toolhead bands preserve anisotropic clearance extents", "[SequentialGantryGeometry]")
{
    const Polygon shape = rectangle(-1., -20., 1., 20.);
    const Polygon swept = swept_toolhead_polygon(shape, Point::new_scale(10., 30.), Point::new_scale(12., 33.));
    const BoundingBox bounds = get_extents(swept.points);
    CHECK(bounds.min == Point::new_scale(9., 10.));
    CHECK(bounds.max == Point::new_scale(13., 53.));
    CHECK_FALSE(swept.contains(Point::new_scale(25., 31.)));
    CHECK(swept.contains(Point::new_scale(11., 50.)));
}

TEST_CASE("Concave toolhead bands retain open recesses during collision checks", "[SequentialGantryGeometry][Regression]")
{
    SequentialGantryGeometry gantry;
    gantry.slices.push_back({1., false, {Polygon::new_scale({
        {-3., -3.}, {3., -3.}, {3., -1.}, {-1., -1.}, {-1., 3.}, {-3., 3.}})}});
    const int bead_kind = GENERATE(0, 1, 2);
    const auto material = [bead_kind](double x, double y) {
        return bead_kind == 0 ? obstacle(2., x - 0.1, y - 0.1, x + 0.1, y + 0.1) :
            make_printed_toolpath_obstacle({Vec3d(x, y - 0.1, 2.),
                Vec3d(x, y + 0.1, bead_kind == 2 ? 2.1 : 2.)}, 0.2);
    };
    const std::vector<PrintedToolpathObstacle> recess{material(1., 1.)};
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0., 0., 0.), gantry, recess));
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0.5, 0., 0.), gantry, recess));
    // Endpoints are clear but the vertical arm crosses the obstacle en route.
    CHECK_FALSE(check_toolhead_clearance(Vec3d(6., 0., 0.), Vec3d(6., 0., 0.), gantry, recess));
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(6., 0., 0.), gantry, recess));
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0., 0., 0.), gantry,
        std::vector<PrintedToolpathObstacle>{material(-2., 1.)}));
}

TEST_CASE("Toolhead mesh hole contours remain open only while the whole sweep clears them", "[SequentialGantryGeometry][Regression]")
{
    SequentialGantryGeometry gantry;
    Polygon hole = rectangle(-2., -2., 2., 2.);
    hole.reverse();
    gantry.slices.push_back({1., false, {rectangle(-3., -3., 3., 3.), hole}});
    const int bead_kind = GENERATE(0, 1, 2);
    const auto material = [bead_kind](double x) {
        return bead_kind == 0 ? obstacle(2., x - 0.1, -0.1, x + 0.1, 0.1) :
            make_printed_toolpath_obstacle({Vec3d(x, -0.1, 2.),
                Vec3d(x, 0.1, bead_kind == 2 ? 2.1 : 2.)}, 0.2);
    };
    const std::vector<PrintedToolpathObstacle> in_hole{material(0.)};
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0., 0., 0.), gantry, in_hole));
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(1., 0., 0.), gantry, in_hole));
    CHECK_FALSE(check_toolhead_clearance(Vec3d(6., 0., 0.), Vec3d(6., 0., 0.), gantry, in_hole));
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(6., 0., 0.), gantry, in_hole));
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0., 0., 0.), gantry,
        std::vector<PrintedToolpathObstacle>{material(2.5)}));
}

TEST_CASE("Concave sweep reuse distinguishes each height-clipped travel interval", "[SequentialGantryGeometry][Regression]")
{
    SequentialGantryGeometry gantry;
    Polygon hole = rectangle(-2., -2., 2., 2.);
    hole.reverse();
    gantry.slices.push_back({1., false, {rectangle(-3., -3., 3., 3.), hole}});
    const bool descending = GENERATE(false, true);
    const Vec3d a(0., 0., 0.), b(4., 0., 4.);
    const auto &from = descending ? b : a;
    const auto &to = descending ? a : b;
    const auto bead = [](double z) {
        return make_printed_toolpath_obstacle({Vec3d(0., -.1, z), Vec3d(0., .1, z)}, .2);
    };
    // The first two obstacles see the same short sweep; both stay inside
    // the bore. The taller third bead reaches the arm of the same band.
    std::vector<PrintedToolpathObstacle> obstacles{bead(1.5), obstacle(1.5, -.1, -.1, .1, .1)};
    CHECK_FALSE(check_toolhead_clearance(from, to, gantry, obstacles, {}, 1e-4, .1));
    obstacles.push_back(bead(3.3));
    const auto collision = check_toolhead_clearance(from, to, gantry, obstacles, {}, 1e-4, .1);
    REQUIRE(collision);
    CHECK(collision.obstacle_index == 2);
    CHECK(collision.slice_index == 0);
}

TEST_CASE("Reachable band prefixes preserve exact collision ordering and fallback semantics", "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry ordered = square_toolhead(0., 0.5);
    for (double height : {0.025, 0.1, 4., 8.})
        ordered.slices.push_back({height, false, {rectangle(-0.7, -0.7, 0.7, 0.7)}});
    SequentialGantryGeometry full_scan = ordered;
    // Only unreachable high bands change order, forcing the full-scan path
    // without changing any possible first collision or its original index.
    std::swap(full_scan.slices[3], full_scan.slices[4]);
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(1.04, -0.5, -0.5, 0.5, 0.5),
        make_printed_toolpath_obstacle({Vec3d(1., -1., 1.), Vec3d(1., 1., 1.2)}, 0.4)};
    for (double z : {0.9, 1., 1.015, 1.04, 1.2, 2.}) {
        for (double x : {-2., 0., 0.8, 2.}) {
            const Vec3d from(x, 0., z), to(x + 0.1, 0., z + 0.01);
            const auto compare = [](ToolheadCollision a, ToolheadCollision b) {
                CHECK(bool(a) == bool(b));
                if (a && b) {
                    CHECK(a.obstacle_index == b.obstacle_index);
                    CHECK(a.slice_index == b.slice_index);
                }
            };
            compare(check_nonplanar_deposition_clearance(from, to, ordered, obstacles, 0.2),
                    check_nonplanar_deposition_clearance(from, to, full_scan, obstacles, 0.2));
            compare(check_toolhead_clearance(from, to, ordered, obstacles),
                    check_toolhead_clearance(from, to, full_scan, obstacles));
        }
    }
    SequentialGantryGeometry unsorted = square_toolhead(4., 0.5);
    unsorted.slices.push_back({0., false, {rectangle(-0.5, -0.5, 0.5, 0.5)}});
    const auto late_hit = check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0.1, 0., 0.), unsorted,
        std::vector<PrintedToolpathObstacle>{obstacle(0.5, -1., -1., 1., 1.)});
    REQUIRE(late_hit);
    CHECK(late_hit.slice_index == 1);
    // Negative epsilon expands the vertical collision interval and therefore
    // deliberately disables the nonnegative-tolerance height bound.
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.), Vec3d(0.1, 0., 0.), square_toolhead(1., 0.5),
        std::vector<PrintedToolpathObstacle>{obstacle(0.9, -1., -1., 1., 1.)}, {}, -0.2));
}

TEST_CASE("Local polygon clipping preserves unpruned obstacle intersection results", "[SequentialGantryGeometry]")
{
    Polygon remote_ring;
    for (int x = -100; x < 100; ++x) remote_ring.points.push_back(Point::new_scale(x, -100.));
    for (int y = -100; y < 100; ++y) remote_ring.points.push_back(Point::new_scale(100., y));
    for (int x = 100; x > -100; --x) remote_ring.points.push_back(Point::new_scale(x, 100.));
    for (int y = 100; y > -100; --y) remote_ring.points.push_back(Point::new_scale(-100., y));
    Polygon hole = rectangle(-2., -2., 2., 2.);
    hole.reverse();
    const Polygon concave = Polygon::new_scale({{-10., -10.}, {10., -10.}, {10., -1.},
        {0., -1.}, {0., 1.}, {10., 1.}, {10., 10.}, {-10., 10.}});
    const std::vector<Polygons> footprints{{remote_ring}, {remote_ring, hole}, {concave},
        {rectangle(-2., -2., 2., 2.)}, {rectangle(50., 50., 60., 60.)}};
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.5);
    for (const Polygons &footprint : footprints) {
        const std::vector<PrintedToolpathObstacle> obstacles{{2., footprint}};
        for (double x : {-100.5, -10.5, -2.5, -1.5, 0., 1.5, 2.5, 10.5, 100.5}) {
            for (double clearance : {-0.1, 0., 0.2}) {
                const Vec3d from(x, 0., 1.), to(x, 0.25, 1.);
                const Polygon swept = swept_toolhead_polygon(gantry.slices.front().polygons.front(),
                    Point::new_scale(from.x(), from.y()), Point::new_scale(to.x(), to.y()));
                const Polygons envelope = clearance > 0. ? offset(swept, float(scale_(clearance)), jtRound) : Polygons{swept};
                const bool unpruned = !intersection(envelope, footprint).empty();
                const auto collision = check_toolhead_clearance(from, to, gantry, obstacles, {}, 1e-4, clearance);
                CHECK(bool(collision) == unpruned);
            }
        }
    }
}

TEST_CASE("Cached obstacle filtering preserves deposition and travel collision results", "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 0.54);
    gantry.slices.push_back({0.025, false, {rectangle(-0.6, -0.6, 0.6, 0.6)}});
    ToolheadObstacleBroadphase filter(gantry);
    std::vector<PrintedToolpathObstacle> obstacles;
    std::vector<const PrintedToolpathObstacle *> candidates;
    std::vector<size_t> indices;
    for (int append = 0; append < 6; ++append) {
        obstacles.push_back(make_printed_toolpath_obstacle({Vec3d(append, -1., 1. + 0.02 * append),
            Vec3d(append, 1., 1. + 0.04 * append)}, 0.4));
        REQUIRE(obstacles.back().bbox.defined);
        for (double z : {0.9, 1., 1.025, 1.04, 1.2, 2.}) {
            for (double x : {-10., 0., 0.74, 2., 5., 20.}) {
                const Vec3d start(x, 0., z), end(x + 0.2, 0., z + 0.02);
                filter.select(start, end, obstacles, candidates, indices);
                const auto compare = [&](ToolheadCollision full, ToolheadCollision filtered) {
                    CHECK(bool(full) == bool(filtered));
                    if (full && filtered) {
                        REQUIRE(filtered.obstacle_index < indices.size());
                        CHECK(full.obstacle_index == indices[filtered.obstacle_index]);
                        CHECK(full.slice_index == filtered.slice_index);
                    }
                };
                compare(check_nonplanar_deposition_clearance(start, end, gantry, obstacles, 0.2),
                        check_nonplanar_deposition_clearance(start, end, gantry, candidates, 0.2));
                compare(check_toolhead_clearance(start, end, gantry, obstacles),
                        check_toolhead_clearance(start, end, gantry, candidates));
                const Vec3d above = start + Vec3d(0., 0., 0.1);
                filter.select(start, above, obstacles, candidates, indices);
                compare(check_nonplanar_departure_clearance(start, above, start, gantry, obstacles, 0.2),
                        check_nonplanar_departure_clearance(start, above, start, gantry, candidates, 0.2));
                filter.select(above, start, obstacles, candidates, indices);
                compare(check_nonplanar_departure_clearance(above, start, start, gantry, obstacles, 0.2),
                        check_nonplanar_departure_clearance(above, start, start, gantry, candidates, 0.2));
            }
        }
    }
    // Invalid metadata cannot be pruned merely because its bbox is far away.
    auto malformed = make_printed_toolpath_obstacle({Vec3d(100., 100., 0.), Vec3d(101., 100., 0.)}, 0.4);
    malformed.centerline_z = {std::numeric_limits<double>::quiet_NaN(), 0.};
    obstacles.push_back(malformed);
    filter.select(Vec3d(0., 0., 100.), Vec3d(1., 0., 100.), obstacles, candidates, indices);
    REQUIRE(indices.size() == 1);
    CHECK(indices.front() == obstacles.size() - 1);
    obstacles.clear();
    filter.select(Vec3d(0., 0., 100.), Vec3d(1., 0., 100.), obstacles, candidates, indices);
    for (int i = 0; i < 8; ++i) obstacles.push_back(obstacle(0., 100., 100., 101., 101.));
    filter.select(Vec3d(0., 0., 100.), Vec3d(1., 0., 100.), obstacles, candidates, indices);
    CHECK(indices.size() == obstacles.size());
}

TEST_CASE("A high obstacle does not widen the clearance search for low beads", "[SequentialGantryGeometry][Regression]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 0.54);
    gantry.slices.push_back({2., false, {rectangle(-18., -18., 18., 18.)}});
    // Near-equal heights may arrive in the opposite order; this must not
    // break the auxiliary Z index or change the reported slice identity.
    gantry.slices.push_back({2. - 0.5 * EPSILON, false, {rectangle(-22., -22., 22., 22.)}});
    ToolheadObstacleBroadphase filter(gantry);
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(1.5, 10., 0., 11., 1.), obstacle(4., 20., 0., 21., 1.),
        obstacle(1.5, 0., 0., 1., 1.), obstacle(1.6, -12., 0., -11., 1.)};
    std::vector<const PrintedToolpathObstacle *> candidates;
    std::vector<size_t> indices;
    const Vec3d start(0., 0., 1.5), end(1., 0., 1.);
    filter.select(start, end, obstacles, candidates, indices);
    REQUIRE(indices.size() == 2);
    CHECK(indices[0] == 1);
    CHECK(indices[1] == 2);
    const auto exhaustive = check_nonplanar_deposition_clearance(start, end, gantry, obstacles, 0.2);
    const auto pruned = check_nonplanar_deposition_clearance(start, end, gantry, candidates, 0.2);
    REQUIRE(exhaustive);
    REQUIRE(pruned);
    CHECK(indices.at(pruned.obstacle_index) == exhaustive.obstacle_index);
    CHECK(pruned.slice_index == exhaustive.slice_index);
}

TEST_CASE("Height indexed obstacle queries preserve source order across descending paths", "[SequentialGantryGeometry][Regression]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 0.54);
    gantry.slices.push_back({0.025, false, {rectangle(-0.6, -0.6, 0.6, 0.6)}});
    ToolheadObstacleBroadphase filter(gantry);
    std::vector<PrintedToolpathObstacle> obstacles;
    std::vector<const PrintedToolpathObstacle *> candidates;
    std::vector<size_t> indices;
    std::mt19937 random(1729);
    std::uniform_real_distribution<double> height(0., 8.);
    for (size_t i = 0; i < 24; ++i) {
        const double z = i % 4 == 0 ? 4. : height(random);
        const double x = double(i % 5);
        obstacles.push_back(make_printed_toolpath_obstacle(
            {Vec3d(x, -1., z), Vec3d(x, 1., z - 0.2)}, 0.4));
        // Nonmonotonic queries must not consume the index's lower layers.
        for (double query_z : {10., 0., 6., 2., 4., 8., 1.}) {
            for (double direction : {-1., 1.}) {
                const Vec3d start(0., 0., query_z), end(4., 0., query_z + direction * 0.5);
                filter.select(start, end, obstacles, candidates, indices);
                CHECK(std::is_sorted(indices.begin(), indices.end()));
                REQUIRE(candidates.size() == indices.size());
                for (size_t candidate = 0; candidate < candidates.size(); ++candidate)
                    CHECK(candidates[candidate] == &obstacles[indices[candidate]]);
                const auto compare = [&](ToolheadCollision full, ToolheadCollision filtered) {
                    CHECK(bool(full) == bool(filtered));
                    if (full && filtered) {
                        REQUIRE(filtered.obstacle_index < indices.size());
                        CHECK(full.obstacle_index == indices[filtered.obstacle_index]);
                        CHECK(full.slice_index == filtered.slice_index);
                    }
                };
                compare(check_nonplanar_deposition_clearance(start, end, gantry, obstacles, 0.2),
                        check_nonplanar_deposition_clearance(start, end, gantry, candidates, 0.2));
                compare(check_toolhead_clearance(start, end, gantry, obstacles),
                        check_toolhead_clearance(start, end, gantry, candidates));
            }
        }
    }
    // Invalid entries interspersed with valid heights must survive even a
    // query above every finite obstacle, in their original source order.
    for (double invalid : {std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()}) {
        obstacles.push_back(obstacle(invalid, 100., 100., 101., 101.));
        obstacles.push_back(obstacle(-100., 100., 100., 101., 101.));
    }
    filter.select(Vec3d(0., 0., 100.), Vec3d(1., 0., 100.), obstacles, candidates, indices);
    REQUIRE(indices.size() == 2);
    CHECK(indices[0] == 24);
    CHECK(indices[1] == 26);
}

TEST_CASE("Swept gantry geometry detects collisions between move endpoints",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(2., 1.);
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(4., 4.5, -0.5, 5.5, 0.5)};

    const ToolheadCollision collision = check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(10., 0., 1.), gantry, obstacles);

    REQUIRE(collision);
    CHECK(collision.type == ToolheadCollisionType::GantryGeometry);
    CHECK(collision.obstacle_index == 0);
    CHECK(collision.slice_index == 0);
}

TEST_CASE("Material on the deposition plane does not collide with the toolhead",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 1.);
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(1., 4.5, -0.5, 5.5, 0.5)};

    CHECK_FALSE(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(10., 0., 1.), gantry, obstacles));
}

TEST_CASE("Rising moves only sweep the gantry below an obstacle",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.5);
    const std::vector<PrintedToolpathObstacle> low_obstacle{
        obstacle(3., 8., -0.25, 9., 0.25)};
    const std::vector<PrintedToolpathObstacle> high_obstacle{
        obstacle(3., 1., -0.25, 2., 0.25)};

    CHECK_FALSE(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(10., 0., 5.), gantry, low_obstacle));
    CHECK(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(10., 0., 5.), gantry, high_obstacle));
}

TEST_CASE("Fallback angle expands the toolhead envelope above the nozzle",
          "[SequentialGantryGeometry]")
{
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(8., 3., -0.25, 4., 0.25)};
    const ToolheadClearanceFallback straight{0.5, 10., 0.};
    const ToolheadClearanceFallback angled{0.5, 10., 30.};

    CHECK_FALSE(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(1., 0., 1.), {}, obstacles, straight));
    const ToolheadCollision collision = check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(1., 0., 1.), {}, obstacles, angled);
    REQUIRE(collision);
    CHECK(collision.type == ToolheadCollisionType::FallbackEnvelope);
}

TEST_CASE("Sloped bead clearance retains endpoint heights and interior extrema",
          "[SequentialGantryGeometry][SlopedObstacle]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.1);
    auto bead = make_printed_toolpath_obstacle({{0., 0., 1.}, {10., 0., 3.}}, 0.2);
    REQUIRE(bead.centerline_z.size() == 2);
    const auto collides = [&](const Vec3d &a, const Vec3d &b, const PrintedToolpathObstacle &item) {
        return bool(check_toolhead_clearance(a, b, gantry, {item}));
    };
    CHECK_FALSE(collides({0., 0., 1.2}, {0., 0., 4.}, bead));
    CHECK_FALSE(collides({0., 0., 4.}, {0., 0., 1.2}, bead));
    CHECK(collides({10., 0., 2.}, {10., 0., 4.}, bead));
    CHECK(collides({5., -1., 1.9}, {5., 1., 1.9}, bead));
    CHECK_FALSE(collides({5., -1., 2.2}, {5., 1., 2.2}, bead));
    // The finite nozzle footprint still intersects an uphill neighbor even
    // at the last deposited endpoint: there is no last-bead exemption.
    CHECK(collides({0., 0., 1.}, {0., 0., 4.}, bead));
    auto unknown = bead;
    unknown.centerline_z.clear();
    CHECK(collides({0., 0., 1.2}, {0., 0., 4.}, unknown));
    unknown.centerline_z = {1.}; // Invalid profile must stay conservative.
    CHECK(collides({0., 0., 1.2}, {0., 0., 4.}, unknown));
    unknown = bead;
    unknown.centerline_z = {1., 2.}; // Max Z disagrees with the known envelope.
    CHECK(collides({0., 0., 1.2}, {0., 0., 4.}, unknown));
    unknown.centerline_z = {1., 4.}; // Never lower contradictory known heights.
    CHECK(collides({10., 0., 3.5}, {10., 0., 5.}, unknown));
    unknown.line_width = std::numeric_limits<double>::infinity();
    CHECK(collides({0., 0., 1.2}, {0., 0., 4.}, unknown));
    CHECK_THROWS(make_printed_toolpath_obstacle({{0., 0., 1.}, {1., 0., 1.}},
        std::numeric_limits<double>::infinity()));
    auto singleton = obstacle(3., -0.1, -0.1, 0.1, 0.1);
    singleton.line_width = 0.2;
    singleton.centerline.points = {Point(0, 0)};
    singleton.centerline_z = {3.};
    CHECK(collides({0., 0., 1.2}, {0., 0., 4.}, singleton));
    const auto peak = make_printed_toolpath_obstacle({{0., 0., 1.}, {5., 0., 4.}, {10., 0., 1.}}, 0.2);
    CHECK(collides({5., -1., 3.}, {5., 1., 3.}, peak));
    CHECK_FALSE(collides({0., 0., 1.3}, {0., 0., 5.}, peak));
    const auto flat = make_printed_toolpath_obstacle({{0., 0., 1.}, {10., 0., 1.}}, 0.2);
    CHECK(flat.centerline_z.empty());
    CHECK_FALSE(collides({0., 0., 1.}, {10., 0., 1.}, flat));
    // Vertical travel maps to a line in relative XY, and a vertical bead to
    // a point. Neither degeneracy may disappear through convex-hull creation.
    const auto vertical = make_printed_toolpath_obstacle({{0., 0., 1.}, {0., 0., 3.}}, 0.2);
    CHECK(collides({0., 0., 2.}, {0., 0., 4.}, vertical));
    CHECK_FALSE(collides({1., 0., 2.}, {1., 0., 4.}, vertical));
}

TEST_CASE("Non-planar fallback cone starts at the largest configured nozzle",
          "[SequentialGantryGeometry]")
{
    FullPrintConfig config;
    config.nozzle_diameter.values = {0.4, 0.6};
    config.extruder_clearance_radius.value = 40.;
    config.extruder_clearance_height_to_rod.value = 25.;
    config.nonplanar_toolhead_clearance_angle.value = 35.;

    const ToolheadClearanceFallback cone = make_nonplanar_clearance_cone(config);

    CHECK_THAT(cone.radius, Catch::Matchers::WithinAbs(0.3, EPSILON));
    CHECK_THAT(cone.height, Catch::Matchers::WithinAbs(25., EPSILON));
    CHECK_THAT(cone.angle_degrees, Catch::Matchers::WithinAbs(35., EPSILON));
}

TEST_CASE("Fallback clearance cone is rotationally symmetric",
          "[SequentialGantryGeometry]")
{
    const ToolheadClearanceFallback cone{0.2, 10., 30.};
    const double obstacle_radius = 3.;
    const std::vector<PrintedToolpathObstacle> along_x{
        obstacle(8., obstacle_radius, -0.2, obstacle_radius + 0.4, 0.2)};
    const std::vector<PrintedToolpathObstacle> along_y{
        obstacle(8., -0.2, obstacle_radius, 0.2, obstacle_radius + 0.4)};

    const bool x_collision = bool(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(0.5, 0., 1.), {}, along_x, cone));
    const bool y_collision = bool(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(0., 0.5, 1.), {}, along_y, cone));

    CHECK(x_collision == y_collision);
    CHECK(x_collision);
}

TEST_CASE("Detailed gantry geometry takes precedence over the fallback envelope",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.5);
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(8., 3., -0.25, 4., 0.25)};
    const ToolheadClearanceFallback fallback{0.5, 10., 45.};

    CHECK_FALSE(check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(1., 0., 1.), gantry, obstacles, fallback));
}

TEST_CASE("Ordered toolpaths collide with previously deposited extrusion",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.5);
    const PrintedToolpathObstacle printed = make_printed_toolpath_obstacle(
        {Vec3d(4., -1., 2.), Vec3d(4., 1., 2.)}, 0.4);

    REQUIRE_THAT(printed.top_z, Catch::Matchers::WithinAbs(2., EPSILON));
    REQUIRE_FALSE(printed.footprint().empty());
    CHECK(check_toolpath_clearance(
        {Vec3d(0., 0., 1.5), Vec3d(8., 0., 1.5)}, gantry, {printed}));
    CHECK_FALSE(check_toolpath_clearance(
        {Vec3d(0., 3., 1.5), Vec3d(8., 3., 1.5)}, gantry, {printed}));
}

TEST_CASE("Symmetric clearance cone checks extrusion centerlines without polygon expansion",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry;
    const ToolheadClearanceFallback fallback{0.2, 10., 0.};
    const PrintedToolpathObstacle printed = make_printed_toolpath_obstacle(
        {Vec3d(4., -1., 2.), Vec3d(4., 1., 2.)}, 0.4);

    CHECK(check_toolhead_clearance(
        Vec3d(0., 0., 1.5), Vec3d(8., 0., 1.5), gantry, {printed}, fallback));
    CHECK_FALSE(check_toolhead_clearance(
        Vec3d(0., 1.5, 1.5), Vec3d(8., 1.5, 1.5), gantry, {printed}, fallback));
}

TEST_CASE("Gantry broad-phase reach only includes relevant lower slices",
          "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 1.);
    gantry.slices.push_back({20., false, {rectangle(-10., -10., 10., 10.)}});

    CHECK_THAT(gantry.maximum_xy_reach(5.),
               Catch::Matchers::WithinAbs(std::sqrt(2.), EPSILON));
    CHECK_THAT(gantry.maximum_xy_reach(20.),
               Catch::Matchers::WithinAbs(std::sqrt(200.), EPSILON));
}

TEST_CASE("Non-planar gantry geometry uses the physical nozzle at deposition height",
          "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 30.);
    gantry.slices.push_back({2., false, {rectangle(-40., -40., 40., 40.)}});

    gantry.set_nozzle_tip_diameter(0.4);

    CHECK_THAT(gantry.maximum_xy_reach(0.2),
               Catch::Matchers::WithinAbs(0.2, 0.01));
    CHECK_THAT(gantry.maximum_xy_reach(2.),
               Catch::Matchers::WithinAbs(std::sqrt(3200.), EPSILON));
}

TEST_CASE("Bundled CORE One geometry retains the narrow lower hotend envelope",
          "[SequentialGantryGeometry][COREOne]")
{
    struct ResourcesDirGuard {
        std::string original = resources_dir();
        ~ResourcesDirGuard() { set_resources_dir(original); }
    } resources_dir_guard;
    const boost::filesystem::path source_root =
        boost::filesystem::path(__FILE__).parent_path().parent_path().parent_path();
    set_resources_dir((source_root / "resources").string());

    FullPrintConfig config;
    config.printer_notes.value = "PRINTER_MODEL_COREONE";

    SequentialGantryGeometry gantry = load_sequential_gantry_geometry(config);
    REQUIRE_FALSE(gantry.empty());
    gantry.set_nozzle_tip_diameter(0.4);

    CHECK(gantry.maximum_xy_reach(2.01) < 5.0);
    CHECK(gantry.maximum_xy_reach(2.5) > 20.0);
}

TEST_CASE("Every bundled gantry model supplies analyzed non-planar geometry",
          "[SequentialGantryGeometry][Regression]")
{
    struct ResourcesDirGuard {
        std::string original = resources_dir();
        ~ResourcesDirGuard() { set_resources_dir(original); }
    } resources_dir_guard;
    const boost::filesystem::path source_root =
        boost::filesystem::path(__FILE__).parent_path().parent_path().parent_path();
    set_resources_dir((source_root / "resources").string());

    const std::array<const char *, 9> printer_notes{
        "SEQ_ARRANGE_MODEL_COREONE_INDX", "PRINTER_MODEL_MK4", "PRINTER_MODEL_MK4S",
        "PRINTER_MODEL_MK3", "PRINTER_MODEL_MINI", "PRINTER_MODEL_XL",
        "PRINTER_MODEL_COREONE_L", "PRINTER_MODEL_COREONE", "PRINTER_MODEL_HT90"};
    for (const char *notes : printer_notes) {
        CAPTURE(notes);
        FullPrintConfig config;
        config.printer_notes.value = notes;

        SequentialGantryGeometry gantry = load_sequential_gantry_geometry(config);
        REQUIRE_FALSE(gantry.empty());
        // Explicit selection must reuse the curated collision slices, not
        // reinterpret the visualization mesh or require matching printer notes.
        config.printer_notes.value.clear();
        config.sequential_print_gantry_model.value = "builtin:" + boost::filesystem::path(gantry.model_path).filename().string();
        const auto selected = load_sequential_gantry_geometry(config);
        REQUIRE(selected.slices.size() == gantry.slices.size());
        CHECK(selected.model_path == gantry.model_path);
        CHECK_THAT(selected.conservative_clearance_radius(),
                   Catch::Matchers::WithinAbs(gantry.conservative_clearance_radius(), EPSILON));
        CHECK_THAT(selected.clearance_reach().x(), Catch::Matchers::WithinAbs(gantry.clearance_reach().x(), EPSILON));
        CHECK_THAT(selected.clearance_reach().y(), Catch::Matchers::WithinAbs(gantry.clearance_reach().y(), EPSILON));
        gantry.set_nozzle_tip_diameter(0.4);
        CHECK_THAT(gantry.maximum_xy_reach(0.001),
                   Catch::Matchers::WithinAbs(0.2, 0.01));
    }
}

TEST_CASE("Voron reference geometry requires explicit selection and centers the assembled nozzle",
          "[SequentialGantryGeometry][VoronReference][Regression]")
{
    struct ResourcesDirGuard {
        std::string original = resources_dir();
        ~ResourcesDirGuard() { set_resources_dir(original); }
    } resources_dir_guard;
    const boost::filesystem::path source_root =
        boost::filesystem::path(__FILE__).parent_path().parent_path().parent_path();
    set_resources_dir((source_root / "resources").string());
    FullPrintConfig config;
    for (const char *notes : {"", "Voron 2.4", "Stealthburner CW2.5 Revo Voron"}) {
        config.printer_notes.value = notes;
        CHECK(load_sequential_gantry_geometry(config).empty());
    }
    config.sequential_print_gantry_model.value =
        "builtin:voron_stealthburner_CW2.5_RevoVoron_MGN12_330mm_conservative_reference.stl";
    const auto geometry = load_sequential_gantry_geometry(config);
    REQUIRE_FALSE(geometry.empty());
    CHECK(geometry.validation_error().empty());
    REQUIRE(boost::filesystem::file_size(geometry.model_path) < 500000);
    REQUIRE_FALSE(geometry.slices.front().polygons.empty());
    const auto tip = get_extents(geometry.slices.front().polygons);
    CHECK_THAT(geometry.slices.front().height, Catch::Matchers::WithinAbs(0., EPSILON));
    CHECK_THAT(unscale<double>(tip.min.x() + tip.max.x()), Catch::Matchers::WithinAbs(0., 0.002));
    CHECK_THAT(unscale<double>(tip.min.y() + tip.max.y()), Catch::Matchers::WithinAbs(0., 0.002));
    // Fine tip sections must not become a whole-head rectangular exclusion.
    CHECK(unscale<double>(tip.size().x()) < 1.2);
    CHECK(unscale<double>(tip.size().y()) < 1.2);
    // Fixed-X rail reach covers the entire reference span in either direction.
    CHECK(geometry.maximum_xy_reach() >= 330.);
    CHECK(geometry.clearance_reach().x() < 100.);
    CHECK(geometry.clearance_reach().y() > 70.);
}

TEST_CASE("A user gantry STL is converted into conservative collision bands",
          "[SequentialGantryGeometry][Regression]")
{
    ScopedTemporaryFile model_file(".stl");
    TriangleMesh model(its_make_cube(10., 20., 6.));
    model.translate(Vec3f(-5.f, -10.f, 0.f));
    REQUIRE(store_stl(model_file.string().c_str(), &model, true));

    SequentialGantryGeometry gantry =
        process_sequential_gantry_model(model_file.string(), 1.);

    REQUIRE_FALSE(gantry.empty());
    CHECK(gantry.validation_error().empty());
    CHECK(gantry.slices.size() >= 6);
    CHECK_THAT(gantry.clearance_reach().x(), Catch::Matchers::WithinAbs(5., 0.02));
    CHECK_THAT(gantry.clearance_reach().y(), Catch::Matchers::WithinAbs(10., 0.02));
    FullPrintConfig imported;
    imported.sequential_print_gantry_model.value = model_file.string();
    imported.extruder_clearance_radius.value = 75.;
    const auto loaded = load_sequential_gantry_geometry(imported);
    CHECK_THAT(loaded.clearance_reach().x(), Catch::Matchers::WithinAbs(5., 0.02));
    CHECK_THAT(loaded.clearance_reach().y(), Catch::Matchers::WithinAbs(10., 0.02));
    CHECK_THAT(gantry.maximum_xy_reach(),
               Catch::Matchers::WithinAbs(std::sqrt(125.), 0.02));

    gantry.set_nozzle_tip_diameter(0.4);
    CHECK_THAT(gantry.maximum_xy_reach(0.001),
               Catch::Matchers::WithinAbs(0.2, 0.01));
    CHECK(gantry.maximum_xy_reach(0.2) > 10.);
}

TEST_CASE("Dimensioned rectangles share head and gantry clearance without widening low paths",
          "[SequentialGantryGeometry]")
{
    FullPrintConfig config;
    config.sequential_print_gantry_geometry.value = R"({"slices":[
        {"height":0,"polygons":["-1,-1;1,-1;1,1;-1,1"]},
        {"height":4,"polygons":["-12,-8;16,-8;16,10;-12,10"]},
        {"height":25,"type":"box","polygons":["-200,-5;200,-5;200,5;-200,5"]}
    ]})";
    const auto geometry = load_sequential_gantry_geometry(config);
    REQUIRE(geometry.slices.size() == 3);
    CHECK_THAT(geometry.clearance_reach().x(), Catch::Matchers::WithinAbs(16., EPSILON));
    CHECK_THAT(geometry.first_box_height(), Catch::Matchers::WithinAbs(25., EPSILON));
    const Vec3d start(0., 0., 1.), end(1., 0., 1.);
    CHECK_FALSE(check_toolhead_clearance(start, end, geometry, {obstacle(3., 6., -1., 7., 1.)}));
    CHECK(check_toolhead_clearance(start, end, geometry, {obstacle(6., 6., -1., 7., 1.)}));
    CHECK(check_toolhead_clearance(start, end, geometry, {obstacle(30., 60., -1., 61., 1.)}));
}

TEST_CASE("An unrecognized printer profile automatically analyzes its gantry STL",
          "[SequentialGantryGeometry][Regression]")
{
    ScopedTemporaryFile model_file(".stl");
    TriangleMesh model(its_make_cube(8., 8., 4.));
    model.translate(Vec3f(-4.f, -4.f, 0.f));
    REQUIRE(store_stl(model_file.string().c_str(), &model, true));

    FullPrintConfig config;
    config.printer_notes.value = "CUSTOM_UNCATALOGUED_PRINTER";
    config.sequential_print_gantry_geometry.value.clear();
    config.sequential_print_gantry_model.value = model_file.string();
    REQUIRE(config.has("sequential_print_gantry_model"));
    REQUIRE(config.option<ConfigOptionString>("sequential_print_gantry_model") != nullptr);
    CHECK(config.option<ConfigOptionString>("sequential_print_gantry_model")->value ==
          model_file.string());

    const SequentialGantryGeometry gantry =
        load_sequential_gantry_geometry(config);
    REQUIRE_FALSE(gantry.empty());
    CHECK(gantry.validation_error().empty());
    CHECK_THAT(gantry.maximum_xy_reach(),
               Catch::Matchers::WithinAbs(std::sqrt(32.), 0.02));

    // An explicit user model also overrides a recognized bundled family.
    config.printer_notes.value = "PRINTER_MODEL_COREONE";
    const SequentialGantryGeometry overridden =
        load_sequential_gantry_geometry(config);
    REQUIRE_FALSE(overridden.empty());
    CHECK_THAT(overridden.maximum_xy_reach(),
               Catch::Matchers::WithinAbs(std::sqrt(32.), 0.02));
}

TEST_CASE("Invalid gantry slices are rejected with a profile diagnostic",
          "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry gantry = square_toolhead(-1., 1.);
    CHECK_FALSE(gantry.validation_error().empty());
}

TEST_CASE("An STL whose nozzle is not centered is rejected",
          "[SequentialGantryGeometry]")
{
    ScopedTemporaryFile model_file(".stl");
    TriangleMesh model(its_make_cube(4., 4., 4.));
    model.translate(Vec3f(10.f, 10.f, 0.f));
    REQUIRE(store_stl(model_file.string().c_str(), &model, true));

    const SequentialGantryGeometry gantry =
        process_sequential_gantry_model(model_file.string());
    CHECK(gantry.empty());
    CHECK_FALSE(gantry.validation_error().empty());
}

TEST_CASE("Toolhead clearance accepts spatial-index obstacle references",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(2., 1.);
    const PrintedToolpathObstacle printed = obstacle(4., 4.5, -0.5, 5.5, 0.5);
    const std::vector<const PrintedToolpathObstacle *> obstacles{&printed};

    const ToolheadCollision collision = check_toolhead_clearance(
        Vec3d(0., 0., 1.), Vec3d(10., 0., 1.), gantry, obstacles);

    REQUIRE(collision);
    CHECK(collision.type == ToolheadCollisionType::GantryGeometry);
    CHECK(collision.obstacle_index == 0);
}

TEST_CASE("Unmerged extrusion footprints preserve bent-path occupancy",
          "[SequentialGantryGeometry]")
{
    const SequentialGantryGeometry gantry = square_toolhead(0., 0.2);
    const PrintedToolpathObstacle printed = make_printed_toolpath_obstacle(
        {Vec3d(0., 0., 2.), Vec3d(4., 0., 2.), Vec3d(4., 4., 2.)}, 0.4);

    CHECK(check_toolpath_clearance(
        {Vec3d(3., 2., 1.5), Vec3d(5., 2., 1.5)}, gantry, {printed}));
    CHECK_FALSE(check_toolpath_clearance(
        {Vec3d(0., 3., 1.5), Vec3d(2., 3., 1.5)}, gantry, {printed}));
}

TEST_CASE("Flat and rising paths clear their own deposited prefix", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    std::vector<Vec3d> flat, rising;
    for (size_t i = 0; i < 2000; ++i) {
        flat.emplace_back(double(i) * 0.01, 0., 1.);
        rising.emplace_back(double(i) * 0.01, 0., 1. + double(i) * 0.001);
    }
    size_t segment = 99;
    CHECK_FALSE(check_toolpath_self_clearance(flat, 0.4, gantry, 0.2, &segment));
    CHECK(segment == 0);
    CHECK_FALSE(check_toolpath_self_clearance(rising, 0.4, gantry, 0.2, &segment));
}

TEST_CASE("Descending paths detect earlier beads and report both segment identities", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    // The rising second segment is skipped by the height broadphase, but the
    // flat first segment must remain available when the third returns downhill.
    const std::vector<Vec3d> points{{0., 0., 1.}, {2., 0., 1.}, {3., 3., 2.}, {1., 0., 0.5}};
    size_t segment = 0;
    const auto collision = check_toolpath_self_clearance(points, 0.4, gantry, 0.2, &segment);
    REQUIRE(collision);
    CHECK(segment == 3);
    CHECK(collision.obstacle_index == 0);
    CHECK(collision.slice_index == 0);
}

TEST_CASE("Distant gentle descents do not collide with a higher path prefix", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    const std::vector<Vec3d> points{{0., 0., 2.}, {10., 0., 2.}, {110., 0., 1.}};
    CHECK_FALSE(check_toolpath_self_clearance(points, 0.4, gantry, 0.2));
}

TEST_CASE("A long descending segment detects its own deposited portion without tessellation", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    size_t segment = 0;
    const auto hit = check_toolpath_self_clearance({Vec3d(0., 0., 2.), Vec3d(2., 0., 1.)},
                                                  0.4, gantry, 0.2, &segment);
    REQUIRE(hit);
    CHECK(segment == 1);
    CHECK(hit.obstacle_index == 0);
    CHECK(check_toolpath_self_clearance({Vec3d(0., 0., 2.), Vec3d(1., 0., 1.5), Vec3d(2., 0., 1.)},
                                       0.4, gantry, 0.2));
    CHECK_FALSE(check_toolpath_self_clearance({Vec3d(2., 0., 1.), Vec3d(0., 0., 2.)},
                                             0.4, gantry, 0.2));
}

TEST_CASE("Self clearance rejects malformed geometry before reporting a repairable segment", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    const std::vector<Vec3d> points{{0., 0., 1.}, {1., 0., 1.}};
    size_t segment = 99;
    CHECK(check_toolpath_self_clearance(points, 0., gantry, 0.2, &segment));
    CHECK(segment == 0);
    CHECK(check_toolpath_self_clearance(points, 0.4, {}, 0.2, &segment));
    CHECK(segment == 0);
    CHECK(check_toolpath_self_clearance({Vec3d(0., 0., std::numeric_limits<double>::quiet_NaN())},
                                      0.4, gantry, 0.2, &segment));
    CHECK(segment == 0);
}

TEST_CASE("Self clearance remains cancellable on height proven paths", "[SequentialGantryGeometry][SelfClearance]")
{
    const auto gantry = square_toolhead(0., 0.54);
    size_t checks = 0;
    CHECK_THROWS_AS(check_toolpath_self_clearance(
        {Vec3d(0., 0., 1.), Vec3d(1., 0., 1.), Vec3d(2., 0., 1.)}, 0.4, gantry, 0.2, nullptr,
        [&] { if (++checks == 2) throw std::runtime_error("cancel"); }), std::runtime_error);
    CHECK(checks == 2);
}

TEST_CASE("Self clearance rejects finite unrepresentable geometry before integer conversion", "[SequentialGantryGeometry][SelfClearance]")
{
    auto gantry = square_toolhead(0., 0.54);
    const double huge = std::numeric_limits<double>::max() / 4.;
    const std::vector<Vec3d> points{{0., 0., 1.}, {1., 0., 0.9}};
    size_t segment = 99;
    CHECK(check_toolpath_self_clearance({Vec3d(huge, 0., 1.), Vec3d(huge, 1., 0.9)},
                                       0.4, gantry, 0.2, &segment));
    CHECK(segment == 0);
    CHECK(check_toolpath_self_clearance(points, huge, gantry, 0.2, &segment));
    CHECK(segment == 0);
    gantry.slices.front().polygons.front().points.front().x() = std::numeric_limits<coord_t>::max() / 2;
    CHECK(check_toolpath_self_clearance(points, 0.4, gantry, 0.2, &segment));
    CHECK(segment == 0);
}

TEST_CASE("Self prefix broadphase preserves exact near contact decisions and identities", "[SequentialGantryGeometry][SelfClearance]")
{
    auto gantry = square_toolhead(0., 0.54);
    gantry.slices.push_back(square_toolhead(0.2, 1.).slices.front());
    // This large upper band cannot reach these beads and must not expand the
    // query to include the entire long, distant prefix.
    gantry.slices.push_back(square_toolhead(20., 500.).slices.front());
    const double width = 0.4, layer_height = 0.2;
    const NonplanarSelfClearance prepared(gantry);
    for (double end_x : {-1., 0., 2., 1001.})
        for (double end_y : {0., 0.739998, 0.74, 0.740002, 1.24})
            for (double end_z : {0.7999, 0.959999, 0.96, 0.960001, 1.0001, 1.2}) {
                const std::vector<Vec3d> points{{0., 0., 1.}, {2., 0., 1.},
                                               {1000., 0., 1.2}, {end_x, end_y, end_z}};
                ToolheadCollision expected;
                size_t expected_segment = 0;
                for (size_t end = 1; end < points.size(); ++end) {
                    const size_t count = points[end].z() < points[end - 1].z() ? end : end - 1;
                    std::vector<PrintedToolpathObstacle> prefix;
                    for (size_t i = 0; i < count; ++i)
                        prefix.push_back(make_printed_toolpath_obstacle({points[i], points[i + 1]}, width));
                    expected = check_nonplanar_deposition_clearance(points[end - 1], points[end], gantry, prefix, layer_height);
                    if (expected) { expected_segment = end; break; }
                }
                size_t actual_segment = 0;
                const auto actual = check_toolpath_self_clearance(points, width, gantry, layer_height, &actual_segment);
                size_t reused_segment = 99;
                const auto reused = prepared.check(points, width, layer_height, &reused_segment);
                CAPTURE(end_x, end_y, end_z);
                CHECK(bool(actual) == bool(expected));
                CHECK(actual_segment == expected_segment);
                CHECK(bool(reused) == bool(expected));
                CHECK(reused_segment == expected_segment);
                if (expected) {
                    CHECK(actual.obstacle_index == expected.obstacle_index);
                    CHECK(actual.slice_index == expected.slice_index);
                    CHECK(reused.obstacle_index == expected.obstacle_index);
                    CHECK(reused.slice_index == expected.slice_index);
                }
            }
}

TEST_CASE("Nonplanar deposition contact never relaxes upper gantry clearance", "[SequentialGantryGeometry]")
{
    SequentialGantryGeometry gantry = square_toolhead(0., 0.2);
    const auto upper = square_toolhead(2., 2.);
    gantry.slices.push_back(upper.slices.front());
    const Vec3d start(0., 0., 1.), end(10., 0., 1.);
    const PrintedToolpathObstacle tip_touch = obstacle(1.02, 4.5, -0.1, 5.5, 0.1);
    CHECK_FALSE(check_nonplanar_deposition_clearance(start, end, gantry,
        std::vector<PrintedToolpathObstacle>{tip_touch}, 0.2));
    CHECK(check_toolhead_clearance(start, end, gantry, std::vector<PrintedToolpathObstacle>{tip_touch}));
    // This obstacle misses the nozzle but penetrates the upper band by 0.1 mm.
    const PrintedToolpathObstacle upper_hit = obstacle(3.1, 4.5, 1., 5.5, 1.2);
    CHECK(check_nonplanar_deposition_clearance(start, end, gantry,
        std::vector<PrintedToolpathObstacle>{upper_hit}, 0.2));
    const std::vector<const PrintedToolpathObstacle *> references{&upper_hit};
    CHECK(check_nonplanar_deposition_clearance(start, end, gantry, references, 0.2));
    const PrintedToolpathObstacle excessive_tip_contact = obstacle(1.05, 4.5, -0.1, 5.5, 0.1);
    CHECK(check_nonplanar_deposition_clearance(start, end, gantry,
        std::vector<PrintedToolpathObstacle>{excessive_tip_contact}, 0.2));
}

TEST_CASE("Sloped bead Z pruning retains deposition and negative-clearance boundaries",
          "[SequentialGantryGeometry][Regression]")
{
    const auto gantry = square_toolhead(0., 0.25);
    for (double contact : {-0.02, 0., 0.01, 0.04})
        for (double delta : {-0.005, -0.00001, 0.00001, 0.005})
            for (bool reverse : {false, true}) {
                CAPTURE(contact, delta, reverse);
                const double z = 1. + contact + delta;
                auto bead = make_printed_toolpath_obstacle({Vec3d(-1., 0., z), Vec3d(1., 0., z)}, .4);
                bead.centerline_z = {z, z};
                auto flat = bead;
                flat.centerline_z.clear();
                Vec3d start(0., 0., 1.), end(0., 0., 1.3);
                if (reverse) std::swap(start, end);
                const auto collides = [&](const PrintedToolpathObstacle &obstacle) {
                    const std::vector<PrintedToolpathObstacle> obstacles{obstacle};
                    return contact > 0. ? bool(check_nonplanar_deposition_clearance(start, end, gantry, obstacles, contact)) :
                        bool(check_toolhead_clearance(start, end, gantry, obstacles, {}, contact));
                };
                CHECK(collides(bead) == collides(flat));
                CHECK(collides(bead) == (delta > 0.));
            }
}

TEST_CASE("Affine bead clearance agrees with the constant height capsule reference",
          "[SequentialGantryGeometry][Regression]")
{
    // Clearing centerline_z selects the independent constant-height capsule
    // predicate. Vary tool Z so the affine test still clips its parameter square.
    Polygons shapes{rectangle(-2., -2., 2., 2.)};
    Polygon hole = rectangle(-1., -1., 1., 1.);
    hole.reverse();
    const Polygons concave{Polygon::new_scale({{-2., -2.}, {2., -2.},
        {2., -1.}, {-1., -1.}, {-1., 2.}, {-2., 2.}})};
    const std::vector<Polygons> bands{shapes, {shapes.front(), hole}, concave};
    std::mt19937 random(2183);
    std::uniform_real_distribution<double> xy(-5., 5.);
    for (const Polygons &band : bands) {
        auto gantry = square_toolhead(0., 2.);
        gantry.slices.front().polygons = band;
        for (int sample = 0; sample < 100; ++sample) {
            const Vec3d start(xy(random), xy(random), sample % 2 ? 0.8 : 1.2);
            const Vec3d end(xy(random), xy(random), sample % 3 ? 0.9 : 1.3);
            const Vec3d a(xy(random), xy(random), 1.);
            const Vec3d b(xy(random), xy(random), 1.);
            auto affine = make_printed_toolpath_obstacle({a, b}, 0.4);
            affine.centerline_z = {a.z(), b.z()};
            auto constant = affine;
            constant.centerline_z.clear();
            // The affine conversion explicitly pads two integer units. These
            // continuous random cases avoid that tiny boundary ambiguity.
            const auto expected = check_toolhead_clearance(start, end, gantry,
                std::vector<PrintedToolpathObstacle>{constant});
            const auto actual = check_toolhead_clearance(start, end, gantry,
                std::vector<PrintedToolpathObstacle>{affine});
            CAPTURE(sample, start, end);
            CHECK(bool(actual) == bool(expected));
        }
    }
    // Physical round-bead contact must survive integer-coordinate rounding.
    const auto gantry = square_toolhead(0., 1.);
    auto touching = make_printed_toolpath_obstacle(
        {Vec3d(-0.5, 1.2, 1.), Vec3d(0.5, 1.2, 1.)}, 0.4);
    touching.centerline_z = {1., 1.};
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.8), Vec3d(0., 0., 0.8),
        gantry, std::vector<PrintedToolpathObstacle>{touching}));
    // Public callers may request negative clearance. Preserve the original
    // squared-reach semantics rather than using a negative rejection bound.
    auto negative_reach = make_printed_toolpath_obstacle(
        {Vec3d(-0.5, 1.1, 1.), Vec3d(0.5, 1.1, 1.)}, 0.4);
    negative_reach.centerline_z = {1., 1.};
    CHECK(check_toolhead_clearance(Vec3d(0., 0., 0.8), Vec3d(0., 0., 0.8),
        gantry, std::vector<PrintedToolpathObstacle>{negative_reach}, {}, 1e-4, -0.4));
}

TEST_CASE("Only upward departures from validated extrusion endpoints can separate from fresh tip contact", "[SequentialGantryGeometry]")
{
    auto gantry = square_toolhead(0., 0.2);
    gantry.slices.push_back(square_toolhead(2., 2.).slices.front());
    const Vec3d endpoint(5., 0., 1.);
    const std::vector<PrintedToolpathObstacle> fresh{obstacle(1.02, 4.9, -0.1, 5.1, 0.1)};
    CHECK_FALSE(check_nonplanar_departure_clearance(endpoint, Vec3d(5., 0., 1.2), endpoint, gantry, fresh, 0.2));
    CHECK(check_nonplanar_departure_clearance(endpoint, Vec3d(6., 0., 1.2), endpoint, gantry, fresh, 0.2));
    CHECK(check_nonplanar_departure_clearance(endpoint, Vec3d(5., 0., 1.2), Vec3d(4., 0., 1.), gantry, fresh, 0.2));
    CHECK(check_nonplanar_departure_clearance(endpoint, Vec3d(5., 0., 0.9), endpoint, gantry, fresh, 0.2));
    const std::vector<PrintedToolpathObstacle> upper{obstacle(3.1, 4.9, 1., 5.1, 1.2)};
    CHECK(check_nonplanar_departure_clearance(endpoint, Vec3d(5., 0., 1.2), endpoint, gantry, upper, 0.2));
    CHECK(check_nonplanar_departure_clearance(endpoint, Vec3d(5., 0., 1.2),
        Vec3d(std::numeric_limits<double>::quiet_NaN(), 0., 1.), gantry, fresh, 0.2));
}

TEST_CASE("A preceding contoured deposition segment can establish a safe vertical departure", "[SequentialGantryGeometry][Regression]")
{
    auto gantry = square_toolhead(0., 0.55);
    gantry.slices.push_back(square_toolhead(0.2, 1.).slices.front());
    const Vec3d start(0., -1., 2.365), end(0., 0., 2.366), lifted(0., 0., 2.55);
    const double layer_height = 0.2;
    std::vector<PrintedToolpathObstacle> deposited{
        make_printed_toolpath_obstacle({start, end}, 0.45),
        make_printed_toolpath_obstacle({Vec3d(0.815, -0.1, 2.4), Vec3d(0.815, 0.1, 2.4)}, 0.639086)};
    // A first curved path cannot assume that the preceding ordinary path
    // was checked. Revalidate its actual final segment including its own
    // recorded bead before establishing the departure endpoint.
    REQUIRE_FALSE(check_nonplanar_deposition_clearance(start, end, gantry, deposited, layer_height));
    CHECK(check_toolhead_clearance(end, lifted, gantry, deposited));
    CHECK_FALSE(check_nonplanar_departure_clearance(end, lifted, end, gantry, deposited, layer_height));
    CHECK(check_nonplanar_departure_clearance(end, Vec3d(1., 0., 2.55), end, gantry, deposited, layer_height));
    // Revalidation must include other nearby material, not only the last
    // bead. A genuine elevated-band collision cannot acquire this proof.
    deposited.push_back(obstacle(2.6, 0.8, -0.1, 0.9, 0.1));
    CHECK(check_nonplanar_deposition_clearance(start, end, gantry, deposited, layer_height));
    CHECK(check_nonplanar_departure_clearance(end, lifted, end, gantry, deposited, layer_height));
}

TEST_CASE("Sloped bead bounds preserve exact clearance decisions", "[SequentialGantryGeometry][Regression]")
{
    auto gantry = square_toolhead(0., 0.55);
    gantry.slices.push_back(square_toolhead(0.2, 1.).slices.front());
    const std::vector<PrintedToolpathObstacle> bounded{
        make_printed_toolpath_obstacle({Vec3d(-2., 0., 1.), Vec3d(0., 0., 2.), Vec3d(2., 0., 1.)}, 0.45)};
    auto unbounded = bounded;
    unbounded.front().bbox.defined = false;
    bool saw_collision = false;
    bool saw_clearance = false;
    for (double x : {-4., -1., 0., 1., 4.})
        for (double y : {-3., -1.225001, -1.225, -0.775001, -0.775, 0., 0.775, 1.225, 3.})
            for (double z : {0.5, 1., 1.8, 2., 3.}) {
                CAPTURE(x, y, z);
                const Vec3d start(x, y, z), end(x + 0.3, y + 0.1, z + 0.2);
                const auto exact = check_toolhead_clearance(start, end, gantry, unbounded);
                const auto filtered = check_toolhead_clearance(start, end, gantry, bounded);
                CHECK(filtered.type == exact.type);
                if (exact) {
                    CHECK(filtered.slice_index == exact.slice_index);
                    saw_collision = true;
                } else {
                    saw_clearance = true;
                }
            }
    CHECK(saw_collision);
    CHECK(saw_clearance);
}

TEST_CASE("Cached sloped sweep bounds retain the first obstructing bead and head band",
          "[SequentialGantryGeometry][Regression]")
{
    auto gantry = square_toolhead(0., .25);
    gantry.slices.push_back({.4, false, {rectangle(4., -.5, 5., .5)}});
    if (GENERATE(false, true))
        gantry.slices.back().polygons.push_back(rectangle(-5., -.5, -4., .5));
    const auto bead = [](double x) {
        return make_printed_toolpath_obstacle({Vec3d(x, -.3, 1.8), Vec3d(x, .3, 1.9)}, .4);
    };
    const double margin = GENERATE(0., .125);
    const double gap = GENERATE(1.e-6, 1.e-4);
    // First populate both band caches on a distant miss and a bead in
    // the gap. The third bead grazes the shroud within roundoff or clears
    // it, in which case the fourth is the first collision, with the tip.
    const std::vector<PrintedToolpathObstacle> bounded{
        bead(-30.), bead(2.), bead(5. + .2 + margin + gap), bead(0.)};
    auto reference = bounded;
    for (auto &b : reference) b.bbox.defined = false;
    const Vec3d from(0., -1., 1.), to(0., 1., 1.1);
    const auto exact = check_toolhead_clearance(from, to, gantry, reference, {}, 1.e-4, margin);
    const auto cached = check_toolhead_clearance(from, to, gantry, bounded, {}, 1.e-4, margin);
    REQUIRE(exact);
    REQUIRE(cached);
    CHECK(exact.obstacle_index == (gap < 2. * SCALING_FACTOR ? 2 : 3));
    CHECK(cached.obstacle_index == exact.obstacle_index);
    CHECK(cached.slice_index == exact.slice_index);
}

TEST_CASE("Long sloped contours retain local contact and crossing moves", "[SequentialGantryGeometry][Regression]")
{
    const auto gantry = square_toolhead(0., 0.5);
    const std::vector<PrintedToolpathObstacle> contour{make_printed_toolpath_obstacle(
        {Vec3d(-100., -100., 2.), Vec3d(100., -100., 2.2), Vec3d(100., 100., 2.4),
         Vec3d(-100., 100., 2.2), Vec3d(-100., -100., 2.)}, 0.4)};
    // Aggregate bounds surround the head, but none of the distant edges do.
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., 0., 1.), Vec3d(1., 1., 1.), gantry, contour));
    for (double y : {-100.7, -100., -99.3}) {
        CAPTURE(y);
        CHECK(check_toolhead_clearance(Vec3d(0., y, 1.), Vec3d(1., y, 1.), gantry, contour));
    }
    CHECK_FALSE(check_toolhead_clearance(Vec3d(0., -99.2999, 1.), Vec3d(1., -99.2999, 1.), gantry, contour));
    // Both endpoints are remote; the swept move still crosses the bead.
    CHECK(check_toolhead_clearance(Vec3d(0., -110., 3.), Vec3d(0., -90., 0.), gantry, contour));
    CHECK(check_toolhead_clearance(Vec3d(0., -90., 0.), Vec3d(0., -110., 3.), gantry, contour));
}

TEST_CASE("Historical height pruning preserves travel and deposition clearance", "[SequentialGantryGeometry][Regression]")
{
    const bool fallback = GENERATE(false, true);
    const bool descending = GENERATE(false, true);
    const double z = GENERATE(10., 10.20005, 11.);
    const double y = GENERATE(0., 4.);
    auto gantry = fallback ? SequentialGantryGeometry{} : square_toolhead(0., 0.55);
    const ToolheadClearanceFallback cone{0.55, 3., 10.};
    std::vector<PrintedToolpathObstacle> obstacles;
    for (size_t i = 0; i < 1000; ++i)
        obstacles.push_back(make_printed_toolpath_obstacle(
            {Vec3d(-1., 0., 0.009 * i), Vec3d(1., 0., 0.009 * i)}, 0.45));
    obstacles.push_back(make_printed_toolpath_obstacle(
        {Vec3d(-1., 0., 10.), Vec3d(1., 0., 10.2)}, 0.45));
    const Vec3d start(0., y, z + (descending ? 0.2 : 0.));
    const Vec3d end(0.1, y, z + (descending ? 0. : 0.2));
    std::vector<const PrintedToolpathObstacle *> candidates;
    std::vector<size_t> indices;
    for (size_t i = 0; i < obstacles.size(); ++i)
        if (!obstacles[i].is_below(z)) {
            candidates.push_back(&obstacles[i]);
            indices.push_back(i);
        }
    REQUIRE(candidates.size() <= 1);
    const auto compare = [&](const ToolheadCollision &exact, const ToolheadCollision &filtered) {
        CHECK(filtered.type == exact.type);
        if (exact) {
            REQUIRE(filtered.obstacle_index < indices.size());
            CHECK(indices[filtered.obstacle_index] == exact.obstacle_index);
            CHECK(filtered.slice_index == exact.slice_index);
        }
    };
    compare(check_toolhead_clearance(start, end, gantry, obstacles, cone),
            check_toolhead_clearance(start, end, gantry, candidates, cone));
    if (!fallback)
        compare(check_nonplanar_deposition_clearance(start, end, gantry, obstacles, 0.2),
                check_nonplanar_deposition_clearance(start, end, gantry, candidates, 0.2));
    // The filter is per query, not destructive: a later descent sees the old layers again.
    CHECK_FALSE(obstacles.front().is_below(0.));
}

TEST_CASE("Indexed clearance can revisit earlier layers after descending", "[SequentialGantryGeometry][Regression]")
{
    NonplanarObstacleHistory history;
    std::vector<PrintedToolpathObstacle> obstacles;
    for (double z : {1., 4., 2., 8.}) {
        obstacles.push_back(make_printed_toolpath_obstacle({Vec3d(1., 0., z), Vec3d(2., 0., z - .2)}, .45));
        history.append_layer(obstacles);
    }
    CHECK(history.first_candidate(obstacles, 10.) == obstacles.size());
    CHECK(history.first_candidate(obstacles, 4.00005) == 1);
    CHECK(history.first_candidate(obstacles, 4.0002) == 3);
    CHECK(history.first_candidate(obstacles, 1.) == 0);
    CHECK(history.first_candidate(obstacles, std::numeric_limits<double>::quiet_NaN()) == 0);

    obstacles.push_back(obstacles.front());
    obstacles.back().top_z = .05; // inconsistent with the bead's centerline
    history.append_layer(obstacles);
    CHECK(history.first_candidate(obstacles, 100.) == 4);
    obstacles.resize(1);
    CHECK(history.first_candidate(obstacles, 100.) == 0);
    history.append_layer(obstacles);
    CHECK(history.first_candidate(obstacles, 100.) == 1);
    history.clear();
    CHECK(history.first_candidate(obstacles, 100.) == 0);
}

TEST_CASE("Prepared toolhead reach matches each complete geometry query", "[SequentialGantryGeometry][Regression]")
{
    auto head = square_toolhead(0., .5);
    head.slices.push_back(square_toolhead(.8, 2.).slices.front());
    head.slices.push_back(square_toolhead(.8, 3.).slices.front());
    head.slices.push_back(square_toolhead(2., 1.).slices.front());
    head.slices.push_back(square_toolhead(5., 20.).slices.front());
    if (GENERATE(false, true)) std::swap(head.slices[1], head.slices.back());
    const NonplanarSelfClearance prepared(head);
    for (double z : {-1., 0., .79999, .8, 2., 4.9999, 5., 20., std::numeric_limits<double>::infinity()}) {
        CAPTURE(z);
        CHECK_THAT(prepared.maximum_xy_reach(z), Catch::Matchers::WithinAbs(head.maximum_xy_reach(z), 1e-12));
    }
}

TEST_CASE("Historical height pruning retains uncertain bounds and contact margins", "[SequentialGantryGeometry][Regression]")
{
    auto bead = make_printed_toolpath_obstacle({Vec3d(0., 0., 1.), Vec3d(1., 0., 2.)}, 0.45);
    REQUIRE(bead.is_below(3.));
    CHECK_FALSE(bead.is_below(2.00005));
    CHECK_FALSE(bead.is_below(3., 1.));
    CHECK_FALSE(bead.is_below(std::numeric_limits<double>::quiet_NaN()));
    CHECK_FALSE(bead.is_below(3., -1.));
    CHECK_FALSE(bead.is_below(3., std::numeric_limits<double>::infinity()));
    const int invalid = GENERATE(0, 1, 2, 3, 4, 5, 6);
    switch (invalid) {
    case 0: bead.top_z = 0.1; break;
    case 1: bead.top_z = std::numeric_limits<double>::quiet_NaN(); break;
    case 2: bead.centerline_z.pop_back(); break;
    case 3: bead.centerline_z.front() = std::numeric_limits<double>::infinity(); break;
    case 4: bead.line_width = -0.45; break;
    case 5: bead.line_width = std::numeric_limits<double>::quiet_NaN(); break;
    case 6: bead.bbox.defined = false; break;
    }
    CHECK_FALSE(bead.is_below(3.));
}

TEST_CASE("Canonical bead top filtering preserves deposition collisions and obstacle identity", "[SequentialGantryGeometry][Regression]")
{
    auto gantry = square_toolhead(0., 0.55);
    gantry.slices.push_back(square_toolhead(0.2, 1.).slices.front());
    const std::vector<PrintedToolpathObstacle> obstacles{
        obstacle(0.2, -3., -3., 3., 3.),
        make_printed_toolpath_obstacle({Vec3d(-2., 0., 1.), Vec3d(0., 0., 2.), Vec3d(2., 0., 1.)}, 0.45),
        obstacle(3., 4., -1., 5., 1.)};
    bool saw_collision = false;
    bool saw_clearance = false;
    for (double x : {-4., -1., 0., 1., 4., 6.})
        for (double z : {0.2, 0.200001, 1., 1.8, 2., 2.000001, 3., 4.}) {
            CAPTURE(x, z);
            const Vec3d start(x, 0., z), end(x + 0.2, 0., z + 0.1);
            std::vector<const PrintedToolpathObstacle *> candidates;
            std::vector<size_t> indices;
            for (size_t i = 0; i < obstacles.size(); ++i)
                if (obstacles[i].top_z >= z - EPSILON) {
                    candidates.push_back(&obstacles[i]);
                    indices.push_back(i);
                }
            const auto exact = check_nonplanar_deposition_clearance(start, end, gantry, obstacles, 0.2);
            const auto filtered = check_nonplanar_deposition_clearance(start, end, gantry, candidates, 0.2);
            CHECK(filtered.type == exact.type);
            if (exact) {
                REQUIRE(filtered.obstacle_index < indices.size());
                CHECK(indices[filtered.obstacle_index] == exact.obstacle_index);
                CHECK(filtered.slice_index == exact.slice_index);
                saw_collision = true;
            } else {
                saw_clearance = true;
            }
        }
    CHECK(saw_collision);
    CHECK(saw_clearance);
}
