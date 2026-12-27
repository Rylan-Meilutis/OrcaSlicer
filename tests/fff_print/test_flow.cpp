#include <catch2/catch_all.hpp>
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Surface.hpp"
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <cstddef>
#include <algorithm>
#include <array>
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include <string>
#include <utility>
#include <vector>

#include <cmath>
#include <numeric>
#include <limits>
#include <set>
#include <sstream>

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "test_helpers.hpp" // get access to init_print, etc

#include "libslic3r/Config.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/BrickCourseRamps.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/GCodeWriter.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"
#include "test_utils.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

TEST_CASE("Shrinkage-only height overflow warns without blocking validation", "[Flow][ShrinkageHeight][Regression]")
{
    const double model_height = GENERATE(9., 10., 11.);
    const double compensation = GENERATE(90., 100.);
    Print print;
    Model model;
    init_print({cube(model_height)}, print, model, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"printable_height", 10.}, {"filament_shrinkage_compensation_z", compensation},
        {"layer_change_gcode", "G92 E0"}
    });
    std::vector<StringObjectException> warnings;
    const auto error = print.validate(&warnings);
    INFO(error.string);
    if (model_height > 10.) {
        CHECK_FALSE(error.string.empty());
    } else {
        CHECK(error.string.empty());
    }
    const auto warning = std::find_if(warnings.begin(), warnings.end(), [](const auto &item) {
        return item.opt_key == "filament_shrinkage_compensation_z";
    });
    if (model_height == 10. && compensation == 90.) {
        REQUIRE(warning != warnings.end());
        CHECK(warning->is_warning);
        CHECK(warning->object == print.objects().front()->model_object());
    } else {
        CHECK(warning == warnings.end());
    }
}

TEST_CASE("Brick ramps span short tessellation edges and plan both endpoints together", "[Flow][BrickCourseRamps]")
{
    const bool split_fragment = GENERATE(false, true);
    const bool two_ends = GENERATE(false, true);
    const bool closed = GENERATE(false, true);
    CAPTURE(split_fragment, two_ends, closed);
    const coord_t offset = scale_(.1);
    // Actual submicron first edge followed by a usable long edge from the
    // saved-project ramp diagnostic. Units are native scaled coordinates.
    const Point a(-76633977, -36007285), b(-76633790, -36006370), c(-76729098, -35466960);
    const auto path = [offset](const Points &xy, bool raised) {
        ExtrusionPath result(erPerimeter, .12, .45f, .3f);
        for (const Point &point : xy) result.polyline.points.emplace_back(point, raised ? offset : 0);
        result.staggered_perimeter = raised;
        result.z_contoured = raised;
        return result;
    };
    const Point margin(coord_t(scale_(1.)), coord_t(0));
    ExtrusionPaths paths{path({a - margin, a}, false)};
    if (split_fragment) {
        paths.push_back(path({a, b}, true));
        paths.push_back(path({b, c}, true));
        // A course boundary can split one raised run into different scheduled
        // bead sections. Ramp planning must not homogenize their flow metadata.
        paths[1].width = .6f;
        paths[2].width = .4f;
        paths[2].height = .2f;
        paths[2].mm3_per_mm = .08;
    } else paths.push_back(path({a, b, c}, true));
    if (two_ends) paths.push_back(path({c, c + margin}, false));
    if (closed) std::rotate(paths.begin(), paths.begin() + 1, paths.end());
    const ExtrusionPaths original = paths;
    detail::smooth_staggered_transitions(paths, offset, closed);
    coord_t maximum_z = 0;
    bool saw_original_b = false;
    // Translation phase chosen so the old three ramp samples all serialized
    // to the same XY. Test the actual formatter grid, not just native geometry.
    const auto serialized = [&a](const Point3 &point) {
        return Vec3d(GCodeFormatter::quantize_xyz(43.0759 + unscale_(point.x() - a.x()), false),
                     GCodeFormatter::quantize_xyz(18.50554 + unscale_(point.y() - a.y()), false),
                     GCodeFormatter::quantize_xyz(.4 + unscale_(point.z()), false));
    };
    for (size_t i = 0; i < paths.size(); ++i) {
        CHECK_THAT(paths[i].height, Catch::Matchers::WithinAbs(original[i].height, 1e-12));
        CHECK_THAT(paths[i].width, Catch::Matchers::WithinAbs(original[i].width, 1e-12));
        CHECK_THAT(paths[i].mm3_per_mm, Catch::Matchers::WithinAbs(original[i].mm3_per_mm, 1e-12));
        if (!paths[i].staggered_perimeter) {
            CHECK(paths[i].polyline.points == original[i].polyline.points);
            continue;
        }
        REQUIRE(paths[i].staggered_transition);
        for (const Point3 &point : paths[i].polyline.points) {
            maximum_z = std::max(maximum_z, point.z());
            saw_original_b |= point.to_point() == b;
            if (point.to_point() == a) CHECK(point.z() == 0);
            if (point.to_point() == c) CHECK(point.z() == (two_ends ? 0 : offset));
        }
        for (const Line3 &line : paths[i].polyline.lines()) {
            const double run = (line.b.to_point() - line.a.to_point()).cast<double>().norm();
            // One native coordinate unit accounts for integer interpolation.
            CHECK(std::abs(double(line.b.z() - line.a.z())) <= .5 * run + 1.);
            const Vec3d from = serialized(line.a), to = serialized(line.b);
            if (from.x() == to.x() && from.y() == to.y()) CHECK_THAT(from.z(), Catch::Matchers::WithinAbs(to.z(), 1e-12));
        }
    }
    CHECK(maximum_z == offset);
    CHECK(saw_original_b);
}

TEST_CASE("Whole brick fragments too short for a bounded ramp retain their explicit legacy geometry", "[Flow][BrickCourseRamps]")
{
    const bool two_ends = GENERATE(false, true);
    const bool closed = GENERATE(false, true);
    CAPTURE(two_ends, closed);
    const coord_t offset = scale_(.1);
    ExtrusionPath before(erPerimeter, .08, .45f, .2f);
    before.polyline.points = {Point3(-1000000, 0, 0), Point3(0, 0, 0)};
    ExtrusionPath tiny(erPerimeter, .12, .45f, .3f);
    tiny.polyline.points = {Point3(Point(0, 0), offset), Point3(Point(1, 1), offset)};
    tiny.staggered_perimeter = true;
    tiny.z_contoured = true;
    ExtrusionPaths paths{before, tiny};
    if (two_ends) {
        ExtrusionPath after(before);
        after.polyline.points = {Point3(1, 1, 0), Point3(1000000, 1, 0)};
        paths.push_back(after);
    }
    if (closed) std::rotate(paths.begin(), paths.begin() + 1, paths.end());
    detail::smooth_staggered_transitions(paths, offset, closed);
    Points3 legacy{Point3(0, 0, 0), Point3(Point(0, 0), offset / 2), Point3(Point(1, 1), offset)};
    if (two_ends) legacy = {Point3(0, 0, 0), Point3(Point(0, 0), offset / 2),
        Point3(Point(1, 1), offset / 2), Point3(1, 1, 0)};
    CHECK(paths[closed ? paths.size() - 1 : 0].polyline.points == before.polyline.points);
    const auto& actual = paths[closed ? 0 : 1];
    CHECK(actual.polyline.points == legacy);
    CHECK(actual.staggered_perimeter);
    CHECK_THAT(actual.mm3_per_mm, Catch::Matchers::WithinAbs(tiny.mm3_per_mm, 1e-12));
    CHECK_THAT(actual.height, Catch::Matchers::WithinAbs(tiny.height, 1e-12));
}

TEST_CASE("Brick ramp planning does not bridge disconnected raised fragments", "[Flow][BrickCourseRamps]")
{
    const coord_t offset = scale_(.1);
    const auto path = [offset](Point a, Point b, bool raised) {
        ExtrusionPath result(erPerimeter, .12, .45f, .3f);
        result.polyline.points = {Point3(a, raised ? offset : 0), Point3(b, raised ? offset : 0)};
        result.staggered_perimeter = raised;
        result.z_contoured = raised;
        return result;
    };
    ExtrusionPaths paths{path(Point(-1000000, 0), Point(0, 0), false),
        path(Point(0, 0), Point(1, 1), true),
        path(Point(1000000, 0), Point(2000000, 0), true),
        path(Point(2000000, 0), Point(3000000, 0), false)};
    detail::smooth_staggered_transitions(paths, offset, false);
    // The first run is still too short; a disconnected long fragment cannot
    // lend it length or create a new extruding connector across the gap.
    const Points3 legacy{Point3(0, 0, 0), Point3(Point(0, 0), offset / 2), Point3(Point(1, 1), offset)};
    CHECK(paths[1].polyline.points == legacy);
    CHECK(paths[2].first_point() == Point(1000000, 0));
    CHECK(paths[2].first_point3().z() == offset);
    CHECK(paths[2].last_point3().z() == 0);
    for (const Line3& line : paths[2].polyline.lines())
        CHECK(std::abs(double(line.b.z() - line.a.z())) <=
            .5 * (line.b.to_point() - line.a.to_point()).cast<double>().norm() + 1.);
}

TEST_CASE("Nonflat brick fragments keep their legacy endpoint ramp instead of being flattened", "[Flow][BrickCourseRamps]")
{
    const coord_t offset = scale_(.1);
    ExtrusionPath before(erPerimeter, .08, .45f, .2f);
    before.polyline.points = {Point3(-1000000, 0, 0), Point3(0, 0, 0)};
    ExtrusionPath nonflat(erPerimeter, .12, .45f, .3f);
    nonflat.polyline.points = {Point3(Point(0, 0), offset),
        Point3(Point(1000000, 0), offset * 2), Point3(Point(2000000, 0), offset)};
    nonflat.staggered_perimeter = true;
    nonflat.z_contoured = true;
    ExtrusionPaths paths{before, nonflat};
    detail::smooth_staggered_transitions(paths, offset, false);
    // A flat-course arclength profile would erase this preexisting high point.
    CHECK(paths[1].polyline.points.front().z() == 0);
    const Point3 peak(Point(1000000, 0), offset * 2);
    CHECK(std::find(paths[1].polyline.points.begin(), paths[1].polyline.points.end(), peak) !=
        paths[1].polyline.points.end());
    CHECK(paths[1].last_point3() == nonflat.last_point3());
    CHECK_THAT(paths[1].mm3_per_mm, Catch::Matchers::WithinAbs(nonflat.mm3_per_mm, 1e-12));
}

TEST_CASE("Buried brick exit ramps clear their own plateau without changing a bead", "[Flow][BrickCourseRamps][Regression]")
{
    // Measured on MAE339 layer 172: the nozzle moving from (189.253,78.024)
    // toward (189.115,78.202) struck the plateau it had just finished.
    ExtrusionPath ramp(erPerimeter, .08, .45f, .2f);
    ramp.staggered_perimeter = ramp.z_contoured = true;
    ramp.polyline.points = {Point3::new_scale(190.338, 76.659, .10),
        Point3::new_scale(189.263, 78.010, .10), Point3::new_scale(189.253, 78.024, .10),
        Point3::new_scale(189.115, 78.202, .05), Point3::new_scale(188.977, 78.380, 0.)};
    ExtrusionPath ordinary(erPerimeter, .09, .46f, .2f);
    ordinary.polyline.points = {ramp.last_point3(), Point3::new_scale(188., 80., 0.)};
    const ExtrusionPaths original{ramp, ordinary};
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(.4);
    const auto machine_points = [](const ExtrusionPath &p) {
        std::vector<Vec3d> points;
        for (const Point3 &point : p.polyline.points)
            points.emplace_back(unscale_(point.x()), unscale_(point.y()), 34.6 + unscale_(point.z()));
        return points;
    };
    REQUIRE(check_toolpath_self_clearance(machine_points(ramp), ramp.width, gantry, ramp.height));
    const auto ordered = detail::uphill_brick_courses(original, gantry);
    REQUIRE(ordered.size() == 3);
    std::vector<PrintedToolpathObstacle> deposited;
    for (const ExtrusionPath &path : ordered) {
        const auto points = machine_points(path);
        CHECK_FALSE(check_toolpath_self_clearance(points, path.width, gantry, path.height));
        for (size_t i = 1; i < points.size(); ++i) {
            CHECK_FALSE(check_nonplanar_deposition_clearance(points[i-1], points[i], gantry, deposited, path.height));
            deposited.push_back(make_printed_toolpath_obstacle({points[i-1], points[i]}, path.width));
        }
    }
    // Exact directed-edge reversal or reordering only, with the original
    // material section on every segment. A global volume alone can hide a gap.
    const auto beads = [](const ExtrusionPaths &paths) {
        using Bead = std::pair<std::array<coord_t, 6>, std::array<double, 3>>;
        std::multiset<Bead> result;
        for (const ExtrusionPath &p : paths)
            for (const Line3 &line : p.polyline.lines()) {
                const std::array<coord_t, 3> a{line.a.x(), line.a.y(), line.a.z()}, b{line.b.x(), line.b.y(), line.b.z()};
                const auto &lo = std::min(a, b), &hi = std::max(a, b);
                result.insert({{lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]}, {p.width, p.height, p.mm3_per_mm}});
            }
        return result;
    };
    CHECK(beads(ordered) == beads(original));
    CHECK(detail::uphill_brick_courses({ordinary}, gantry).empty());
    ramp.contour_z_generated = true;
    CHECK(detail::uphill_brick_courses({ramp, ordinary}, gantry).empty());
}

TEST_CASE("Nearby short brick ramps advance together without crossing the gap or losing extrusion",
          "[Flow][BrickCourseRamps][Regression]")
{
    const int representation = GENERATE(0, 1, 2);
    CAPTURE(representation);
    // Layer 243: the two low starts are within one nozzle tip's diameter.
    // Completing either ramp first leaves the neighbouring start below it.
    const Point3 a = Point3::new_scale(175.111, 81.306, 0.);
    const Point3 b = Point3::new_scale(175.154, 81.277, .05);
    const Point3 c = Point3::new_scale(175.183, 81.257, .05);
    const Point3 d = Point3::new_scale(175.206, 81.241, 0.);
    const auto road = [](Points3 pts) {
        ExtrusionPath p(erPerimeter, .08, .45f, .2f);
        p.staggered_perimeter = p.z_contoured = true;
        p.polyline = Polyline3(std::move(pts));
        return p;
    };
    const ExtrusionPaths input = representation == 0 ? ExtrusionPaths{road({a, b, c, d})} :
        ExtrusionPaths{road({a, b}), representation == 1 ? road({c, d}) : road({d, c})};
    const auto machine = [](const Point3 &p) {
        return Vec3d(GCodeFormatter::quantize_xyz(unscale_(p.x()), false),
                     GCodeFormatter::quantize_xyz(unscale_(p.y()), false),
                     GCodeFormatter::quantize_xyz(48.8 + unscale_(p.z()), false));
    };
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(.4);
    const std::vector<PrintedToolpathObstacle> first_ramp{
        make_printed_toolpath_obstacle({machine(a), machine(b)}, .45)};
    REQUIRE(check_nonplanar_deposition_clearance(machine(d), machine(c), gantry, first_ramp, .2));
    const ExtrusionPaths ordered = detail::uphill_brick_courses(input, gantry);
    REQUIRE(ordered.size() > input.size());
    std::vector<PrintedToolpathObstacle> deposited;
    Vec3d last;
    double emitted_e = 0., expected_e = 0.;
    const double filament_area = PI * 1.75 * 1.75 / 4.;
    for (const auto &p : input)
        expected_e += p.mm3_per_mm * unscale_(p.polyline.length()) / filament_area;
    std::array<double, 3> covered{};
    const std::array<Line, 3> original_xy{Line(a.to_point(), b.to_point()), Line(c.to_point(), d.to_point()),
                                          Line(b.to_point(), c.to_point())};
    for (const auto &p : ordered) {
        const Vec3d start = machine(p.first_point3());
        if (!deposited.empty() && (last - start).norm() > 1e-6) {
            // The transition planner permits only a validated vertical
            // departure/arrival at the endpoints; the crossing stays strict.
            const Vec3d above_last(last.x(), last.y(), 49.), above_start(start.x(), start.y(), 49.);
            CHECK_FALSE(check_nonplanar_departure_clearance(last, above_last, last, gantry, deposited, p.height));
            CHECK_FALSE(check_toolpath_clearance({above_last, above_start}, gantry, deposited));
            CHECK_FALSE(check_nonplanar_departure_clearance(start, above_start, start, gantry, deposited, p.height));
        }
        for (const Line3 &line : p.polyline.lines()) {
            const Vec3d from = machine(line.a), to = machine(line.b);
            CHECK_FALSE(check_nonplanar_deposition_clearance(from, to, gantry, deposited, p.height));
            const double distance = (line.a.to_point() - line.b.to_point()).cast<double>().norm();
            auto edge = std::find_if(original_xy.begin(), original_xy.end(), [&](const Line &source) {
                return source.distance_to_squared(line.a.to_point()) <= 2. &&
                       source.distance_to_squared(line.b.to_point()) <= 2.;
            });
            REQUIRE(edge != original_xy.end());
            covered[size_t(edge - original_xy.begin())] += distance;
            REQUIRE((from.head<2>() - to.head<2>()).norm() > 0.);
            const double e = GCodeFormatter::quantize_e(p.mm3_per_mm * unscale_(line.length()) / filament_area, false);
            REQUIRE(e > 0.);
            emitted_e += e;
            deposited.push_back(make_printed_toolpath_obstacle({from, to}, p.width));
            last = to;
        }
    }
    for (size_t i = 0; i < original_xy.size(); ++i)
        CHECK_THAT(covered[i], Catch::Matchers::WithinAbs(i < 2 || representation == 0 ? original_xy[i].length() : 0., 2.));
    CHECK_THAT(emitted_e, Catch::Matchers::WithinAbs(expected_e, .000005 * deposited.size()));
}

TEST_CASE("Brick ramp dependencies include the modeled toolhead bands reached during the climb",
          "[Flow][BrickCourseRamps][Regression]")
{
    // The bead footprints (0.45mm) do not touch. A broad low toolhead band
    // can still reach the first raised bead while the second starts at base Z.
    ExtrusionPath a(erPerimeter, .08, .45f, .2f);
    a.staggered_perimeter = a.z_contoured = true;
    const double shift = GENERATE(0., -.0005, .0005);
    a.polyline.points = {Point3::new_scale(0., 0., 0.)};
    // A sample just before or after *every* 0.006 mm height boundary
    // must not prevent neighbouring ramps from being interleaved.
    if (shift != 0.)
        for (int i = 1; i <= 8; ++i) {
            const double x = .024 * i + shift;
            a.polyline.points.push_back(Point3::new_scale(x, 0., .25 * x));
        }
    a.polyline.points.push_back(Point3::new_scale(.20, 0., .05));
    ExtrusionPath b = a;
    b.polyline.translate(0, scaled<coord_t>(.7));
    SequentialGantryGeometry narrow;
    narrow.set_nozzle_tip_diameter(.4);
    CHECK(detail::uphill_brick_courses({a, b}, narrow).empty());
    SequentialGantryGeometry wide;
    wide.set_nozzle_tip_diameter(1.6);
    wide.slices.front().height = .012;
    wide.set_nozzle_tip_diameter(.4);
    const auto xyz = [](const Point3 &p) {
        return Vec3d(GCodeFormatter::quantize_xyz(unscale_(p.x()), false),
            GCodeFormatter::quantize_xyz(unscale_(p.y()), false),
            GCodeFormatter::quantize_xyz(52.4 + unscale_(p.z()), false));
    };
    std::vector<PrintedToolpathObstacle> printed{make_printed_toolpath_obstacle(
        {xyz(a.first_point3()), xyz(a.last_point3())}, a.width)};
    REQUIRE(check_nonplanar_deposition_clearance(xyz(b.first_point3()), xyz(b.last_point3()), wide, printed, b.height));
    printed.clear();
    const auto scheduled = detail::uphill_brick_courses({a, b}, wide);
    REQUIRE(scheduled.size() > 2);
    std::array<coord_t, 2> length{};
    for (const auto &p : scheduled) {
        REQUIRE(p.size() >= 2);
        for (const Line3 &line : p.polyline.lines()) {
            const Vec3d start = xyz(line.a), end = xyz(line.b);
            CHECK(end.x() > start.x());
            CHECK_FALSE(check_nonplanar_deposition_clearance(start, end, wide, printed, p.height));
            printed.push_back(make_printed_toolpath_obstacle({start, end}, p.width));
            length[line.a.y() == 0 ? 0 : 1] += line.b.x() - line.a.x();
        }
    }
    for (coord_t dx : length)
        CHECK(dx == scaled<coord_t>(.20));
}

TEST_CASE("Brick courses shorten travel only between independent toolhead sweeps",
          "[Flow][BrickCourseRamps][Regression]")
{
    const bool broad_shoulder = GENERATE(false, true);
    const auto road = [](double x, double z) {
        ExtrusionPath p(erPerimeter, .08, .45f, .2f);
        p.staggered_perimeter = p.z_contoured = true;
        p.polyline.points = {Point3::new_scale(x, 0., z), Point3::new_scale(x + .2, 0., z)};
        return p;
    };
    // A descending first ramp invokes the uphill planner. Height sorting
    // alone then visits the far end of the wall twice.
    ExtrusionPaths paths{road(0., 0.), road(6., .02), road(2., .04), road(6.2, .06)};
    paths.front().polyline.points.back().z() = scaled<coord_t>(.004);
    paths.front().reverse();
    SequentialGantryGeometry gantry;
    if (broad_shoulder) {
        gantry.set_nozzle_tip_diameter(8.);
        gantry.slices.front().height = .01;
    }
    gantry.set_nozzle_tip_diameter(.4);
    const auto ordered = detail::uphill_brick_courses(paths, gantry);
    paths.front().reverse();
    REQUIRE(ordered.size() == paths.size());
    const auto travel = [](const ExtrusionPaths &courses) {
        double length = 0.;
        for (size_t i = 1; i < courses.size(); ++i)
            length += courses[i - 1].last_point().distance_to(courses[i].first_point());
        return length;
    };
    if (!broad_shoulder) {
        CHECK(travel(ordered) < travel(paths));
        std::swap(paths[1], paths[2]);
    }
    for (size_t i = 0; i < paths.size(); ++i)
        CHECK(ordered[i].polyline.points == paths[i].polyline.points);
}

TEST_CASE("Sub-bead brick cusps return to nominal with matching upper and lower course thickness",
          "[Flow][BrickCourseRamps][Regression]")
{
    const auto road = [](const Points3 &points, bool raised, double height) {
        ExtrusionPath path(erPerimeter, height * .4, .45f, float(height));
        path.staggered_transition = path.z_contoured = true;
        path.staggered_perimeter = raised;
        path.polyline.points = points;
        return path;
    };
    // A layer-261 cusp rises 30 microns for about one micron of XY.
    const Point3 a = Point3::new_scale(0., 0., .02), b = Point3::new_scale(.001, -.001, .05);
    ExtrusionEntityCollection entry, middle, exit;
    entry.append(road({Point3::new_scale(-3., .15, .1), Point3::new_scale(3., .15, .1)}, true, .3));
    middle.append(road({a, b}, true, .2));
    exit.append(road({Point3::new_scale(-3., .15, 0.), Point3::new_scale(3., .15, 0.)}, false, .1));
    detail::reconcile_short_brick_ramps({{.2, &entry}, {.2, &middle}, {.2, &exit}}, [] {});
    const auto &was_cusp = dynamic_cast<const ExtrusionPath &>(*middle.entities.front());
    CHECK(was_cusp.first_point3().z() == 0);
    CHECK(was_cusp.last_point3().z() == 0);
    CHECK(was_cusp.first_point() == a.to_point());
    CHECK(was_cusp.last_point() == b.to_point());
    const auto &upper = dynamic_cast<const ExtrusionMultiPath &>(*exit.entities.front()).paths;
    const auto &lower = dynamic_cast<const ExtrusionMultiPath &>(*entry.entities.front()).paths;
    REQUIRE(upper.size() == lower.size());
    REQUIRE(upper.size() > 2);
    bool nominal = false, intact = false;
    for (size_t i = 0; i < upper.size(); ++i) {
        const auto &up = upper[i], &down = lower[i];
        CHECK(up.polyline.to_polyline().points == down.polyline.to_polyline().points);
        CHECK_THAT(double(up.height) + down.height, Catch::Matchers::WithinAbs(.4, 5e-7));
        CHECK_THAT(up.mm3_per_mm + down.mm3_per_mm, Catch::Matchers::WithinAbs(.16, 5e-7));
        const double average_offset = .5 * unscale_(double(down.first_point3().z()) + down.last_point3().z());
        CHECK_THAT(.2 + average_offset, Catch::Matchers::WithinAbs(down.height, 2e-6));
        CHECK_THAT(.2 - average_offset, Catch::Matchers::WithinAbs(up.height, 2e-6));
        nominal |= !down.staggered_perimeter && !up.staggered_transition;
        intact |= down.first_point3().z() == scaled<coord_t>(.1) && down.last_point3().z() == scaled<coord_t>(.1);
    }
    CHECK(nominal);
    CHECK(intact);
}

TEST_CASE("A native brick plateau does not precede the low closing bead of the same wall",
          "[Flow][BrickCourseRamps][Regression]")
{
    const bool ascending_first = GENERATE(false, true);
    ExtrusionPath high(erPerimeter, .12, .6352f, .2f);
    high.staggered_perimeter = high.z_contoured = true;
    high.polyline.points = {Point3::new_scale(228.602, 22.645, ascending_first ? 0. : .1),
                            Point3::new_scale(228.323, 22.967, .1)};
    ExtrusionPath low(erPerimeter, .04, .45f, .1f);
    low.staggered_transition = low.z_contoured = true;
    low.polyline.points = {Point3::new_scale(227.552, 23.584, 0.), Point3::new_scale(227.835, 23.278, 0.)};
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(1.4);
    const auto ordered = detail::uphill_brick_courses({high, low}, gantry);
    REQUIRE(ordered.size() == 2);
    CHECK(ordered.front().polyline.points == low.polyline.points);
    CHECK_THAT(ordered.front().height, Catch::Matchers::WithinAbs(low.height, 1e-12));
    CHECK_THAT(ordered.front().mm3_per_mm, Catch::Matchers::WithinAbs(low.mm3_per_mm, 1e-12));
    CHECK(ordered.back().polyline.points == high.polyline.points);
    CHECK_THAT(ordered.back().height, Catch::Matchers::WithinAbs(high.height, 1e-12));
    CHECK_THAT(ordered.back().mm3_per_mm, Catch::Matchers::WithinAbs(high.mm3_per_mm, 1e-12));
    high.staggered_perimeter = false;
    CHECK(detail::uphill_brick_courses({high, low}, gantry).empty());
}

TEST_CASE("Internal bridge clearance keeps the bridge and locally realigns the brick wall stack",
          "[Flow][BrickCourseRamps][Regression]")
{
    // Same-layer slice witness: nozzle at Z34.8 passing a brick at Z34.9.
    const auto a = Point3::new_scale(192.142, 74.333, .1), b = Point3::new_scale(192.475, 73.901, .1);
    ExtrusionPath high(erPerimeter, .12, .45f, .3f);
    high.z_contoured = high.staggered_perimeter = high.staggered_transition = true;
    high.polyline.points = {a, b};
    ExtrusionEntityCollection walls, closing;
    walls.append(high);
    ExtrusionPath distant = high;
    distant.polyline.translate(Point3::new_scale(10., 0., 0.));
    walls.append(distant);
    ExtrusionPath cap = high;
    cap.staggered_perimeter = false;
    cap.height = .1f;
    cap.mm3_per_mm = .04;
    for (Point3 &point : cap.polyline.points) point.z() = 0;
    closing.append(cap);
    ExtrusionPath bridge(erInternalBridgeInfill, .12, .4f, .4f);
    bridge.polyline.points = {Point3::new_scale(192.008, 73.570, 0.), Point3::new_scale(191.405, 73.944, 0.)};
    const auto xyz = [](const Point3 &p) -> Vec3d { return p.cast<double>() * SCALING_FACTOR; };
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(1.4);
    const auto blocked = [&](const ExtrusionPath &wall) {
        const std::vector<PrintedToolpathObstacle> obstacle{
            make_printed_toolpath_obstacle({xyz(wall.first_point3()), xyz(wall.last_point3())}, wall.width)};
        return bool(check_nonplanar_deposition_clearance(xyz(bridge.first_point3()), xyz(bridge.last_point3()),
            gantry, obstacle, bridge.height));
    };
    REQUIRE(blocked(high));
    const std::vector<std::vector<const ExtrusionPath *>> bridges{{&bridge}, {}};
    detail::reconcile_short_brick_ramps({{.2, &walls}, {.2, &closing}}, [] {}, &gantry, &bridges);
    const auto &fixed = dynamic_cast<const ExtrusionPath &>(*walls.entities.front());
    const auto &fixed_cap = dynamic_cast<const ExtrusionPath &>(*closing.entities.front());
    CHECK_FALSE(blocked(fixed));
    CHECK(fixed.first_point3().z() == 0);
    CHECK(fixed.last_point3().z() == 0);
    CHECK(fixed.first_point() == a.to_point());
    CHECK(fixed.last_point() == b.to_point());
    CHECK_THAT(fixed.height, Catch::Matchers::WithinAbs(.2, 1e-6));
    CHECK_THAT(fixed_cap.height, Catch::Matchers::WithinAbs(.2, 1e-6));
    CHECK_THAT(fixed.mm3_per_mm + fixed_cap.mm3_per_mm, Catch::Matchers::WithinAbs(.16, 1e-6));
    CHECK(walls.entities.back()->first_point3() == distant.first_point3());
}

TEST_CASE("A bridge only realigns nearby brick courses and keeps their mating heights",
          "[Flow][BrickCourseRamps][Regression]")
{
    const bool thin_layer = GENERATE(false, true);
    std::array<ExtrusionEntityCollection, 9> walls;
    std::vector<detail::BrickLayer> layers;
    double input_volume = 0.;
    for (size_t i = 0; i < walls.size(); ++i) {
        const double h = thin_layer && i == 1 ? .16 : .2;
        const double top = i == walls.size() - 1 ? 0. : .1;
        const double height = h + top - (i == 0 ? 0. : .1);
        ExtrusionPath p(erPerimeter, .4 * height, .45f, float(height));
        p.z_contoured = true;
        p.staggered_perimeter = top > 0.;
        p.staggered_transition = i == 0 || top == 0.;
        p.polyline.points = {Point3::new_scale(0., 0., top), Point3::new_scale(.2, 0., top)};
        walls[i].append(p);
        layers.push_back({h, &walls[i]});
        input_volume += p.mm3_per_mm;
    }
    ExtrusionPath bridge(erInternalBridgeInfill, .08, .4f, .2f);
    bridge.polyline.points = {Point3::new_scale(-.1, .45, 0.), Point3::new_scale(.3, .45, 0.)};
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(1.4);
    std::vector<std::vector<const ExtrusionPath *>> bridges(walls.size());
    bridges[4].push_back(&bridge);
    detail::reconcile_short_brick_ramps(layers, [] {}, &gantry, &bridges);

    double previous_top = 0., output_volume = 0.;
    for (size_t i = 0; i < walls.size(); ++i) {
        CAPTURE(i);
        REQUIRE(walls[i].entities.size() == 1);
        const auto &p = dynamic_cast<const ExtrusionPath &>(*walls[i].entities.front());
        const double top = thin_layer || (i >= 3 && i <= 5) || i == walls.size() - 1 ? 0. : .1;
        CHECK(p.first_point3().z() == scaled<coord_t>(top));
        CHECK(p.last_point3().z() == scaled<coord_t>(top));
        CHECK_THAT(p.height, Catch::Matchers::WithinAbs(layers[i].height + top - previous_top, 1e-6));
        previous_top = top;
        output_volume += p.mm3_per_mm;
    }
    CHECK_THAT(output_volume, Catch::Matchers::WithinAbs(input_volume, 1e-6));
}

TEST_CASE("A new arc-anchor clearance mask respects the brick taper on other layers",
          "[Flow][BrickCourseRamps][Regression]")
{
    // An ordinary fill trapped after the arc anchors can just hit the first
    // shoulder. Multiplying a preceding taper by this one both steepens the
    // ramp and reweights the closing bead of a previously safe section.
    ExtrusionPath wall(erPerimeter, .08, .45f, .2f);
    wall.z_contoured = wall.staggered_perimeter = true;
    wall.polyline.points = {Point3::new_scale(.65, -.02, .032), Point3::new_scale(.65, .02, .032)};
    ExtrusionEntityCollection walls, entry, exit;
    walls.append(wall);
    ExtrusionPath fill(erSolidInfill, .08, .45f, .2f);
    fill.polyline.points = {Point3::new_scale(-4., 0., 0.), Point3::new_scale(0., 0., 0.)};
    const auto original = fill.polyline.points;
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(1.2);
    gantry.slices.front().height = .025;
    gantry.set_nozzle_tip_diameter(.4);
    const std::vector<std::vector<const ExtrusionPath *>> anchors{{&fill}, {}, {}};
    const auto add = [&](double x, double dz) {
        auto bead = [&](double z, double height, bool up, ExtrusionEntityCollection &out) {
            ExtrusionPath p(erPerimeter, height * .4, .45f, float(height));
            p.z_contoured = p.staggered_transition = true;
            p.staggered_perimeter = up;
            p.polyline.points = {Point3::new_scale(x, -.02, z), Point3::new_scale(x, .02, z)};
            out.append(p);
        };
        bead(dz, .2 + dz, true, entry);
        bead(0., .2 - dz, false, exit);
    };
    add(.65, .1);
    add(1.85, .1);
    add(2.65, .02);
    add(9., .1);
    detail::reconcile_short_brick_ramps({{.2, &walls}, {.2, &entry}, {.2, &exit}}, [] {}, &gantry, &anchors);
    CHECK(fill.polyline.points == original);
    CHECK(walls.entities.front()->first_point3().z() == 0);
    CHECK(entry.entities.front()->first_point3().z() == 0);
    CHECK(entry.entities[1]->first_point3().z() > 0);
    CHECK(entry.entities[1]->first_point3().z() < scaled<coord_t>(.025));
    CHECK(entry.entities[2]->first_point3().z() == scaled<coord_t>(.02));
    CHECK(entry.entities.back()->first_point3().z() == scaled<coord_t>(.1));
    for (size_t i = 0; i != entry.entities.size(); ++i) {
        const auto &base = dynamic_cast<const ExtrusionPath &>(*entry.entities[i]);
        const auto &cap = dynamic_cast<const ExtrusionPath &>(*exit.entities[i]);
        CHECK_THAT(base.height + cap.height, Catch::Matchers::WithinAbs(.4, 1e-6));
        CHECK_THAT(base.mm3_per_mm + cap.mm3_per_mm, Catch::Matchers::WithinAbs(.16, 1e-6));
    }
}

TEST_CASE("A regular bridge can clear the nozzle tip but hit a shallow brick at the shoulder",
          "[Flow][BrickCourseRamps][Regression]")
{
    // Z40.4: a real bridge anchor beside a brick course in a taper.
    const bool shoulder = GENERATE(false, true);
    ExtrusionPath wall(erPerimeter, .08, .45f, .2f);
    wall.z_contoured = wall.staggered_perimeter = true;
    wall.polyline.points = {Point3::new_scale(212.173, 46.548, .027), Point3::new_scale(212.202, 46.502, .027)};
    ExtrusionEntityCollection walls;
    walls.append(wall);
    ExtrusionPath bridge(erBridgeInfill, .12, .4f, .397607f);
    bridge.polyline.points = {Point3::new_scale(211.521, 46.52, 0.), Point3::new_scale(203.434, 38.9, 0.)};
    const auto original = bridge.polyline.points;
    SequentialGantryGeometry gantry;
    if (shoulder) {
        gantry.set_nozzle_tip_diameter(1.2);
        gantry.slices.front().height = .025;
    }
    gantry.set_nozzle_tip_diameter(.4);
    const std::vector<std::vector<const ExtrusionPath *>> bridges{{&bridge}};
    detail::reconcile_short_brick_ramps({{.2, &walls}}, [] {}, &gantry, &bridges);
    CHECK(walls.entities.front()->first_point3().z() == (shoulder ? 0 : wall.first_point3().z()));
    CHECK(walls.entities.front()->last_point3().z() == (shoulder ? 0 : wall.last_point3().z()));
    CHECK(bridge.polyline.points == original);
}

TEST_CASE("A shared Arachne fork reconciles a colliding closing course without flattening distant walls",
          "[Flow][BrickCourseRamps][Regression]")
{
    const bool joined = GENERATE(false, true);
    ExtrusionEntityCollection walls;
    ExtrusionPath high(erPerimeter, .08, .635f, .2f);
    high.z_contoured = high.staggered_perimeter = true;
    high.polyline.points = {Point3::new_scale(0., -4., .1), Point3::new_scale(0., 0., .1)};
    walls.append(high);
    ExtrusionPath low(erPerimeter, .04, .45f, .1f);
    low.z_contoured = low.staggered_transition = true;
    const double y = joined ? 0. : .08;
    low.polyline.points = {Point3::new_scale(-4., y, 0.), Point3::new_scale(0., y, 0.)};
    ExtrusionMultiPath turning(low);
    ExtrusionPath back = high;
    back.polyline.points = {Point3::new_scale(0., y, .1), Point3::new_scale(3., y + 1., .1)};
    turning.paths.push_back(back);
    walls.append(turning);
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(.4);
    detail::reconcile_short_brick_ramps({{.2, &walls}}, [] {}, &gantry);
    CHECK(walls.entities.front()->first_point3().z() == scaled<coord_t>(.1));
    CHECK(walls.entities.front()->last_point3().z() == (joined ? 0 : scaled<coord_t>(.1)));
    bool found_low_end = false;
    for_each_extrusion_path(*walls.entities.back(), [&](const ExtrusionPath &p) {
        if (p.last_point() != low.last_point()) return;
        CHECK_THAT(p.height, Catch::Matchers::WithinAbs(joined ? .2 : .1, 1e-6));
        found_low_end = true;
    });
    REQUIRE(found_low_end);
    CHECK(walls.entities.back()->last_point3().z() == scaled<coord_t>(.1));
}

TEST_CASE("Fading brick repairs across layers leaves room for the nozzle shoulder",
          "[Flow][BrickCourseRamps][Regression]")
{
    ExtrusionPath step(erPerimeter, .08, .45f, .2f);
    step.staggered_perimeter = step.z_contoured = true;
    step.polyline.points = {Point3::new_scale(0., 0., .1), Point3::new_scale(.1, 0., 0.)};
    ExtrusionEntityCollection lower, walls;
    lower.append(step);
    // Two flat walls at a common height become a low and high bead when a
    // local repair on another layer fades too abruptly across this layer.
    for (double x : {1.3, .55, 9.}) {
        ExtrusionPath wall = step;
        wall.polyline.points = {Point3::new_scale(x, 0., .1), Point3::new_scale(x, .04, .1)};
        walls.append(wall);
    }
    SequentialGantryGeometry gantry;
    gantry.set_nozzle_tip_diameter(1.2);
    gantry.slices.front().height = .025;
    gantry.set_nozzle_tip_diameter(.4);
    detail::reconcile_short_brick_ramps({{.2, &lower}, {.2, &walls}}, [] {}, &gantry);
    const auto xyz = [](const Point3 &p) -> Vec3d { return p.cast<double>() * SCALING_FACTOR; };
    const auto &high = *walls.entities.at(0);
    const auto &low = *walls.entities.at(1);
    const std::vector<PrintedToolpathObstacle> printed{
        make_printed_toolpath_obstacle({xyz(high.first_point3()), xyz(high.last_point3())}, step.width)};
    CHECK(high.first_point3().z() > 0);
    CHECK_FALSE(check_nonplanar_deposition_clearance(xyz(low.first_point3()), xyz(low.last_point3()),
        gantry, printed, step.height));
    CHECK(walls.entities.at(2)->first_point3().z() == scaled<coord_t>(.1));
}

TEST_CASE("A brick ramp can hit another wall even when their centrelines never meet",
          "[Flow][BrickCourseRamps][Regression]")
{
    const bool nearby_band = GENERATE(false, true);
    // Same-layer witness from an Arachne brick ramp at Z54.2. These two
    // unconnected walls cannot be interleaved by uphill_brick_courses.
    ExtrusionPath high(erPerimeter, .08, .445828f, .2f);
    high.staggered_perimeter = high.z_contoured = true;
    high.polyline.points = {Point3::new_scale(226.254, 26.384, .052), Point3::new_scale(226.306, 26.323, .052)};
    ExtrusionPath ramp = high;
    ramp.polyline.points = {Point3::new_scale(225.437, 26.400, 0.), Point3::new_scale(225.512, 26.472, .001)};
    ExtrusionPath remote = high;
    remote.polyline.translate(Point3::new_scale(0., 8., 0.));
    ExtrusionEntityCollection walls;
    walls.append(high);
    walls.append(ramp);
    walls.append(remote);
    SequentialGantryGeometry gantry;
    if (nearby_band) {
        gantry.set_nozzle_tip_diameter(1.6);
        gantry.slices.front().height = .025;
    }
    gantry.set_nozzle_tip_diameter(.4);
    const auto xyz = [](const Point3 &p) -> Vec3d { return p.cast<double>() * SCALING_FACTOR; };
    const auto blocked = [&](const ExtrusionPath &obstacle, const ExtrusionPath &path) {
        const std::vector<PrintedToolpathObstacle> printed{
            make_printed_toolpath_obstacle({xyz(obstacle.first_point3()), xyz(obstacle.last_point3())}, obstacle.width)};
        return bool(check_nonplanar_deposition_clearance(xyz(path.first_point3()), xyz(path.last_point3()),
            gantry, printed, path.height));
    };
    REQUIRE(blocked(high, ramp) == nearby_band);
    detail::reconcile_short_brick_ramps({{.2, &walls}}, [] {}, &gantry);
    const auto &fixed = dynamic_cast<const ExtrusionPath &>(*walls.entities[0]);
    const auto &next = dynamic_cast<const ExtrusionPath &>(*walls.entities[1]);
    CHECK_FALSE(blocked(fixed, next));
    CHECK(fixed.first_point3().z() == (nearby_band ? 0 : high.first_point3().z()));
    CHECK(next.last_point3().z() == (nearby_band ? 0 : ramp.last_point3().z()));
    CHECK(walls.entities.back()->first_point3() == remote.first_point3());
}

TEST_CASE("Feature flows use their selected tool nozzle diameters",
          "[Flow][MultiNozzle][FeatureTools]")
{
    Print print;
    Slic3r::Test::init_and_process_print({cube(10.)}, print, {
        {"nozzle_diameter", "0.2,0.6,0.8"},
        {"filament_diameter", "1.75,1.75,1.75"},
        {"layer_height", 0.1},
        {"initial_layer_print_height", 0.1},
        {"outer_wall_filament_id", 1},
        {"inner_wall_filament_id", 2},
        {"sparse_infill_filament_id", 3},
        {"outer_wall_line_width", 0.0},
        {"inner_wall_line_width", 0.0},
        {"sparse_infill_line_width", 0.0},
        {"wall_loops", 3},
        {"sparse_infill_density", "15%"},
    });

    const PrintObject &object = *print.objects().front();
    const PrintRegion &region = object.printing_region(0);
    const Flow outer = region.flow(object, frExternalPerimeter, 0.1, false);
    const Flow inner = region.flow(object, frPerimeter, 0.1, false);
    const Flow infill = region.flow(object, frInfill, 0.1, false);

    CHECK(outer.nozzle_diameter() == Catch::Approx(0.2));
    CHECK(inner.nozzle_diameter() == Catch::Approx(0.6));
    CHECK(infill.nozzle_diameter() == Catch::Approx(0.8));
    CHECK(outer.width() < inner.width());
    CHECK(inner.width() < infill.width());
}

static double total_positive_extrusion(const std::string &gcode)
{
    double total = 0.;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&total](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (line.extruding(self))
            total += line.dist_E(self);
    });
    return total;
}

static std::vector<std::pair<const Layer *, const ExtrusionPath *>> staggered_wall_paths(const Print &print)
{
    std::vector<std::pair<const Layer *, const ExtrusionPath *>> result;
    const auto collect = [&result](const Layer *layer, const ExtrusionEntity &entity, const auto &self) -> void {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
            if (path->staggered_perimeter)
                result.emplace_back(layer, path);
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
            for (const ExtrusionPath &path : loop->paths)
                if (path.staggered_perimeter)
                    result.emplace_back(layer, &path);
        } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
            for (const ExtrusionPath &path : multipath->paths)
                if (path.staggered_perimeter)
                    result.emplace_back(layer, &path);
        } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
            for (const ExtrusionEntity *child : collection->entities)
                self(layer, *child, self);
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                collect(layer, region->perimeters, collect);
    return result;
}

TEST_CASE("Staggered perimeters raise only supported odd inner walls", "[Flow][StaggeredPerimeters]")
{
    for (const std::string generator : {"classic", "arachne"}) {
        CAPTURE(generator);
        Print print;
        Slic3r::Test::init_and_process_print({cube(10.)}, print, {
            {"layer_height", 0.2},
            {"initial_layer_print_height", 0.2},
            {"wall_generator", generator},
            {"wall_loops", 4},
            {"top_shell_layers", 0},
            {"bottom_shell_layers", 0},
            {"sparse_infill_density", "0%"},
            {"perimeter_layering", "brick"},
            {"staggered_perimeter_offset", "50%"}
        });

        const auto paths = staggered_wall_paths(print);
        REQUIRE_FALSE(paths.empty());
        bool found_course_entry = false;
        for (const auto &[layer, path_ptr] : paths) {
            const ExtrusionPath &path = *path_ptr;
            CHECK(layer->lower_layer != nullptr);
            CHECK(path.role() == erPerimeter);
            CHECK(path.inset_idx > 0);
            CHECK(path.inset_idx % 2 == 1);
            CHECK(path.z_contoured);
            CHECK_FALSE(path.nonplanar_surface);
            REQUIRE_FALSE(path.polyline.points.empty());
            // Entry and exit transition beads are still brick-course
            // geometry. Neither may be exposed as a visible top surface.
            REQUIRE(layer->upper_layer != nullptr);
            const Polygons footprint = path.polygons_covered_by_width(
                float(SCALED_EPSILON));
            REQUIRE_FALSE(footprint.empty());
            CHECK(diff_ex(footprint, layer->upper_layer->lslices,
                          ApplySafetyOffset::No).empty());
            const bool raised = std::any_of(
                path.polyline.points.begin(), path.polyline.points.end(),
                [](const Point3 &point) { return point.z() > 0; });
            if (raised) {
                CHECK(std::all_of(path.polyline.points.begin(), path.polyline.points.end(),
                    [](const Point3 &point) {
                        return std::abs(point.z() - coord_t(scale_(0.1))) <= 1;
                    }));
                found_course_entry |= path.height > 0.2f + float(EPSILON);
            } else {
                FAIL("Nominal exit transitions must not use the brick preview role");
            }
        }
        CHECK(found_course_entry);
    }
}

TEST_CASE("Raised brick beads stay supported underneath outward steps",
          "[Flow][StaggeredPerimeters][Regression]")
{
    const std::string generator = GENERATE("classic", "arachne");
    TriangleMesh model = make_cube(10., 20., 2.);
    TriangleMesh upper = make_cube(20., 20., 2.);
    upper.translate(0., 0., 2.);
    model.merge(upper);
    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_generator", generator},
        {"wall_loops", 4},
        // Test the brick eligibility itself, independently of overhang role tagging.
        {"detect_overhang_wall", false},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeters_inner_only", true},
        {"staggered_perimeter_offset", "50%"}
    });
    const auto paths = staggered_wall_paths(print);
    REQUIRE_FALSE(paths.empty());
    for (const auto &[layer, path] : paths) {
        REQUIRE(layer->lower_layer != nullptr);
        const Polygons footprint = path->polygons_covered_by_width(float(SCALED_EPSILON));
        CAPTURE(generator, layer->print_z, path->width, path->height);
        // Clipping and interpolated ramp vertices round to integer coordinates.
        // Allow two coordinate units, not a printable overhang allowance.
        CHECK(diff_ex(footprint, offset_ex(layer->lower_layer->lslices, 2.),
                      ApplySafetyOffset::No).empty());
    }
}

TEST_CASE("Staggered perimeters can include buried outer walls",
          "[Flow][StaggeredPerimeters]")
{
    Print print;
    Slic3r::Test::init_and_process_print({cube(10.)}, print, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_loops", 4},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeters_inner_only", 0},
        {"staggered_perimeter_offset", "50%"}
    });

    const auto paths = staggered_wall_paths(print);
    REQUIRE_FALSE(paths.empty());
    bool found_outer_wall = false;
    bool found_outer_entry_transition = false;
    for (const auto &[layer, path] : paths) {
        if (path->inset_idx != 0)
            continue;
        found_outer_wall = true;
        CHECK(path->role() == erExternalPerimeter);
        CHECK(layer->lower_layer != nullptr);
        CHECK(layer->upper_layer != nullptr);
        const Polygons footprint = path->polygons_covered_by_width(
            float(SCALED_EPSILON));
        REQUIRE_FALSE(footprint.empty());
        const ExPolygons changed = xor_ex(
            layer->lslices, layer->upper_layer->lslices,
            ApplySafetyOffset::No);
        CHECK((changed.empty() || intersection_ex(
            footprint, changed, ApplySafetyOffset::No).empty()));
        found_outer_entry_transition |=
            path->height > layer->height + float(EPSILON);
    }
    CHECK(found_outer_wall);
    CHECK(found_outer_entry_transition);
}

TEST_CASE("Staggered wall entities are emitted from lower to higher Z",
          "[Flow][StaggeredPerimeters][Ordering]")
{
    Print print;
    Slic3r::Test::init_and_process_print({cube(10.)}, print, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_loops", 4},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeters_inner_only", 0},
        {"staggered_perimeter_offset", "50%"}
    });

    const auto maximum_z = [](const ExtrusionEntity &entity, const auto &self) -> coord_t {
        coord_t result = 0;
        const auto inspect_path = [&result](const ExtrusionPath &path) {
            for (const Point3 &point : path.polyline.points)
                result = std::max(result, point.z());
        };
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
            inspect_path(*path);
        else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            for (const ExtrusionPath &path : loop->paths)
                inspect_path(path);
        else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
            for (const ExtrusionPath &path : multipath->paths)
                inspect_path(path);
        else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            for (const ExtrusionEntity *child : collection->entities)
                result = std::max(result, self(*child, self));
        return result;
    };
    bool checked_dependency = false;
    const auto inspect_collection = [&maximum_z, &checked_dependency](
        const ExtrusionEntity &entity, const auto &self) -> void {
        const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity);
        if (collection == nullptr)
            return;
        coord_t previous = 0;
        bool has_raised = false;
        for (const ExtrusionEntity *child : collection->entities) {
            const coord_t current = maximum_z(*child, maximum_z);
            CHECK(current >= previous);
            previous = current;
            has_raised |= current > 0;
            self(*child, self);
        }
        checked_dependency |= has_raised && collection->entities.size() > 1;
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                inspect_collection(region->perimeters, inspect_collection);

    CHECK(checked_dependency);
}

TEST_CASE("Brick transition beads do not activate non-planar travel clearance",
          "[Flow][StaggeredPerimeters][GCode][Regression]")
{
    const std::string gcode = slice({cube(10.)}, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_loops", 4},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "15%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeter_offset", "50%"}
    });

    CHECK(gcode.find(";TYPE:Brick wall") != std::string::npos);
    CHECK(gcode.find("raise for non-planar toolhead clearance") == std::string::npos);
    CHECK(gcode.find("non-planar transition") == std::string::npos);
    CHECK(gcode.find("non-planar traverse") == std::string::npos);
}

TEST_CASE("Legacy non-planar export preserves vertical-only bounds without new planning modes",
          "[Flow][NonplanarSurface][GCode][Regression]")
{
    const bool exceeds_height = GENERATE(false, true);
    Print print;
    Slic3r::Test::init_and_process_print({cube(2.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"wall_loops", 2}, {"printable_height", 10.},
        {"enable_nonplanar", false}, {"nonplanar_layers", false}
    });
    bool marked = false;
    const auto mark_path = [&](ExtrusionEntity &entity, const auto &self) -> void {
        if (marked)
            return;
        if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity)) {
            if (!loop->paths.empty()) {
                ExtrusionPath &path = loop->paths.front();
                path.nonplanar_surface = true;
                path.z_contoured = true;
                for (Point3 &point : path.polyline.points)
                    point.z() = scale_(exceeds_height ? 11. : 0.);
                marked = true;
            }
        } else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity)) {
            for (ExtrusionEntity *child : collection->entities)
                self(*child, self);
        }
    };
    for (PrintObject *object : print.objects())
        for (Layer *layer : object->layers())
            for (LayerRegion *region : layer->regions())
                mark_path(region->perimeters, mark_path);
    REQUIRE(marked);
    ScopedTemporaryFile output(".gcode");
    if (exceeds_height) {
        REQUIRE_THROWS_WITH(print.export_gcode(output.string(), nullptr, nullptr),
            Catch::Matchers::ContainsSubstring("vertical build limits"));
    } else {
        // The helper's origin-centered fixture includes negative XY. New
        // machine-frame XY checks must not affect this legacy surface path.
        REQUIRE_NOTHROW(print.export_gcode(output.string(), nullptr, nullptr));
    }
}

TEST_CASE("Standard perimeter layering ignores a stale legacy brick flag",
          "[Flow][StaggeredPerimeters][GCode][Regression]")
{
    const std::string gcode = slice({cube(10.)}, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_loops", 4},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "15%"},
        {"perimeter_layering", "standard"},
        // Profiles saved by an older build may retain this compatibility key.
        // The visible selector is authoritative once it is present.
        {"staggered_perimeters", 1},
        {"staggered_perimeter_offset", "50%"}
    });

    CHECK(gcode.find(";TYPE:Brick wall") == std::string::npos);
}

TEST_CASE("Staggered inner walls continue through shrinking outlines", "[Flow][StaggeredPerimeters][Regression]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {TriangleMesh(its_make_frustum(10., 10., PI / 32.))}, print, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_loops", 3},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeter_offset", "50%"}
    });

    const auto paths = staggered_wall_paths(print);
    std::set<size_t> staggered_layers;
    for (const auto &[layer, path] : paths)
        staggered_layers.insert(layer->id());

    // A 10 mm frustum at 0.2 mm has 50 layers. Every non-boundary layer
    // retains an odd inner wall even though the next outline is smaller.
    CHECK(staggered_layers.size() >= 48);
}

TEST_CASE("Staggered perimeters split partially covered wall paths", "[Flow][StaggeredPerimeters][Regression]")
{
    TriangleMesh model = make_cube(20., 20., 2.);
    TriangleMesh upper = make_cube(10., 20., 2.);
    upper.translate(0., 0., 2.);
    model.merge(upper);

    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2},
        {"wall_generator", "arachne"},
        {"wall_loops", 4},
        {"top_shell_layers", 0},
        {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeter_offset", "50%"}
    });

    bool found_partially_staggered_path = false;
    bool found_contiguous_transition = false;
    bool found_half_height_ramp = false;
    bool found_low_course_first = false;
    const auto inspect_paths = [&found_partially_staggered_path,
                                &found_contiguous_transition,
                                &found_half_height_ramp,
                                &found_low_course_first](const ExtrusionPaths &paths) {
        const auto is_raised = [](const ExtrusionPath &path) {
            return path.staggered_perimeter && std::any_of(
                path.polyline.points.begin(), path.polyline.points.end(),
                [](const Point3 &point) { return point.z() > 0; });
        };
        const bool has_staggered = std::any_of(paths.begin(), paths.end(), is_raised);
        const bool has_nominal_inner = std::any_of(paths.begin(), paths.end(),
            [&is_raised](const ExtrusionPath &path) {
                return !is_raised(path) && path.role() == erPerimeter &&
                       path.inset_idx > 0 && path.inset_idx % 2 == 1;
            });
        if (!has_staggered || !has_nominal_inner)
            return;
        found_partially_staggered_path = true;
        const auto path_min_z = [](const ExtrusionPath &path) {
            coord_t minimum = std::numeric_limits<coord_t>::max();
            for (const Point3 &point : path.polyline.points)
                minimum = std::min(minimum, point.z());
            return minimum;
        };
        const auto lowest_path = std::min_element(
            paths.begin(), paths.end(),
            [&path_min_z](const ExtrusionPath &left, const ExtrusionPath &right) {
                return path_min_z(left) < path_min_z(right);
            });
        const coord_t course_minimum = path_min_z(*lowest_path);
        found_low_course_first |= path_min_z(paths.front()) == course_minimum;
        for (size_t idx = 1; idx < paths.size(); ++idx) {
            const ExtrusionPath &before = paths[idx - 1];
            const ExtrusionPath &after = paths[idx];
            if (is_raised(before) != is_raised(after) &&
                before.last_point3().to_point() == after.first_point3().to_point()) {
                found_contiguous_transition = true;
                CHECK(before.last_point3().z() == after.first_point3().z());
                const ExtrusionPath &staggered = is_raised(before) ? before : after;
                const auto z_extents = std::minmax_element(
                    staggered.polyline.points.begin(), staggered.polyline.points.end(),
                    [](const Point3 &left, const Point3 &right) {
                        return left.z() < right.z();
                    });
                const coord_t minimum_z = z_extents.first->z();
                const coord_t maximum_z = z_extents.second->z();
                if (minimum_z != maximum_z)
                    CHECK(staggered.staggered_transition);
                found_half_height_ramp |= std::any_of(
                    staggered.polyline.points.begin(), staggered.polyline.points.end(),
                    [minimum_z, maximum_z](const Point3 &point) {
                        return point.z() > minimum_z && point.z() < maximum_z;
                    });
            }
        }
    };
    const auto visit = [&inspect_paths](const ExtrusionEntity &entity, const auto &self) -> void {
        if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            inspect_paths(loop->paths);
        else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
            inspect_paths(multipath->paths);
        else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            for (const ExtrusionEntity *child : collection->entities)
                self(*child, self);
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                visit(region->perimeters, visit);

    CHECK(found_partially_staggered_path);
    CHECK(found_contiguous_transition);
    CHECK(found_half_height_ramp);
    CHECK(found_low_course_first);
}

TEST_CASE("Brick walls retain their height and connectivity at changing material boundaries", "[Flow][StaggeredPerimeters][MultiMaterial][Regression]")
{
    const std::string generator = GENERATE("classic", "arachne");
    CAPTURE(generator);
    auto config = multifilament_config(2, {
        {"wall_generator", generator}, {"wall_loops", 3},
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_shell_layers", 0}, {"bottom_shell_layers", 0},
        {"sparse_infill_density", "0%"},
        {"perimeter_layering", "brick"},
        {"staggered_perimeter_offset", "50%"},
        {"staggered_perimeters_inner_only", true},
        {"seam_gap", 0.}, {"seam_slope_type", "none"},
        {"seam_start_on_inner_wall", true}, {"enable_arc_fitting", false},
        {"skirt_loops", 0}, {"brim_type", "no_brim"},
        {"gcode_comments", true}
    });
    // Two complementary volumes form a solid block, while the colour boundary
    // moves at Z2. Aggregate object coverage cannot detect this interface.
    TriangleMesh first = make_cube(10., 12., 2.);
    TriangleMesh upper_first = make_cube(6., 12., 2.);
    upper_first.translate(0., 0., 2.);
    first.merge(upper_first);
    TriangleMesh second = make_cube(2., 12., 2.);
    second.translate(10., 0., 0.);
    TriangleMesh upper_second = make_cube(6., 12., 2.);
    upper_second.translate(6., 0., 2.);
    second.merge(upper_second);
    Print print;
    Model model;
    init_print(std::vector<TriangleMesh>{first}, print, model, config, nullptr, false);
    auto *object = model.objects.front();
    object->volumes.front()->config.set_key_value("extruder", new ConfigOptionInt(1));
    object->add_volume(second)->config.set_key_value("extruder", new ConfigOptionInt(2));
    print.apply(model, config);
    print.process();
    size_t raised_paths = 0;
    size_t checked_joins = 0;
    double planned_length = 0.;
    std::vector<std::pair<Vec3d, Vec3d>> planned_segments;
    const Vec2d origin = unscale(print.objects().front()->instances().front().shift);
    for (const Layer *layer : print.objects().front()->layers()) {
        REQUIRE(layer->regions().size() == 2);
        for (const LayerRegion *region : layer->regions()) {
            const auto inspect_paths = [&](const ExtrusionPaths &paths, bool closed) {
                for (size_t i = 0; i < paths.size(); ++i) {
                    const auto &path = paths[i];
                    for (const Line3 &segment : path.polyline.lines()) {
                        planned_length += (segment.b - segment.a).cast<double>().norm() * SCALING_FACTOR;
                        const Vec3d offset(origin.x(), origin.y(), layer->print_z);
                        planned_segments.emplace_back(segment.a.cast<double>() * SCALING_FACTOR + offset,
                                                      segment.b.cast<double>() * SCALING_FACTOR + offset);
                    }
                    if (i + 1 < paths.size() || closed) {
                        const auto &next = paths[(i + 1) % paths.size()];
                        CHECK_THAT(unscale<double>((path.last_point() - next.first_point()).cast<double>().norm()),
                                   Catch::Matchers::WithinAbs(0., 0.002));
                        ++checked_joins;
                    }
                    if (!path.staggered_perimeter)
                        continue;
                    ++raised_paths;
                    // A raised course must not lose its Z when clipping splits
                    // it. A native-grid-sized fragment at a ramp toe can round
                    // entirely to zero; qualify that exception against its
                    // connected course, not merely the staggered preview flag.
                    REQUIRE_FALSE(path.polyline.points.empty());
                    const auto highest = std::max_element(path.polyline.points.begin(), path.polyline.points.end(),
                        [](const Point3 &a, const Point3 &b) { return a.z() < b.z(); });
                    if (highest->z() == 0) {
                        REQUIRE(path.staggered_transition);
                        for (const Point3& point : path.polyline.points) CHECK(point.z() == 0);
                        size_t first = i, last = i;
                        for (size_t steps = 0; steps + 1 < paths.size(); ++steps) {
                            if (!closed && first == 0) break;
                            const size_t previous = (first + paths.size() - 1) % paths.size();
                            if (!paths[previous].staggered_perimeter ||
                                paths[previous].last_point3() != paths[first].first_point3()) break;
                            first = previous;
                        }
                        for (size_t steps = 0; steps + 1 < paths.size(); ++steps) {
                            if (!closed && last + 1 == paths.size()) break;
                            const size_t next = (last + 1) % paths.size();
                            if (next == first || !paths[next].staggered_perimeter ||
                                paths[last].last_point3() != paths[next].first_point3()) break;
                            last = next;
                        }
                        const size_t previous = (i + paths.size() - 1) % paths.size();
                        const size_t next = (i + 1) % paths.size();
                        const bool start_toe = first == i && (closed || i > 0) &&
                            !paths[previous].staggered_perimeter && paths[previous].last_point3() == path.first_point3();
                        const bool end_toe = last == i && (closed || i + 1 < paths.size()) &&
                            !paths[next].staggered_perimeter && path.last_point3() == paths[next].first_point3();
                        REQUIRE(start_toe != end_toe);
                        REQUIRE(first != last);
                        coord_t course_height = 0;
                        for (size_t member = first;; member = (member + 1) % paths.size()) {
                            REQUIRE(paths[member].staggered_perimeter);
                            CHECK(paths[member].role() == path.role());
                            for (const Point3& point : paths[member].polyline.points)
                                course_height = std::max(course_height, point.z());
                            if (member == last) break;
                            REQUIRE(paths[member].last_point3() == paths[(member + 1) % paths.size()].first_point3());
                        }
                        const double offset = scale_(layer->height * .5);
                        CHECK_THAT(double(course_height), Catch::Matchers::WithinAbs(offset, 1.));
                        // Even at the shortest permitted ramp, the entire toe
                        // must lie within half a native Z unit of the base.
                        // This rejects genuinely flattened finite-length beads.
                        CHECK(path.polyline.length() <= 1.);
                    } else CHECK(highest->z() > 0);
                    REQUIRE(layer->upper_layer != nullptr);
                    const auto upper = offset_ex(to_expolygons(layer->upper_layer
                        ->get_region(region->region().print_object_region_id())->slices.surfaces), scale_(0.002));
                    const auto outside = diff_ex(path.polygons_covered_by_width(), upper);
                    double outside_area = 0.;
                    for (const auto &polygon : outside)
                        outside_area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
                    CHECK(outside_area < 0.001);
                }
            };
            const auto visit = [&](const auto &self, const ExtrusionEntity &entity) -> void {
                if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
                    inspect_paths(loop->paths, true);
                else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity))
                    inspect_paths(multi->paths, false);
                else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                    for (const auto *child : collection->entities) self(self, *child);
                else if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
                    inspect_paths(ExtrusionPaths{*path}, false);
            };
            visit(visit, region->perimeters);
        }
    }
    CHECK(raised_paths > 0);
    CHECK(checked_joins > 0);
    // Export as well: extra connectors or seam-primer holes can be introduced
    // after the in-memory geometry passes all its checks.
    const std::string output = gcode(print);
    double emitted_length = 0.;
    double maximum_deviation = 0.;
    size_t emitted_segments = 0;
    int active_tool = 0;
    std::set<int> perimeter_tools;
    GCodeReader reader;
    reader.parse_buffer(output, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("T0")) active_tool = 0;
        if (line.cmd_is("T1")) active_tool = 1;
        const std::string comment(line.comment());
        // Internal entry/finish now own disjoint pieces of the original wall.
        // Count those pieces, but not the added cross-wall connectors, when
        // checking conservation against the pre-seam perimeter geometry.
        const bool original_wall = comment.find("perimeter") != std::string::npos ||
            comment.find("outer wall seam prime") != std::string::npos ||
            comment.find("inner wall seam restore") != std::string::npos ||
            comment.find("outer wall seam finish") != std::string::npos;
        if (line.extruding(self) && original_wall) {
            perimeter_tools.insert(active_tool);
            ++emitted_segments;
            emitted_length += std::hypot(line.dist_XY(self), line.new_Z(self) - self.z());
            const Vec3d start(self.x(), self.y(), self.z());
            const Vec3d end(line.new_X(self), line.new_Y(self), line.new_Z(self));
            for (double t : {0.25, 0.5, 0.75}) {
                const Vec3d sample = start + t * (end - start);
                double closest = std::numeric_limits<double>::max();
                for (const auto &[a, b] : planned_segments) {
                    const Vec3d delta = b - a;
                    const double u = delta.squaredNorm() > 0. ?
                        std::clamp((sample - a).dot(delta) / delta.squaredNorm(), 0., 1.) : 0.;
                    closest = std::min(closest, (sample - a - u * delta).norm());
                }
                maximum_deviation = std::max(maximum_deviation, closest);
            }
        }
    });
    REQUIRE(emitted_segments > 0);
    CHECK(perimeter_tools == std::set<int>{0, 1});
    CHECK(maximum_deviation < 0.003);
    // Endpoint rounding to 0.001 mm can change each segment's length by up
    // to sqrt(3)*0.001 mm; accumulate that bound instead of a fixed tolerance.
    CHECK_THAT(emitted_length, Catch::Matchers::WithinAbs(planned_length, emitted_segments * std::sqrt(3.) * 0.001));
}

TEST_CASE("Staggered perimeters do not thicken into neighboring wall courses", "[Flow][StaggeredPerimeters]")
{
    const auto extrusion_for = [](bool enabled, double flow) {
        return total_positive_extrusion(slice({cube(10.)}, {
            {"layer_height", 0.2},
            {"initial_layer_print_height", 0.2},
            {"wall_loops", 4},
            {"top_shell_layers", 0},
            {"bottom_shell_layers", 0},
            {"sparse_infill_density", "0%"},
            {"perimeter_layering", enabled ? "brick" : "standard"},
            {"seam_slope_type", "none"},
            {"seam_start_on_inner_wall", false},
            {"seam_gap", "0%"},
            {"retraction_length", 0},
            {"inner_walls_flow_ratio", std::to_string(flow * 100.) + "%"}
        }));
    };

    // Shifted-course entry/realignment and quantized G-code need not have
    // bit-identical volume to planar paths. Bound that difference separately;
    // the same brick geometry below must remain unchanged at 110%.
    CHECK_THAT(extrusion_for(true, 1.00),
               Catch::Matchers::WithinRel(extrusion_for(false, 1.00), 1e-4));
    CHECK(extrusion_for(false, 1.10) > extrusion_for(false, 1.00));
    CHECK_THAT(extrusion_for(true, 1.10),
               Catch::Matchers::WithinAbs(extrusion_for(true, 1.00), 1e-4));
    CHECK(extrusion_for(true, 0.90) < extrusion_for(true, 1.00));
}

TEST_CASE("Intermediate inner wall flow changes only prints with at least three walls", "[Flow][Regression]")
{
    const auto extrusion_for = [](int walls, double inner_walls_flow) {
        return total_positive_extrusion(slice({cube(10.)}, {
            {"wall_generator", "classic"},
            {"wall_loops", walls},
            {"top_shell_layers", 0},
            {"bottom_shell_layers", 0},
            {"sparse_infill_density", "0%"},
            {"set_other_flow_ratios", 0},
            {"inner_walls_flow_ratio", std::to_string(inner_walls_flow * 100.) + "%"}
        }));
    };

    CHECK_THAT(extrusion_for(2, 1.5), Catch::Matchers::WithinAbs(extrusion_for(2, 1.0), 1e-5));
    CHECK(extrusion_for(3, 1.5) > extrusion_for(3, 1.0));
}

TEST_CASE("Intermediate inner wall flow preserves first and exposed top layers", "[Flow][Regression]")
{
    const auto extrusion_for = [](double height, double inner_walls_flow) {
        return total_positive_extrusion(slice({make_cube(10., 10., height)}, {
            {"layer_height", 0.2},
            {"initial_layer_print_height", 0.2},
            {"wall_generator", "classic"},
            {"wall_loops", 3},
            {"top_shell_layers", 3},
            {"bottom_shell_layers", 3},
            {"sparse_infill_density", "0%"},
            {"set_other_flow_ratios", 0},
            {"inner_walls_flow_ratio", std::to_string(inner_walls_flow * 100.) + "%"}
        }));
    };

    CHECK_THAT(extrusion_for(0.4, 1.5), Catch::Matchers::WithinAbs(extrusion_for(0.4, 1.0), 1e-5));
    CHECK(extrusion_for(2.0, 1.5) > extrusion_for(2.0, 1.0));
}

TEST_CASE("Intermediate inner wall flow is represented by the G-code preview width", "[Flow][Preview][Regression]")
{
    const auto maximum_preview_width = [](double inner_walls_flow) {
        Print print;
        Slic3r::Test::init_and_process_print({make_cube(10., 10., 2.)}, print, {
            {"layer_height", 0.2},
            {"initial_layer_print_height", 0.2},
            {"wall_generator", "classic"},
            {"wall_loops", 3},
            {"top_shell_layers", 0},
            {"bottom_shell_layers", 0},
            {"sparse_infill_density", "0%"},
            {"set_other_flow_ratios", 0},
            {"inner_walls_flow_ratio", std::to_string(inner_walls_flow * 100.) + "%"}
        });

        ScopedTemporaryFile gcode_file(".gcode");
        GCodeProcessorResult preview;
        print.export_gcode(gcode_file.string(), &preview, nullptr);

        float maximum = 0.f;
        for (const auto &move : preview.moves)
            if (move.type == EMoveType::Extrude && move.extrusion_role == erPerimeter)
                maximum = std::max(maximum, move.width);
        return maximum;
    };

    const float normal_width = maximum_preview_width(1.);
    CHECK(normal_width > 0.f);
    CHECK(maximum_preview_width(1.5) > normal_width);
}

/// Test the expected behavior for auto-width,
/// spacing, etc
SCENARIO("Flow math for non-bridges", "[Flow]") {
    GIVEN("Nozzle Diameter of 0.4, a desired width of 1mm and layer height of 0.5") {
        ConfigOptionFloatOrPercent	width(1.0, false);
        float nozzle_diameter	= 0.4f;
        float layer_height		= 0.4f;

        // Spacing for non-bridges is has some overlap
        THEN("External perimeter flow has spacing fixed to 1.125 * nozzle_diameter") {
            auto flow = Flow::new_from_config_width(frExternalPerimeter, ConfigOptionFloatOrPercent(0, false), nozzle_diameter, layer_height);
            REQUIRE(flow.spacing() == Catch::Approx(1.125 * nozzle_diameter - layer_height * (1.0 - PI / 4.0)));
        }

        THEN("Internal perimeter flow has spacing fixed to 1.125 * nozzle_diameter") {
            auto flow = Flow::new_from_config_width(frPerimeter, ConfigOptionFloatOrPercent(0, false), nozzle_diameter, layer_height);
            REQUIRE(flow.spacing() == Catch::Approx(1.125 *nozzle_diameter - layer_height * (1.0 - PI / 4.0)));
        }
        THEN("Spacing for supplied width is 0.8927f") {
            auto flow = Flow::new_from_config_width(frExternalPerimeter, width, nozzle_diameter, layer_height);
            REQUIRE(flow.spacing() == Catch::Approx(width.value - layer_height * (1.0 - PI / 4.0)));
            flow = Flow::new_from_config_width(frPerimeter, width, nozzle_diameter, layer_height);
            REQUIRE(flow.spacing() == Catch::Approx(width.value - layer_height * (1.0 - PI / 4.0)));
        }
    }
    /// Check the min/max
    GIVEN("Nozzle Diameter of 0.25") {
        float nozzle_diameter	= 0.25f;
        float layer_height		= 0.5f;
        WHEN("layer height is set to 0.2") {
            layer_height = 0.15f;
            THEN("Max width is set.") {
                auto flow = Flow::new_from_config_width(frPerimeter, ConfigOptionFloatOrPercent(0, false), nozzle_diameter, layer_height);
                REQUIRE(flow.width() == Catch::Approx(1.125 * nozzle_diameter));
            }
        }
        WHEN("Layer height is set to 0.25") {
            layer_height = 0.25f;
            THEN("Min width is set.") {
                auto flow = Flow::new_from_config_width(frPerimeter, ConfigOptionFloatOrPercent(0, false), nozzle_diameter, layer_height);
                REQUIRE(flow.width() == Catch::Approx(1.125 * nozzle_diameter));
            }
        }
    }

#if 0
    /// Check for an edge case in the maths where the spacing could be 0; original
    /// math is 0.99. Slic3r issue #4654
    GIVEN("Input spacing of 0.414159 and a total width of 2") {
        double in_spacing = 0.414159;
        double total_width = 2.0;
        auto flow = Flow::new_from_spacing(1.0, 0.4, 0.3);
        WHEN("solid_spacing() is called") {
            double result = flow.solid_spacing(total_width, in_spacing);
            THEN("Yielded spacing is greater than 0") {
                REQUIRE(result > 0);
            }
        }
    }
#endif    

}

/// Spacing, width calculation for bridge extrusions
SCENARIO("Flow math for bridges", "[Flow]") {
    GIVEN("Nozzle Diameter of 0.4, a desired width of 1mm and layer height of 0.5") {
		float nozzle_diameter	= 0.4f;
		float bridge_flow		= 1.0f;
        WHEN("Flow role is frExternalPerimeter") {
            auto flow = Flow::bridging_flow(nozzle_diameter * sqrt(bridge_flow), nozzle_diameter);
            THEN("Bridge width is same as nozzle diameter") {
                REQUIRE(flow.width() == Catch::Approx(nozzle_diameter));
            }
            THEN("Bridge spacing is same as nozzle diameter + BRIDGE_EXTRA_SPACING") {
                REQUIRE(flow.spacing() == Catch::Approx(nozzle_diameter + BRIDGE_EXTRA_SPACING));
            }
        }
    }
}

TEST_CASE("A flow ratio scales the cross-section of a line", "[Flow][Regression]")
{
    // At 0.2 mm layers a 0.2 mm line can't get narrower, so a ratio below 1 turns it into a round strand.
    // A 0.3 mm line narrows instead, and a ratio above 1 grows the line.
    const auto [width, ratio] = GENERATE(table<float, double>({ { 0.2f, 0.95 }, { 0.2f, 0.5 }, { 0.3f, 0.95 }, { 0.2f, 1.2 } }));
    const Flow flow(width, 0.2f, 0.2f);

    CHECK_THAT(flow.with_flow_ratio(ratio).mm3_per_mm(), Catch::Matchers::WithinRel(ratio * flow.mm3_per_mm(), 1e-4));
}
