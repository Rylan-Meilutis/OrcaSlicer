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
