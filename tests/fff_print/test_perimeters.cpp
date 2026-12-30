#include <catch2/catch_all.hpp>
#include <string_view>

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/PerimeterGenerator.hpp"
#include "libslic3r/SurfaceCollection.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/HullLineTaper.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include "libslic3r/PrintConfig.hpp"
#include <cstddef>
#include "libslic3r/libslic3r.h"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/SurfaceCollection.hpp"
#include <limits>
#include <string>
#include <set>
#include <utility>
#include <vector>

#include "test_helpers.hpp"
#include "test_utils.hpp"

using namespace Slic3r;
using namespace Slic3r::Test;

TEST_CASE("Curved clearance preserves native walls and limits only local compensation", "[Perimeters][NonplanarClearance]")
{
    const std::string wall_generator = GENERATE(std::string("classic"), std::string("arachne"));
    const bool precise = GENERATE(false, true);
    CAPTURE(wall_generator, precise);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"wall_generator", wall_generator}, {"precise_outer_wall", precise},
        {"wall_sequence", "inner wall/outer wall"}, {"wall_loops", 2},
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"outer_wall_line_width", 0.45}, {"inner_wall_line_width", 0.45},
        {"localized_shrinkage_strategy", "dimensional_compensation"},
        {"hull_line_perimeter_expansion", 0.02}, {"detect_overhang_wall", false},
        {"only_one_wall_top", false}, {"sparse_infill_density", "15%"},
    });
    Print print;
    Model model;
    init_print({cube(20.)}, print, model, config);
    PrintObject &object = *const_cast<PrintObject *>(print.objects().front());
    object.slice();
    LayerRegion *region = object.layers().at(1)->get_region(0);
    LayerRegionPtrs regions{region};
    const ExPolygon square(Polygon({Point::new_scale(0., 0.), Point::new_scale(20., 0.),
        Point::new_scale(20., 20.), Point::new_scale(0., 20.)}));
    const ExPolygons clearance{ExPolygon(Polygon({Point::new_scale(-1., -1.), Point::new_scale(1., -1.),
        Point::new_scale(1., 21.), Point::new_scale(-1., 21.)}))};
    auto generate = [&](bool compensated, const ExPolygons &mask) {
        SurfaceCollection source;
        source.append(ExPolygons{square}, stInternal);
        source.surfaces.front().hull_line_transition = compensated;
        ExtrusionEntityCollection walls, gaps;
        SurfaceCollection fill;
        ExPolygons overlap;
        PerimeterGenerator generator(&source, &regions, 0.2, 0.3, region->flow(frPerimeter),
            &region->region().config(), &region->layer()->object()->config(), &print.config(),
            false, 0., &walls, &gaps, &fill, &overlap);
        generator.layer_id = 1;
        generator.ext_perimeter_flow = region->flow(frExternalPerimeter);
        generator.solid_infill_flow = region->flow(frSolidInfill);
        generator.nonplanar_clearance_boundary = mask;
        if (wall_generator == "classic") generator.process_classic();
        else generator.process_arachne();
        const ExtrusionEntityCollection flat = walls.flatten();
        REQUIRE_FALSE(flat.empty());
        Polygons coverage;
        for (const ExtrusionEntity *entity : flat.entities) {
            const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity);
            REQUIRE(loop != nullptr);
            REQUIRE_FALSE(loop->paths.empty());
            CHECK(loop->first_point() == loop->last_point());
            for (const ExtrusionPath &path : loop->paths)
                if (path.role() == erExternalPerimeter)
                    append(coverage, offset(path.polyline.to_polyline(), scale_(path.width / 2.), jtRound, etOpenRound));
        }
        REQUIRE_FALSE(coverage.empty());
        return union_ex(coverage);
    };
    const ExPolygons native = generate(false, {});
    const ExPolygons expanded = generate(true, {});
    const ExPolygons guarded = generate(true, clearance);
    // Compare the straight middle of each edge, away from the intentional
    // compensation transition at the ends. A 2um envelope bounds integer
    // polygon and variable-width conversion rounding, not the 20um expansion.
    auto edge = [](double x) { return ExPolygons{ExPolygon(Polygon({
        Point::new_scale(x - 1., 2.), Point::new_scale(x + 1., 2.),
        Point::new_scale(x + 1., 18.), Point::new_scale(x - 1., 18.)}))}; };
    const ExPolygons near = edge(0.), far = edge(20.);
    CHECK(diff_ex(intersection_ex(guarded, near), offset_ex(native, scale_(0.002))).empty());
    CHECK(diff_ex(intersection_ex(native, near), offset_ex(guarded, scale_(0.002))).empty());
    CHECK(diff_ex(intersection_ex(guarded, far), offset_ex(expanded, scale_(0.002))).empty());
    CHECK(diff_ex(intersection_ex(expanded, far), offset_ex(guarded, scale_(0.002))).empty());
    CHECK_FALSE(diff_ex(intersection_ex(expanded, near), offset_ex(native, scale_(0.01))).empty());
    CHECK_THAT(region->region().config().hull_line_perimeter_expansion.value, Catch::Matchers::WithinAbs(0.02, 1e-9));
}

TEST_CASE("Extra overhang wall overlap adds inward courses without moving outer walls", "[Perimeters][OverhangOverlap]")
{
    const std::string generator = GENERATE(std::string("classic"), std::string("arachne"));
    const double arc_threshold = GENERATE(-1., 0., 5., 100.);
    double last_arc_length = 0.;
    auto paths_for = [&](double overlap, bool enabled) {
        TriangleMesh model = make_cube(10., 20., 5.);
        // The mixed case has a 10 mm cantilever on one side and a 4 mm
        // cantilever on the other: only the latter should receive extra walls.
        TriangleMesh roof = make_cube(arc_threshold == 5. ? 24. : 30., 20., 2.);
        roof.translate(-10., 0., 5.);
        model.merge(roof);
        Print print;
        init_and_process_print({model}, print, {
            {"wall_generator", generator}, {"overhang_wall_overlap", overlap},
            {"extra_perimeters_on_overhangs", enabled}, {"detect_overhang_wall", true},
            {"arc_overhang_enabled", arc_threshold >= 0.},
            {"arc_overhang_bridges", true}, {"arc_overhang_overhangs", true},
            {"arc_overhang_bridge_distance", std::max(0., arc_threshold)},
            {"arc_overhang_min_overhang_distance", std::max(0., arc_threshold)},
            {"enable_support", false},
            {"wall_loops", 3}, {"layer_height", 0.2}, {"initial_layer_print_height", 0.2}
        });
        double length = 0.;
        last_arc_length = 0.;
        std::vector<Points> outer;
        for (const Layer *layer : print.objects().front()->layers())
            for (const LayerRegion *region : layer->regions()) {
                const auto entities = region->perimeters.flatten();
                for (const ExtrusionEntity *entity : entities.entities) {
                    length += entity->length();
                    if (entity->role() == erExternalPerimeter || entity->inset_idx == 0)
                        for (const Polyline &line : entity->as_polylines())
                            outer.push_back(line.points);
                }
                const auto fills = region->fills.flatten();
                for (const ExtrusionEntity *entity : fills.entities)
                    if (entity->role() == erArcBridge || entity->role() == erArcOverhang)
                        last_arc_length += entity->length();
            }
        return std::make_pair(length, outer);
    };
    const auto normal = paths_for(0., true);
    const double normal_arc_length = last_arc_length;
    const auto overlap = paths_for(20., true);
    if (arc_threshold == 0. || arc_threshold == 5.) {
        CHECK(normal_arc_length > 0.);
        CHECK(last_arc_length > 0.);
    }
    REQUIRE_FALSE(normal.second.empty());
    if (arc_threshold == 0.)
        CHECK_THAT(overlap.first, Catch::Matchers::WithinAbs(normal.first, 1e-6));
    else
        CHECK(overlap.first > normal.first);
    CHECK(overlap.second == normal.second);
    const auto disabled = paths_for(0., false);
    const auto disabled_overlap = paths_for(20., false);
    CHECK_THAT(disabled_overlap.first, Catch::Matchers::WithinAbs(disabled.first, 1e-6));
    CHECK(disabled_overlap.second == disabled.second);
}

namespace {

// The layer at this Z is the last one of the base, so its top surface is the ledge.
const double ledge_z = 5.0;

// The first layer, at initial_layer_print_height.
const double first_layer_z = 0.2;

// TestMesh::step scaled 3x in X/Y: a 60x60x5 base carrying a 54x54 column up to z=10, leaving a 3mm
// top ledge around a feature that keeps rising. That is the geometry both only_one_wall_top and the
// top surface expansion act on. The ledge has to stay wider than the wall band plus two top-infill
// lines, or the expansion discards it as a sliver and the tests below assert nothing.
TriangleMesh step_with_ledge()
{
    TriangleMesh m = Slic3r::Test::mesh(TestMesh::step);
    m.scale(Vec3f(3.f, 3.f, 1.f));
    return m;
}

// A broad 40x40 floor becomes four narrow walls above Z=5, modeling the
// solid-floor-to-cavity transition found in storage boxes and trays.
TriangleMesh storage_box_transition()
{
    constexpr double size = 40.;
    constexpr double floor_height = 5.;
    constexpr double wall_height = 10.;
    constexpr double wall_width = 3.;
    TriangleMesh model = make_cube(size, size, floor_height);
    TriangleMesh wall = make_cube(wall_width, size, wall_height);
    wall.translate(0., 0., floor_height);
    model.merge(wall);
    wall = make_cube(wall_width, size, wall_height);
    wall.translate(size - wall_width, 0., floor_height);
    model.merge(wall);
    wall = make_cube(size - 2. * wall_width, wall_width, wall_height);
    wall.translate(wall_width, 0., floor_height);
    model.merge(wall);
    wall = make_cube(size - 2. * wall_width, wall_width, wall_height);
    wall.translate(wall_width, size - wall_width, floor_height);
    model.merge(wall);
    return model;
}

// Every setting the assertions depend on, so none of them rests on a default.
DynamicPrintConfig base_config(const char *wall_generator)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             wall_generator },
        { "layer_height",               0.2 },  // puts a layer boundary exactly on ledge_z
        { "initial_layer_print_height", 0.2 },
        { "wall_loops",                 3 },
        { "sparse_infill_density",      "15%" },
        { "top_shell_layers",           3 },
        { "bottom_shell_layers",        3 },
        { "top_surface_density",        "100%" },
        { "top_surface_expansion",      0.0 },
        { "only_one_wall_top",          false },
        { "only_one_wall_first_layer",  false },
        // Do not let the one-wall threshold discard the 3mm ledge before the feature sees it.
        { "min_width_top_surface",      0.0 },
    });
    return config;
}

double collection_length(const ExtrusionEntityCollection &coll)
{
    double len = 0.;
    for (const ExtrusionEntity *entity : coll.flatten().entities)
        if (! entity->is_collection())
            len += entity->length();
    return len;
}

// Extruded length per layer. Two slices are compared through this rather than through their G-code,
// because the G-code carries a config block that differs whenever any setting differs.
struct SliceLengths {
    std::vector<double> perimeters;
    std::vector<double> fills;
};

SliceLengths slice_lengths(const Print &print)
{
    SliceLengths out;
    for (const Layer *layer : print.objects().front()->layers()) {
        double perimeters = 0., fills = 0.;
        for (const LayerRegion *region : layer->regions()) {
            perimeters += collection_length(region->perimeters);
            fills      += collection_length(region->fills);
        }
        out.perimeters.push_back(perimeters);
        out.fills.push_back(fills);
    }
    return out;
}

double perimeter_length_at(const Print &print, double print_z)
{
    for (const Layer *layer : print.objects().front()->layers())
        if (std::abs(layer->print_z - print_z) < 1e-4) {
            double len = 0.;
            for (const LayerRegion *region : layer->regions())
                len += collection_length(region->perimeters);
            return len;
        }
    return 0.;
}

// Largest per-layer difference between two series; a negative result means they are not comparable.
double max_difference(const std::vector<double> &a, const std::vector<double> &b)
{
    if (a.size() != b.size() || a.empty())
        return -1.;
    double worst = 0.;
    for (size_t i = 0; i < a.size(); ++ i)
        worst = std::max(worst, std::abs(a[i] - b[i]));
    return worst;
}

std::vector<ExtrusionPath> smooth_outer_wall_paths(const Print &print)
{
    std::vector<ExtrusionPath> paths;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            const ExtrusionEntityCollection flat = region->perimeters.flatten();
            for (const ExtrusionEntity *entity : flat.entities) {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                    path != nullptr && path->smooth_outer_wall)
                    paths.emplace_back(*path);
                else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const ExtrusionPath &path : loop->paths)
                        if (path.smooth_outer_wall)
                            paths.emplace_back(path);
            }
        }
    return paths;
}

std::vector<ExtrusionPath> interlocking_wall_paths(const Print &print)
{
    std::vector<ExtrusionPath> paths;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            const ExtrusionEntityCollection flat = region->perimeters.flatten();
            for (const ExtrusionEntity *entity : flat.entities) {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                    path != nullptr && path->nonplanar_interlocking_wall)
                    paths.emplace_back(*path);
                else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const ExtrusionPath &path : loop->paths)
                        if (path.nonplanar_interlocking_wall)
                            paths.emplace_back(path);
            }
        }
    return paths;
}

double perimeter_volume(const Print &print)
{
    double volume = 0.;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            volume += region->perimeters.total_volume();
    return volume;
}

std::vector<int> nominal_perimeter_order(const LayerRegion &region)
{
    std::vector<int> order;
    const ExtrusionEntityCollection flat = region.perimeters.flatten();
    for (const ExtrusionEntity *entity : flat.entities) {
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity);
        if (loop == nullptr || loop->paths.empty())
            continue;
        const bool nominal = std::all_of(loop->paths.begin(), loop->paths.end(),
            [](const ExtrusionPath &path) {
                return std::all_of(path.polyline.points.begin(), path.polyline.points.end(),
                    [](const Point3 &point) { return point.z() == 0; });
            });
        if (nominal)
            order.push_back(loop->inset_idx);
    }
    return order;
}

} // namespace

TEST_CASE("Smooth outer-wall layering subdivides supported loops natively",
          "[Perimeters][SmoothOuterWall]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    const char *wall_sequence = GENERATE("outer wall/inner wall", "inner wall/outer wall");
    const double target_height = GENERATE(0.1, 0.14);
    CAPTURE(wall_generator);
    CAPTURE(wall_sequence);
    CAPTURE(target_height);
    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        {"perimeter_layering", std::string("smooth_outer_wall")},
        {"smooth_outer_wall_layer_height", target_height},
        {"wall_sequence", std::string(wall_sequence)},
    });
    Print print;
    init_and_process_print({make_cube(20., 20., 4.)}, print, config);

    DynamicPrintConfig standard_config = base_config(wall_generator);
    standard_config.set_deserialize_strict({
        {"wall_sequence", std::string(wall_sequence)},
    });
    Print standard_print;
    init_and_process_print({make_cube(20., 20., 4.)}, standard_print,
                           standard_config);

    const std::vector<ExtrusionPath> paths = smooth_outer_wall_paths(print);
    REQUIRE_FALSE(paths.empty());
    CHECK(std::all_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return path.role() == erExternalPerimeter && path.z_contoured &&
            std::abs(path.height - 0.1f) < 1e-4f;
    }));
    CHECK(std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return std::any_of(path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &point) { return point.z() < 0; });
    }));
    CHECK(std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return std::all_of(path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &point) { return point.z() == 0; });
    }));
    // Subdivision changes the wall's Z schedule, not its deposited volume.
    CHECK(perimeter_volume(print) == Catch::Approx(perimeter_volume(standard_print)).epsilon(1e-6));

    // The lower independent course is dependency-ordered first, while the
    // final course remains in the selected nominal wall sequence.
    const Layer *middle = print.objects().front()->get_layer(5);
    REQUIRE(middle != nullptr);
    REQUIRE_FALSE(middle->regions().empty());
    const std::vector<int> nominal_order = nominal_perimeter_order(*middle->regions().front());
    REQUIRE(nominal_order.size() >= 3);
    if (std::string_view(wall_sequence) == "outer wall/inner wall") {
        CHECK(nominal_order[0] == 0);
        CHECK(nominal_order[1] == 1);
        CHECK(nominal_order[2] == 2);
    } else {
        CHECK(nominal_order[0] == 2);
        CHECK(nominal_order[1] == 1);
        CHECK(nominal_order[2] == 0);
    }

    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    REQUIRE_NOTHROW(print.export_gcode(gcode_file.string(), &preview, nullptr));
    CHECK(std::any_of(preview.moves.begin(), preview.moves.end(),
        [](const GCodeProcessorResult::MoveVertex &move) {
            return move.type == EMoveType::Extrude &&
                move.extrusion_role == erSmoothOuterWall;
        }));
}

TEST_CASE("Non-planar interlocking walls remain buried and preserve outer walls",
          "[Perimeters][InterlockingWalls]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);
    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        {"perimeter_layering", std::string("interlocking_walls")},
        {"interlocking_wall_amplitude", 0.08},
        {"interlocking_wall_wavelength", 6.0},
        {"interlocking_wall_resolution", 0.4},
    });
    Print print;
    init_and_process_print({make_cube(20., 20., 4.)}, print, config);

    const std::vector<ExtrusionPath> paths = interlocking_wall_paths(print);
    REQUIRE_FALSE(paths.empty());
    CHECK(std::all_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return path.role() == erPerimeter && path.inset_idx > 0 &&
               path.z_contoured && path.polyline.points.front().z() == 0 &&
               path.polyline.points.back().z() == 0;
    }));
    CHECK(std::all_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return std::all_of(path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &point) {
                return point.z() <= 0 && point.z() >= -scale_(0.08) - SCALED_EPSILON;
            });
    }));
    CHECK(std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return std::any_of(path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &point) { return point.z() < 0; });
    }));

    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    REQUIRE_NOTHROW(print.export_gcode(gcode_file.string(), &preview, nullptr));
    CHECK(std::any_of(preview.moves.begin(), preview.moves.end(),
        [](const GCodeProcessorResult::MoveVertex &move) {
            return move.type == EMoveType::Extrude &&
                move.extrusion_role == erNonplanarInterlockingWall;
        }));
}

TEST_CASE("Wall, infill region and infill layer progress never regress across objects", "[Perimeters][LayerGenerationProgress]")
{
    DynamicPrintConfig config = base_config("classic");
    config.set_deserialize_strict({
        {"perimeter_layering", "standard"}, {"top_surface_z_mode", "disabled"},
        {"internal_solid_infill_pattern", "rectilinear"}, {"gcode_comments", true},
    });
    Model model;
    Print print;
    init_print({make_cube(14., 11., 2.), make_cube(8., 10., 3.)}, print, model, config);
    model.objects[0]->name = "Main";
    model.objects[1]->name = "Canard";
    print.clear();
    print.apply(model, config);
    REQUIRE(print.objects().size() == 2);

    // Other steps (notably slicing itself) can also report 15%. Only measure
    // the three stages here, in actual callback order, independent of TBB scheduling.
    std::vector<int> percentages;
    std::vector<std::string> messages;
    print.set_status_callback([&](const PrintBase::SlicingStatus &s) {
        if (s.text.find("Generating walls") == 0 || s.text.find("Generating infill") == 0) {
            percentages.push_back(s.percent);
            messages.push_back(s.text);
        }
    });
    print.process();
    REQUIRE_FALSE(percentages.empty());
    CHECK(std::is_sorted(percentages.begin(), percentages.end()));
    CHECK(percentages.front() == 15);
    CHECK(std::find(percentages.begin(), percentages.end(), 24) != percentages.end());
    CHECK(std::find(percentages.begin(), percentages.end(), 25) != percentages.end());
    CHECK(percentages.back() == 39);
    for (const auto &message : messages) {
        CAPTURE(message);
        CHECK((message.find("Main") != std::string::npos || message.find("Canard") != std::string::npos));
    }
    // The last worker in each pass must report its actual object-local count,
    // even on a small print that finishes within the progress throttle interval.
    for (const std::string stage : {"Generating walls: layers completed ", "Generating infill: layers completed "}) {
        CAPTURE(stage);
        CHECK(std::any_of(print.objects().begin(), print.objects().end(), [&](const PrintObject *object) {
            const std::string n = std::to_string(object->layer_count());
            const std::string completed = stage + n + "/" + n + " (" + object->model_object()->name + ")";
            return std::find(messages.begin(), messages.end(), completed) != messages.end();
        }));
    }

    // An infill-only re-slice must not count cached walls or region preparation as pending.
    percentages.clear();
    messages.clear();
    config.set_deserialize_strict("internal_solid_infill_pattern", "monotonic");
    print.apply(model, config);
    for (const PrintObject *object : print.objects()) {
        REQUIRE(object->is_step_done(posPerimeters));
        REQUIRE(object->is_step_done(posPrepareInfill));
        REQUIRE_FALSE(object->is_step_done(posInfill));
    }
    print.process();
    print.set_status_silent();
    REQUIRE_FALSE(percentages.empty());
    CHECK(std::is_sorted(percentages.begin(), percentages.end()));
    CHECK(percentages.front() == 35);
    CHECK(percentages.back() == 39);
}

TEST_CASE("Hull-line reinforcement detects a broad storage-box floor transition", "[Perimeters][HullLine]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto transition_perimeters_for = [wall_generator](int extra_perimeters, double expansion) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "hull_line_extra_perimeters", extra_perimeters },
            { "hull_line_perimeter_expansion", expansion },
        });
        Print print;
        init_and_process_print({ storage_box_transition() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return perimeter_length_at(print, ledge_z);
    };

    const double disabled = transition_perimeters_for(0, 0.0);
    const double reinforced = transition_perimeters_for(2, 0.0);
    const double expanded = transition_perimeters_for(0, 0.2);
    REQUIRE(disabled > 0.);
    CHECK(reinforced > disabled + scale_(10.));
    CHECK(std::abs(expanded - disabled) > scale_(0.5));
}

TEST_CASE("Buried deck courses taper only positive overlap while preserving walls and skins",
          "[Perimeters][HullLine][HullLineTaper]")
{
    const char *generator = GENERATE("classic", "arachne");
    CAPTURE(generator);
    DynamicPrintConfig config = base_config(generator);
    CHECK_FALSE(config.opt_bool("hull_line_taper_overlap"));
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "custom"},
        {"hull_line_extra_perimeters", 0}, {"hull_line_perimeter_expansion", 0.},
        {"localized_shrinkage_infill_wall_gap", 0.}, {"buried_top_relief", false},
        {"sparse_infill_density", "100%"}, {"top_shell_layers", 6}, {"bottom_shell_thickness", 0.},
        {"inner_wall_line_width", 0.45}, {"internal_solid_infill_line_width", 0.45},
        {"internal_solid_infill_pattern", "rectilinear"}, {"solid_infill_direction", 0.},
        {"detect_narrow_internal_solid_infill", false}, {"infill_wall_overlap", "25%"},
    });
    REQUIRE(hull_line_taper_available(config));
    Print original, tapered, zero, zero_off;
    Model model;
    init_and_process_print({storage_box_transition()}, original, config);
    config.set_deserialize_strict("hull_line_taper_overlap", "1");
    init_print({storage_box_transition()}, tapered, model, config);
    tapered.process();
    config.set_deserialize_strict("infill_wall_overlap", "0%");
    init_and_process_print({storage_box_transition()}, zero, config);
    config.set_deserialize_strict("hull_line_taper_overlap", "0");
    init_and_process_print({storage_box_transition()}, zero_off, config);
    const auto &before = original.objects().front()->layers();
    const auto &after  = tapered.objects().front()->layers();
    const auto &limit  = zero.objects().front()->layers();
    const auto &none   = zero_off.objects().front()->layers();
    REQUIRE(after.size() == before.size());
    REQUIRE(limit.size() == before.size());
    REQUIRE(none.size() == before.size());
    // Rectilinear's open ends reach 0.45 pitches farther than its U-turns.
    // One row more or less can put the two ends on the same or opposite
    // sides, so a whole-fill bounding box is not a measure of overlap.
    // Compare both the shortest and longest full passes across this box.
    const auto spans = [](const LayerRegion &r) {
        std::array<coord_t, 2> lengths{std::numeric_limits<coord_t>::max(), 0};
        for (const auto &polyline : r.fills.as_polylines())
            for (size_t j = 1; j < polyline.points.size(); ++j) {
                const coord_t length = (polyline.points[j] - polyline.points[j - 1]).cwiseAbs().maxCoeff();
                if (length <= scaled(30.)) continue;
                lengths[0] = std::min(lengths[0], length);
                lengths[1] = std::max(lengths[1], length);
            }
        REQUIRE(lengths[1] > 0);
        return lengths;
    };
    size_t tapered_count = 0;
    for (size_t i = 0; i < before.size(); ++i) {
        const auto &a = *before[i]->get_region(0);
        const auto &b = *after[i]->get_region(0);
        const auto &c = *limit[i]->get_region(0);
        const long depth = std::lround((ledge_z - before[i]->print_z) / 0.2);
        CAPTURE(i, depth);
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        CHECK(c.fills.as_polylines() == none[i]->get_region(0)->fills.as_polylines());
        CHECK(c.perimeters.as_polylines() == none[i]->get_region(0)->perimeters.as_polylines());
        CHECK(c.hull_line_decks.empty());
        CHECK(a.hull_line_decks.empty());
        if (depth < 1 || depth > 3) {
            CHECK(a.fills.as_polylines() == b.fills.as_polylines());
            continue;
        }
        REQUIRE(b.fills.role() == erSolidInfill);
        const auto full = spans(a), reduced = spans(b), baseline = spans(c);
        const double overlap = 0.25 * a.flow(frSolidInfill).scaled_spacing();
        for (size_t j = 0; j < full.size(); ++j) {
            CAPTURE(j, full[j], reduced[j], baseline[j]);
            CHECK(reduced[j] > baseline[j]);
            CHECK_THAT(double(full[j] - baseline[j]), Catch::Matchers::WithinAbs(2. * overlap, scaled(0.002)));
            CHECK_THAT(double(full[j] - reduced[j]), Catch::Matchers::WithinAbs(overlap * (4. - depth) / 3., scaled(0.002)));
        }
        ++tapered_count;
    }
    CHECK(tapered_count == 3);

    // Turning it off must drop the cached transition masks on this same object.
    config.set_deserialize_strict({{"infill_wall_overlap", "25%"}, {"hull_line_taper_overlap", false}});
    tapered.apply(model, config);
    CHECK_FALSE(tapered.objects().front()->is_step_done(posPerimeters));
    tapered.process();
    const auto &restored = tapered.objects().front()->layers();
    REQUIRE(restored.size() == before.size());
    for (size_t i = 0; i < before.size(); ++i) {
        const auto &r = *restored[i]->get_region(0);
        CHECK(r.hull_line_decks.empty());
        CHECK(r.fills.as_polylines() == before[i]->get_region(0)->fills.as_polylines());
    }
}

TEST_CASE("Deck overlap taper respects existing relief and disabled strategies", "[Perimeters][HullLineTaper]")
{
    auto config = base_config("classic");
    config.set_deserialize_strict({{"localized_shrinkage_strategy", "custom"}, {"infill_wall_overlap", "15%"},
                                   {"localized_shrinkage_infill_wall_gap", 0.}, {"buried_top_relief", false}});
    REQUIRE(hull_line_taper_available(config));
    const auto check_unavailable = [&](const char *key, const char *value) {
        CAPTURE(key, value);
        config.set_deserialize_strict(key, value);
        CHECK_FALSE(hull_line_taper_available(config));
    };
    SECTION("No walls") { check_unavailable("wall_loops", "0"); }
    SECTION("No overlap") { check_unavailable("infill_wall_overlap", "0%"); }
    SECTION("Buried slots") { check_unavailable("buried_top_relief", "1"); }
    SECTION("Manual gap") { check_unavailable("localized_shrinkage_infill_wall_gap", "0.05"); }
    SECTION("Presets with gaps, sections or perforations, or mitigation off") {
        check_unavailable("localized_shrinkage_strategy", GENERATE("disabled", "balanced", "strength_preserving",
            "reduced_wall_coupling", "full_wall_decoupling", "sectioned_solid_infill", "perforated_wall_relief"));
    }
}

TEST_CASE("Strength-preserving decks retain the uncut reference geometry despite saved relief settings",
          "[Perimeters][HullLine][LocalizedShrinkage]")
{
    const char *generator = GENERATE("classic", "arachne");
    CAPTURE(generator);
    auto config = base_config(generator);
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "disabled"}, {"top_shell_layers", 6},
        {"infill_wall_overlap", "25%"}, {"hull_line_extra_perimeters", 0},
        {"hull_line_taper_overlap", false}, {"buried_top_relief", false}, {"cosmetic_top_relief", false}
    });
    Print reference, structural;
    init_and_process_print({storage_box_transition()}, reference, config);
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "strength_preserving"}, {"strength_deck_density", false},
        {"strength_solid_direction", false}, {"strength_solid_zones", false},
        {"hull_line_perimeter_expansion", 0.2}, {"localized_shrinkage_infill_wall_gap", 0.3},
        {"localized_shrinkage_section_width", 0.25}, {"localized_shrinkage_perforation_diameter", 0.3},
        {"hull_line_taper_overlap", true}, {"buried_top_relief", GENERATE(true, false)}, {"cosmetic_top_relief", true}
    });
    init_and_process_print({storage_box_transition()}, structural, config);
    const auto &original = reference.objects().front()->layers();
    const auto &current = structural.objects().front()->layers();
    REQUIRE(original.size() == current.size());
    for (size_t i = 0; i < original.size(); ++i) {
        CAPTURE(i);
        const auto &a = *original[i]->get_region(0);
        const auto &b = *current[i]->get_region(0);
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        CHECK(a.fills.as_polylines() == b.fills.as_polylines());
    }
}

TEST_CASE("Structural deck reinforcement ramps up without removing any nominal walls",
          "[Perimeters][HullLine][LocalizedShrinkage]")
{
    auto config = base_config(GENERATE("classic", "arachne"));
    config.set_deserialize_strict({{"localized_shrinkage_strategy", "strength_preserving"},
                                   {"strength_deck_density", false}, {"hull_line_extra_perimeters", 3}});
    Print print;
    init_and_process_print({storage_box_transition()}, print, config);
    double previous = perimeter_length_at(print, ledge_z - 0.6);
    REQUIRE(previous > 0.);
    for (int index = 2; index >= 0; --index) {
        const double length = perimeter_length_at(print, ledge_z - index * 0.2);
        CHECK(length > previous + scale_(100.));
        previous = length;
    }
}

TEST_CASE("Localized shrinkage strategies expose their intended strength tradeoffs",
          "[Perimeters][LocalizedShrinkage]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto lengths_for = [wall_generator](const char *strategy, int walls = 0,
                                        double expansion = 0., double relief = 0.) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            {"localized_shrinkage_strategy", strategy},
            {"hull_line_extra_perimeters", walls},
            {"hull_line_perimeter_expansion", expansion},
            {"localized_shrinkage_infill_wall_gap", relief},
        });
        Print print;
        init_and_process_print({storage_box_transition()}, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return slice_lengths(print);
    };

    const SliceLengths baseline = lengths_for("custom");
    const SliceLengths disabled = lengths_for("disabled", 2, 0.2, 0.2);
    const SliceLengths reinforced = lengths_for("reinforced_walls");
    const SliceLengths compensated = lengths_for("dimensional_compensation");
    const SliceLengths decoupled = lengths_for("reduced_wall_coupling");
    const SliceLengths balanced = lengths_for("balanced");
    const SliceLengths fully_decoupled = lengths_for("full_wall_decoupling");
    const SliceLengths sectioned = lengths_for("sectioned_solid_infill");
    const SliceLengths perforated = lengths_for("perforated_wall_relief");

    // Disabled overrides stale tuning values, while Custom keeps legacy
    // projects governed by their existing individual values.
    CHECK_THAT(max_difference(disabled.perimeters, baseline.perimeters),
               Catch::Matchers::WithinAbs(0., 1.));
    CHECK_THAT(max_difference(disabled.fills, baseline.fills),
               Catch::Matchers::WithinAbs(0., 1.));
    CHECK(max_difference(reinforced.perimeters, baseline.perimeters) > scale_(10.));
    CHECK(max_difference(compensated.perimeters, baseline.perimeters) > scale_(0.5));
    // Relief changes only the solid/wall connection, intentionally trading
    // some local bonding for less contraction transferred into the shell.
    CHECK(max_difference(decoupled.fills, baseline.fills) > scale_(0.1));
    CHECK(max_difference(balanced.perimeters, baseline.perimeters) > scale_(10.));
    CHECK(max_difference(balanced.fills, baseline.fills) > scale_(0.1));
    CHECK(max_difference(fully_decoupled.fills, decoupled.fills) > scale_(0.1));
    // Sectioning changes buried fill geometry without adding or moving walls.
    CHECK_THAT(max_difference(sectioned.perimeters, baseline.perimeters),
               Catch::Matchers::WithinAbs(0., 1.));
    CHECK(max_difference(sectioned.fills, baseline.fills) > 1.0);
    // Perforation changes only the buried fill/wall interface. Periodic
    // material bridges remain between pockets, unlike full decoupling.
    CHECK_THAT(max_difference(perforated.perimeters, baseline.perimeters),
               Catch::Matchers::WithinAbs(0., 1.));
    CHECK(max_difference(perforated.fills, baseline.fills) > 1.0);
    CHECK(max_difference(perforated.fills, fully_decoupled.fills) > 1.0);
}

TEST_CASE("Shrinkage reinforcement keeps the outer bead envelope unchanged",
          "[Perimeters][LocalizedShrinkage][Regression]")
{
    const char *generator = GENERATE("classic", "arachne");
    CAPTURE(generator);
    const auto envelopes = [](const Print &print) {
        std::vector<std::array<double, 4>> result;
        for (const Layer *layer : print.objects().front()->layers()) {
            std::array<double, 4> bounds{1e30, 1e30, -1e30, -1e30};
            const auto add = [&](const ExtrusionPath &path) {
                if (path.role() != erExternalPerimeter)
                    return;
                for (const Point3 &point : path.polyline.points) {
                    const double x = unscale<double>(point.x()), y = unscale<double>(point.y());
                    bounds[0] = std::min(bounds[0], x - path.width / 2.);
                    bounds[1] = std::min(bounds[1], y - path.width / 2.);
                    bounds[2] = std::max(bounds[2], x + path.width / 2.);
                    bounds[3] = std::max(bounds[3], y + path.width / 2.);
                }
            };
            const auto visit = [&](auto &&self, const ExtrusionEntity &entity) -> void {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
                    add(*path);
                else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
                    for (const auto &part : loop->paths) add(part);
                else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity))
                    for (const auto &part : multi->paths) add(part);
                else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                    for (const auto *child : collection->entities) self(self, *child);
            };
            for (const LayerRegion *region : layer->regions())
                visit(visit, region->perimeters);
            REQUIRE(bounds[0] < bounds[2]);
            result.push_back(bounds);
        }
        return result;
    };
    DynamicPrintConfig config = base_config(generator);
    config.set_deserialize_strict({{"localized_shrinkage_strategy", "disabled"},
        {"hull_line_extra_perimeters", 0}, {"hull_line_perimeter_expansion", 0.},
        {"inner_walls_flow_ratio", "110%"}});
    Print baseline;
    init_and_process_print({storage_box_transition()}, baseline, config);
    const auto expected = envelopes(baseline);
    config.set_deserialize_strict("localized_shrinkage_strategy", "reinforced_walls");
    Print reinforced;
    init_and_process_print({storage_box_transition()}, reinforced, config);
    const auto actual = envelopes(reinforced);
    REQUIRE(actual.size() == expected.size());
    CHECK(perimeter_length_at(reinforced, ledge_z) > perimeter_length_at(baseline, ledge_z));
    for (size_t layer = 0; layer < actual.size(); ++layer)
        for (size_t side = 0; side < 4; ++side) {
            CAPTURE(layer, side);
            CHECK_THAT(actual[layer][side], Catch::Matchers::WithinAbs(expected[layer][side], 0.002));
        }
}

TEST_CASE("Localized shrinkage walls carry a dedicated preview marker",
          "[Perimeters][LocalizedShrinkage][Preview]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);
    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "balanced"},
        {"hull_line_extra_perimeters", 1},
        {"hull_line_perimeter_expansion", 0.15},
        {"localized_shrinkage_infill_wall_gap", 0.1},
    });
    Print print;
    init_and_process_print({storage_box_transition()}, print, config);
    REQUIRE_FALSE(print.objects().empty());

    size_t marked_paths = 0;
    std::set<size_t> marked_layers;
    const auto count_marked = [&](const auto &self,
                                  const ExtrusionEntity &entity) -> void {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
            marked_paths += path->shrinkage_compensation;
        else if (const auto *multipath =
                     dynamic_cast<const ExtrusionMultiPath *>(&entity))
            for (const ExtrusionPath &path : multipath->paths)
                marked_paths += path.shrinkage_compensation;
        else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            for (const ExtrusionPath &path : loop->paths)
                marked_paths += path.shrinkage_compensation;
        else if (const auto *collection =
                     dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            for (const ExtrusionEntity *child : collection->entities)
                self(self, *child);
    };
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            const size_t before = marked_paths;
            count_marked(count_marked, region->perimeters);
            if (marked_paths != before)
                marked_layers.insert(layer->id());
        }
    CHECK(marked_paths > 0);
    // Mitigation is a short structural band, not a one-layer stiffness step.
    CHECK(marked_layers.size() >= 3);
}

TEST_CASE("Compensated brick paths retain the brick preview classification",
          "[Perimeters][StaggeredPerimeters][Preview][Regression]")
{
    auto config = base_config(GENERATE("classic", "arachne"));
    config.set_deserialize_strict({{"perimeter_layering", "brick"},
        {"wall_loops", 3}, {"seam_gap", 0.}, {"seam_start_on_inner_wall", false},
        {"enable_arc_fitting", false}, {"gcode_comments", true}});
    Print print;
    init_and_process_print({make_cube(12., 12., 2.)}, print, config);
    double expected = 0.;
    const auto mark = [&](auto &&self, ExtrusionEntity &entity) -> void {
        if (auto *path = dynamic_cast<ExtrusionPath *>(&entity)) {
            if (path->staggered_perimeter) {
                expected += unscale<double>(path->length());
                path->shrinkage_compensation = true;
            }
        } else if (auto *loop = dynamic_cast<ExtrusionLoop *>(&entity)) {
            for (auto &path : loop->paths) self(self, path);
        } else if (auto *multi = dynamic_cast<ExtrusionMultiPath *>(&entity)) {
            for (auto &path : multi->paths) self(self, path);
        } else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(&entity)) {
            for (auto *child : collection->entities) self(self, *child);
        }
    };
    for (Layer *layer : print.objects().front()->layers())
        for (LayerRegion *region : layer->regions()) mark(mark, region->perimeters);
    REQUIRE(expected > 0.);
    double actual = 0.;
    bool brick = false;
    GCodeReader reader;
    reader.parse_buffer(gcode(print), [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string comment(line.comment());
        if (comment.find("TYPE:") != std::string::npos)
            brick = comment.find("Brick wall") != std::string::npos;
        if (brick && line.extruding(self)) actual += line.dist_XY(self);
    });
    CHECK_THAT(actual, Catch::Matchers::WithinAbs(expected, 0.05));
}

TEST_CASE("Compensated brick walls finish exposed tops at nominal height", "[Perimeters][LocalizedShrinkage][StaggeredPerimeters][Regression]")
{
    const char *generator = GENERATE("classic", "arachne");
    const bool inner_only = GENERATE(false, true);
    const char *strategy = GENERATE("balanced", "reinforced_walls");
    const char *surface_mode = GENERATE("disabled", "nonplanar_with_z_contouring_fallback");
    auto config = base_config(generator);
    config.set_deserialize_strict({{"localized_shrinkage_strategy", strategy},
        {"top_surface_z_mode", surface_mode},
        {"nonplanar_top_surface", std::string(surface_mode) != "disabled"},
        {"zaa_enabled", std::string(surface_mode) != "disabled"},
        {"perimeter_layering", "brick"}, {"staggered_perimeter_offset", "50%"},
        {"staggered_perimeters_inner_only", inner_only}, {"hull_line_perimeter_expansion", 0.15}});
    Print print;
    TriangleMesh shape = make_cube(40., 40., 5.);
    TriangleMesh boss = make_cube(10., 10., 5.);
    boss.translate(15., 15., 5.);
    shape.merge(boss);
    init_and_process_print({shape}, print, config);
    const auto paths_in = [](const Layer *layer) {
        std::vector<const ExtrusionPath *> paths;
        const auto collect = [&](auto &&self, const ExtrusionEntity &entity) -> void {
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) paths.push_back(path);
            else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
                for (const auto &p : loop->paths) paths.push_back(&p);
            else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity))
                for (const auto &p : multi->paths) paths.push_back(&p);
            else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                for (const auto *child : collection->entities) self(self, *child);
        };
        for (const LayerRegion *region : layer->regions()) collect(collect, region->perimeters);
        return paths;
    };
    size_t compensated = 0, brick = 0, restored = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        for (const ExtrusionPath *path : paths_in(layer)) {
            CAPTURE(generator, inner_only, strategy, surface_mode, layer->print_z, path->inset_idx);
            // This fixture's outer wall is vertical throughout the base, so
            // intermediate raised courses must not repeatedly get entry flow.
            if (layer->print_z > 1.0 && layer->print_z < 4.0 &&
                path->inset_idx == 0 && path->staggered_perimeter)
                CHECK_THAT(path->height, Catch::Matchers::WithinAbs(0.2, 1e-5));
            compensated += path->shrinkage_compensation;
            brick += path->staggered_perimeter;
            if (layer->upper_layer == nullptr) {
                CHECK_FALSE(path->staggered_perimeter);
                for (const Point3 &point : path->polyline.points) CHECK(point.z() == 0);
            }
            if (std::abs(layer->print_z - 5.0) > 1e-5 || path->staggered_perimeter ||
                !layer->lower_layer || path->polyline.points.size() < 2)
                continue;
            const Point3 &sample = path->polyline.points[path->polyline.points.size() / 2];
            for (const ExtrusionPath *lower : paths_in(layer->lower_layer)) {
                if (!lower->staggered_perimeter || lower->inset_idx != path->inset_idx)
                    continue;
                const auto &points = lower->polyline.points;
                if (std::any_of(points.begin(), points.end(), [&](const Point3 &p) {
                        return std::abs(unscale<double>(p.z()) - 0.1) < 1e-5;
                    })) {
                    ++restored;
                    CHECK_THAT(path->height, Catch::Matchers::WithinAbs(0.1, 1e-5));
                    CHECK(sample.z() == 0);
                    break;
                }
            }
        }
    }
    CHECK(compensated > 0);
    CHECK(brick > 0);
    CHECK(restored > 0);
}

TEST_CASE("Brick wall caps remain coplanar under hybrid surface fallback",
          "[Perimeters][LocalizedShrinkage][StaggeredPerimeters][ContourZ][Regression]")
{
    const char *generator = GENERATE("classic", "arachne");
    const bool brick = GENERATE(false, true);
    auto config = base_config(generator);
    config.set_deserialize_strict({{"localized_shrinkage_strategy", "reinforced_walls"},
        {"perimeter_layering", brick ? "brick" : "standard"},
        {"staggered_perimeters_inner_only", true}, {"staggered_perimeter_offset", "50%"},
        {"top_surface_z_mode", "nonplanar_with_z_contouring_fallback"},
        {"nonplanar_top_surface", true}, {"zaa_enabled", true}});
    // A hollow bucket with a rim between nominal Z planes. Integral-height
    // cubes miss the conflict: fallback lowers ordinary paths but skips the
    // already Z-tagged half-height brick return course.
    TriangleMesh bucket = make_cube(16., 16., 1.);
    for (const auto &wall : std::vector<std::array<double, 4>>{
             {0., 0., 16., 3.}, {0., 13., 16., 3.},
             {0., 3., 3., 10.}, {13., 3., 3., 10.}}) {
        TriangleMesh part = make_cube(wall[2], wall[3], 3.956);
        part.translate(wall[0], wall[1], 1.);
        bucket.merge(part);
    }
    Print print;
    init_and_process_print({bucket}, print, config);
    const Layer *top = print.objects().front()->layers().back();
    size_t paths = 0, returns = 0, adjusted = 0;
    const auto check = [&](auto &&self, const ExtrusionEntity &entity) -> void {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
            ++paths;
            returns += path->staggered_transition;
            for (const Point3 &p : path->polyline.points) {
                adjusted += p.z() != 0;
                if (brick) CHECK(p.z() == 0);
            }
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
            for (const auto &path : loop->paths) self(self, path);
        } else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
            for (const auto &path : multi->paths) self(self, path);
        } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
            for (const auto *child : collection->entities) self(self, *child);
        }
    };
    CAPTURE(generator, brick, top->print_z);
    for (const LayerRegion *region : top->regions()) {
        check(check, region->perimeters);
        check(check, region->fills);
    }
    REQUIRE(paths > 0);
    if (brick) CHECK(returns > 0);
    else CHECK(adjusted > 0); // Control: ordinary fallback still follows this mesh.

    // Check the emitted coordinates too: seam handling and Z-state restoration
    // must not reintroduce a lowered skin beside the nominal return course.
    const double cap_z = top->print_z;
    const std::string output = gcode(print);
    double layer_z = 0.;
    size_t cap_moves = 0;
    GCodeReader reader;
    reader.apply_config(config);
    reader.parse_buffer(output, [&](GCodeReader &r, const GCodeReader::GCodeLine &line) {
        if (line.raw().rfind(";Z:", 0) == 0)
            layer_z = std::stod(line.raw().substr(3));
        if (std::abs(layer_z - cap_z) < 1e-5 && line.extruding(r) &&
            (line.has_x() || line.has_y())) {
            ++cap_moves;
            if (brick) CHECK_THAT(line.new_Z(r), Catch::Matchers::WithinAbs(cap_z, 1e-5));
        }
    });
    CHECK(cap_moves > 0);
}

// Overhang walls print at the bridge and overhang speeds, so regions that differ in them can't share their walls.
TEST_CASE("Regions with different overhang wall speeds get walls of their own", "[Perimeters]")
{
    const std::string option = GENERATE(as<std::string>{}, "bridge_speed", "bridge_volumetric_flow", "enable_overhang_speed",
                                        "allow_overhang_speedup", "overhang_0_4_speed", "overhang_2_4_speed",
                                        "slowdown_for_curled_perimeters");
    CAPTURE(option);
    Print print;
    Model model;
    init_print({ cube(20) }, print, model);
    const PrintRegionConfig &config = print.objects().front()->printing_region(0).config();
    PrintRegionConfig changed = config;
    if (option == "bridge_speed")
        for (double &value : changed.bridge_speed.values)
            value += 10.;
    else if (option == "bridge_volumetric_flow")
        for (FloatOrPercent &value : changed.bridge_volumetric_flow.values)
            value.value += 10.;
    else if (option == "enable_overhang_speed")
        for (unsigned char &value : changed.enable_overhang_speed.values)
            value = ! value;
    else if (option == "allow_overhang_speedup")
        for (unsigned char &value : changed.allow_overhang_speedup.values)
            value = ! value;
    else if (option == "overhang_0_4_speed")
        for (FloatOrPercent &value : changed.overhang_0_4_speed.values)
            value.value += 10.;
    else if (option == "overhang_2_4_speed")
        for (FloatOrPercent &value : changed.overhang_2_4_speed.values)
            value.value += 10.;
    else
        for (unsigned char &value : changed.slowdown_for_curled_perimeters.values)
            value = ! value;
    CHECK(Layer::is_perimeter_compatible(print, PrintRegion(config), PrintRegion(config)));
    CHECK_FALSE(Layer::is_perimeter_compatible(print, PrintRegion(config), PrintRegion(changed)));
}

// Regression: with overhang speed off, the overhang speed-up settings change nothing, yet regions that differed only in
// them got walls of their own, and a spiral vase height range with such parts could not be sliced.
TEST_CASE("Regions with overhang speed off share walls whatever their overhang speed-up settings", "[Perimeters]")
{
    const std::string option = GENERATE(as<std::string>{}, "allow_overhang_speedup", "overhang_0_4_speed");
    CAPTURE(option);
    Print print;
    Model model;
    init_print({ cube(20) }, print, model);
    PrintRegionConfig config = print.objects().front()->printing_region(0).config();
    for (unsigned char &value : config.enable_overhang_speed.values)
        value = false;
    PrintRegionConfig changed = config;
    if (option == "allow_overhang_speedup")
        for (unsigned char &value : changed.allow_overhang_speedup.values)
            value = ! value;
    else
        for (FloatOrPercent &value : changed.overhang_0_4_speed.values)
            value.value += 10.;
    CHECK(Layer::is_perimeter_compatible(print, PrintRegion(config), PrintRegion(changed)));
}

// Regression: on a printer with more than one nozzle, whether overhang speed is on was read at the nozzle of the next
// filament, or at the first nozzle for the last filament, since get_extruder_id() takes a zero-based filament id, and
// only for one of the two regions. Regions that differ in their overhang speed-up settings then shared walls although
// the nozzle that prints them has overhang speed on, or kept walls of their own although it has it off.
TEST_CASE("Regions with other overhang speed-up settings share walls only where neither has overhang speed on at the "
          "wall nozzle", "[Perimeters]")
{
    // The one-based nozzle of each filament: each on a nozzle of its own, in order and swapped.
    const std::vector<int> filament_map  = GENERATE(values<std::vector<int>>({ { 1, 2 }, { 2, 1 } }));
    const int              wall_filament = GENERATE(1, 2);
    // Whether each region has overhang speed on at the nozzle that prints the walls.
    const bool             first_on      = GENERATE(false, true);
    const bool             second_on     = GENERATE(false, true);
    const std::string      option        = GENERATE(as<std::string>{}, "allow_overhang_speedup", "overhang_0_4_speed");
    CAPTURE(filament_map, wall_filament, first_on, second_on, option);
    DynamicPrintConfig two_nozzles = multifilament_config(2, {
        { "nozzle_diameter",                "0.4,0.4" },
        { "printer_extruder_id",            "1,2" },
        { "printer_extruder_variant",       "Direct Drive Standard;Direct Drive Standard" },
        { "extruder_printable_height",      "0,0" },
        { "single_extruder_multi_material", 0 },
        { "filament_map_mode",              "Manual" },
        { "enable_prime_tower",             0 },
    });
    two_nozzles.set_key_value("filament_map", new ConfigOptionInts(filament_map));
    size_flush_to_nozzles(two_nozzles);
    Print print;
    Model model;
    init_print({ cube(20) }, print, model, two_nozzles);
    REQUIRE(print.get_filament_maps() == filament_map);

    PrintRegionConfig config = print.objects().front()->printing_region(0).config();
    config.outer_wall_filament_id.value = wall_filament;
    config.inner_wall_filament_id.value = wall_filament;
    // Zero-based, as the per-nozzle values are indexed. At the other nozzle both regions have overhang speed the other
    // way round from the first region at the wall nozzle.
    const size_t wall_nozzle = size_t(filament_map[wall_filament - 1] - 1);
    config.enable_overhang_speed.values              = { !first_on, !first_on };
    config.enable_overhang_speed.values[wall_nozzle] = first_on;
    PrintRegionConfig changed = config;
    changed.enable_overhang_speed.values[wall_nozzle] = second_on;
    if (option == "allow_overhang_speedup")
        for (unsigned char &value : changed.allow_overhang_speedup.values)
            value = ! value;
    else
        for (FloatOrPercent &value : changed.overhang_0_4_speed.values)
            value.value += 10.;
    const bool shared = Layer::is_perimeter_compatible(print, PrintRegion(config), PrintRegion(changed));
    CHECK(shared == (!first_on && !second_on));
}

// Regression: whether overhang speed is on was read only at the nozzle of the outer wall. Where the inner walls print
// with a filament on another nozzle that has it on, regions that differ in their overhang speed-up settings there
// shared walls, and the inner walls of one region printed with the other's settings. With one wall loop it was not read
// there at all, though an extra wall on alternate layers adds an inner one.
TEST_CASE("Regions with other overhang speed-up settings keep walls of their own where overhang speed is on at the "
          "inner wall's nozzle", "[Perimeters]")
{
    // The outer wall's filament; the inner walls print with the other one, on the other nozzle.
    const int         outer_filament = GENERATE(1, 2);
    // With a single wall loop the inner wall's filament prints nothing, so its nozzle does not count, unless an extra
    // wall on alternate layers adds an inner one, which takes sparse infill. Shared walls are generated with the
    // settings of the region with the densest infill, so either region asking for it with some infill counts. With no
    // wall loop the extra wall is the outer one.
    const int         wall_loops       = GENERATE(0, 1, 2);
    const bool        first_alternate  = GENERATE(false, true);
    const bool        second_alternate = GENERATE(false, true);
    // The first region's infill; the second one has some.
    const int         first_infill     = GENERATE(0, 15);
    const std::string option = GENERATE(as<std::string>{}, "allow_overhang_speedup", "overhang_0_4_speed");
    CAPTURE(outer_filament, wall_loops, first_alternate, second_alternate, first_infill, option);
    DynamicPrintConfig two_nozzles = multifilament_config(2, {
        { "nozzle_diameter",                "0.4,0.4" },
        { "printer_extruder_id",            "1,2" },
        { "printer_extruder_variant",       "Direct Drive Standard;Direct Drive Standard" },
        { "extruder_printable_height",      "0,0" },
        { "single_extruder_multi_material", 0 },
        { "filament_map_mode",              "Manual" },
        { "enable_prime_tower",             0 },
    });
    const std::vector<int> filament_map = { 1, 2 };
    two_nozzles.set_key_value("filament_map", new ConfigOptionInts(filament_map));
    size_flush_to_nozzles(two_nozzles);
    Print print;
    Model model;
    init_print({ cube(20) }, print, model, two_nozzles);
    REQUIRE(print.get_filament_maps() == filament_map);

    PrintRegionConfig config = print.objects().front()->printing_region(0).config();
    config.outer_wall_filament_id.value = outer_filament;
    config.inner_wall_filament_id.value = 3 - outer_filament;
    config.wall_loops.value             = wall_loops;
    config.alternate_extra_wall.value   = first_alternate;
    config.sparse_infill_density.value  = first_infill;
    // Zero-based, as the per-nozzle values are indexed; each filament is on its own nozzle. Overhang speed is on only
    // where the inner walls print.
    const size_t outer_nozzle = size_t(outer_filament - 1);
    config.enable_overhang_speed.values               = { true, true };
    config.enable_overhang_speed.values[outer_nozzle] = false;
    PrintRegionConfig changed = config;
    changed.alternate_extra_wall.value  = second_alternate;
    changed.sparse_infill_density.value = 15;
    if (option == "allow_overhang_speedup")
        for (unsigned char &value : changed.allow_overhang_speedup.values)
            value = ! value;
    else
        for (FloatOrPercent &value : changed.overhang_0_4_speed.values)
            value.value += 10.;
    const bool shared = Layer::is_perimeter_compatible(print, PrintRegion(config), PrintRegion(changed));
    const bool first_extra_wall = first_alternate && first_infill > 0;
    const bool inner_walls      = wall_loops > 1 || (wall_loops == 1 && (first_extra_wall || second_alternate));
    CHECK(shared == ! inner_walls);
}

// Slices a 30 x 30 x 4 mm box on two nozzles, a filament on each, with one wall loop, the outer wall on the first
// nozzle and the inner wall on the second, where alone overhang speed is on. Its part and the modifiers over x from 10
// to 20 and from 20 past its side at 30 get the settings in `regions` in turn.
static void slice_three_regions(Print &print, Model &model, const std::vector<DynamicPrintConfig> &regions)
{
    DynamicPrintConfig config = multifilament_config(2, {
        { "nozzle_diameter",                "0.4,0.4" },
        { "printer_extruder_id",            "1,2" },
        { "printer_extruder_variant",       "Direct Drive Standard;Direct Drive Standard" },
        { "extruder_printable_height",      "0,0" },
        { "single_extruder_multi_material", 0 },
        { "filament_map_mode",              "Manual" },
        { "enable_prime_tower",             0 },
        // A process column per nozzle, or every nozzle reads the first overhang speed switch.
        { "print_extruder_id",              "1,2" },
        { "print_extruder_variant",         "Direct Drive Standard;Direct Drive Standard" },
        { "outer_wall_filament_id",         1 },
        { "inner_wall_filament_id",         2 },
        { "wall_loops",                     1 },
        { "enable_overhang_speed",          "0,1" },
        // 20 layers, with every wall loop on the top one too, so that the odd ones have the extra wall.
        { "layer_height",                   0.2 },
        { "initial_layer_print_height",     0.2 },
        { "only_one_wall_top",              0 },
    });
    config.set_key_value("filament_map", new ConfigOptionInts({ 1, 2 }));
    size_flush_to_nozzles(config);
    config.apply(regions[0]);
    init_print({ make_cube(30, 30, 4) }, print, model, config, nullptr, false);
    for (size_t i = 1; i < regions.size(); ++ i) {
        TriangleMesh modifier = make_cube(i == 1 ? 10 : 15, 40, 10);
        modifier.translate(float(10 * i), -5, -2);
        model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER, false)
            ->config.apply(regions[i]);
    }
    print.apply(model, config);
    print.process();
}

// Length of the walls one region holds inside the area of another, shrunk a little, so that the walls of a neighbour
// along their shared side stay out.
static double wall_length_inside(const LayerRegion &walls, const LayerRegion &area)
{
    const ExPolygons inside = offset_ex(to_expolygons(area.slices.surfaces), -scaled<float>(0.05));
    REQUIRE(! inside.empty());
    return total_length(intersection_pl(walls.perimeters.as_polylines(), inside));
}

// How many regions of the layer hold walls: one in each group of regions that share them.
static int wall_groups(const Layer &layer)
{
    int groups = 0;
    for (const LayerRegion *region : layer.regions())
        groups += ! region->perimeters.empty();
    return groups;
}

TEST_CASE("A strength-preserving modifier keeps its wall overlap beside a denser region with relief",
          "[Perimeters][LocalizedShrinkage][Regression]")
{
    const char *generator = GENERATE("classic", "arachne");
    CAPTURE(generator);
    auto config = base_config(generator);
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "full_wall_decoupling"}, {"hull_line_extra_perimeters", 0},
        {"localized_shrinkage_infill_wall_gap", 0.35}, {"sparse_infill_density", "25%"},
        {"infill_wall_overlap", "20%"}, {"top_bottom_infill_wall_overlap", "20%"}
    });
    Print print;
    Model model;
    init_print({storage_box_transition()}, print, model, config, nullptr, false);
    // Split the 40 mm floor down the middle. Both halves narrow into walls
    // at the same Z; a shared wall group would use the denser half's gap.
    TriangleMesh modifier = make_cube(25., 50., 20.);
    modifier.translate(20., -5., -2.);
    DynamicPrintConfig settings;
    settings.set_deserialize_strict({
        {"localized_shrinkage_strategy", "strength_preserving"}, {"sparse_infill_density", "15%"}
    });
    model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER, false)
        ->config.apply(settings);
    print.apply(model, config);
    print.process();

    const Layer *deck = print.objects().front()->get_layer_at_printz(ledge_z, EPSILON);
    REQUIRE(deck != nullptr);
    REQUIRE(deck->regions().size() == 2);
    CHECK(wall_groups(*deck) == 2);
    for (const LayerRegion *region : deck->regions()) {
        const double overlap = area(region->fill_expolygons) - area(region->fill_no_overlap_expolygons);
        if (region->region().config().localized_shrinkage_strategy.value == LocalizedShrinkageStrategy::StrengthPreserving)
            CHECK(overlap > 0.);
        else
            CHECK(overlap < 0.);
    }
}

// Sets the given overhang speed-up setting to the default or, if `other`, to another value at the inner wall's nozzle.
static void set_speedup_setting(DynamicPrintConfig &config, const std::string &option, bool other)
{
    if (option == "allow_overhang_speedup")
        config.set_deserialize_strict({ { "allow_overhang_speedup", other ? "0,1" : "0,0" } });
    else
        config.set_deserialize_strict({ { "overhang_0_4_speed", other ? "0,50" : "0,0" } });
}

// Every order of the three regions over the part and its two modifiers.
static const std::vector<std::vector<int>> region_orders = {
    { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };

// Regression: walls are shared by groups of regions, each region compared with the first of its group. The overhang
// speed-up settings count only where they change how a wall prints, so a region could share walls with two that do not
// share them with each other. It then joined the groups of both and got its walls twice, or lost them.
TEST_CASE("A region that can share walls with two regions that cannot share them with each other is walled once",
          "[Perimeters][Regression]")
{
    // Region 0 has an extra wall on alternate layers, which prints at the inner wall's nozzle, and region 1 has another
    // overhang speed-up setting there. Region 2 shares walls with both: it has region 0's overhang speed-up settings,
    // and with region 1 there is no inner wall, while overhang speed is off at the outer wall's nozzle.
    const std::vector<int> regions = GENERATE(from_range(region_orders));
    const std::string      option  = GENERATE(as<std::string>{}, "allow_overhang_speedup", "overhang_0_4_speed");
    // Region 2's infill. The walls of a group are generated in its region with the densest infill, the first on a tie,
    // so with the densest one region 2 holds the walls of its group, which a second group cleared.
    const int shared_infill = GENERATE(15, 20);
    CAPTURE(regions, option, shared_infill);
    const auto region_config = [&option, shared_infill](int region) {
        DynamicPrintConfig config;
        const std::string infill = std::to_string(region == 2 ? shared_infill : 15);
        config.set_deserialize_strict({ { "alternate_extra_wall",  region == 0 },
                                        { "sparse_infill_density", infill } });
        set_speedup_setting(config, option, region == 1);
        return config;
    };
    Print print;
    Model model;
    std::vector<DynamicPrintConfig> configs;
    for (int region : regions)
        configs.push_back(region_config(region));
    slice_three_regions(print, model, configs);

    // Each group keeps its walls in one of its regions, so the area of each region has the walls of exactly one.
    // Region 2 shares them with one of the others.
    for (const Layer *layer : print.objects().front()->layers()) {
        REQUIRE(layer->regions().size() == 3);
        CAPTURE(layer->print_z);
        CHECK(wall_groups(*layer) == 2);
        for (size_t i = 0; i < layer->regions().size(); ++ i) {
            int walled_by = 0;
            for (const LayerRegion *other : layer->regions())
                walled_by += wall_length_inside(*other, *layer->regions()[i]) > scaled<double>(1.);
            CAPTURE(layer->print_z, i);
            CHECK(walled_by == 1);
        }
    }
}

// Regression: a region joined a wall group if it could share walls with the first region of the group, though maybe
// not with another one. Shared walls are generated with the settings of the region with the densest infill, so a region
// lost its extra wall on alternate layers to a denser one with another overhang speed-up setting at the inner wall's
// nozzle.
TEST_CASE("A region joins a wall group only if it can share walls with each region of the group",
          "[Perimeters][Regression]")
{
    // Region 0 has an extra wall on alternate layers but no infill, which the extra wall needs, so it shares walls with
    // both others. Region 1 has the densest infill, no extra wall and another overhang speed-up setting at the inner
    // wall's nozzle. Region 2 has an extra wall and infill, so it cannot share walls with region 1.
    const std::vector<int> regions = GENERATE(from_range(region_orders));
    const std::string      option  = GENERATE(as<std::string>{}, "allow_overhang_speedup", "overhang_0_4_speed");
    CAPTURE(regions, option);
    const auto region_config = [&option](int region) {
        DynamicPrintConfig config;
        config.set_deserialize_strict({ { "alternate_extra_wall",  region != 1 },
                                        { "sparse_infill_density", region == 0 ? "0" : region == 1 ? "20" : "15" } });
        set_speedup_setting(config, option, region == 1);
        return config;
    };
    Print print;
    Model model;
    std::vector<DynamicPrintConfig> configs;
    for (int region : regions)
        configs.push_back(region_config(region));
    slice_three_regions(print, model, configs);

    // Region 2's area has the extra wall on each odd layer: about twice the walls of the even layer below.
    const auto walls_of_region_2 = [&print](size_t layer_id) {
        const Layer &layer  = *print.objects().front()->layers()[layer_id];
        double       length = 0.;
        for (const LayerRegion *area : layer.regions())
            if (area->region().config().sparse_infill_density.value == 15.)
                for (const LayerRegion *walls : layer.regions())
                    length += wall_length_inside(*walls, *area);
        return length;
    };
    const size_t layers = print.objects().front()->layers().size();
    REQUIRE(layers > 2);
    for (size_t layer_id = 1; layer_id < layers; layer_id += 2) {
        CAPTURE(layer_id);
        CHECK(walls_of_region_2(layer_id) > 1.5 * walls_of_region_2(layer_id - 1));
    }
    // Region 0 shares walls with one of the others.
    for (const Layer *layer : print.objects().front()->layers()) {
        CAPTURE(layer->print_z);
        CHECK(wall_groups(*layer) == 2);
    }
}

// The area every layer of the object keeps clear of the walls for gap fill and concentric infill.
static double no_overlap_fill_area(const Print &print)
{
    double sum = 0.;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            sum += area(region->fill_no_overlap_expolygons);
    return sum;
}

TEST_CASE("Generating the walls again leaves the no-overlap fill area of a fresh slice", "[Perimeters][Regression]")
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({ { "wall_loops", 2 }, { "gcode_comments", 1 } });
    Print print;
    Model model;
    init_print({ cube(20) }, print, model, config);
    print.process();

    // Only the walls are generated again.
    config.set_deserialize_strict({ { "wall_loops", 3 } });
    print.apply(model, config);
    print.process();

    Print fresh;
    Model fresh_model;
    init_print({ cube(20) }, fresh, fresh_model, config);
    fresh.process();
    REQUIRE(no_overlap_fill_area(fresh) > 0.);
    CHECK_THAT(no_overlap_fill_area(print), Catch::Matchers::WithinRel(no_overlap_fill_area(fresh), 1e-6));
}

// The expansion only retypes area as top solid infill, so it can do nothing where there is no top
// fill to begin with: zero top shell layers retypes the top surfaces as internal, and a top surface
// density of 0% leaves the top layer with walls only. The last section is the control - the same
// expansion on the same model does change the slice once a top fill exists - without which the two
// equality checks above it would hold for an unrelated reason.
TEST_CASE("Top surface expansion only acts where there is a top fill", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto lengths_for = [wall_generator](int top_shell_layers, const char *top_surface_density, double expansion) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "top_shell_layers",      top_shell_layers },
            { "top_surface_density",   top_surface_density },
            { "top_surface_expansion", expansion },
        });
        Print print;
        init_and_process_print({ step_with_ledge() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return slice_lengths(print);
    };

    SECTION("no top shell layers") {
        const SliceLengths off = lengths_for(0, "100%", 0.0);
        const SliceLengths on  = lengths_for(0, "100%", 2.0);
        REQUIRE(off.perimeters.size() == on.perimeters.size());
        CHECK_THAT(max_difference(off.perimeters, on.perimeters), Catch::Matchers::WithinAbs(0., 1.0));
        CHECK_THAT(max_difference(off.fills,      on.fills),      Catch::Matchers::WithinAbs(0., 1.0));
    }

    SECTION("zero top surface density") {
        const SliceLengths off = lengths_for(3, "0%", 0.0);
        const SliceLengths on  = lengths_for(3, "0%", 2.0);
        REQUIRE(off.perimeters.size() == on.perimeters.size());
        CHECK_THAT(max_difference(off.perimeters, on.perimeters), Catch::Matchers::WithinAbs(0., 1.0));
        CHECK_THAT(max_difference(off.fills,      on.fills),      Catch::Matchers::WithinAbs(0., 1.0));
    }

    SECTION("with a top fill the same expansion does change the slice") {
        const SliceLengths off = lengths_for(3, "100%", 0.0);
        const SliceLengths on  = lengths_for(3, "100%", 2.0);
        REQUIRE(off.fills.size() == on.fills.size());
        CHECK(max_difference(off.fills, on.fills) > scale_(0.5));
    }
}

// With no top shell the top surfaces are retyped as internal, so the top surface density has nothing
// left to control: there is no top fill, and only_one_wall_top - the one route from the density to the
// perimeters - is itself switched off for want of a top surface to act on.
TEST_CASE("Top surface density does not affect a slice without a top shell", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto lengths_for = [wall_generator](const char *top_surface_density) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "top_shell_layers",    0 },
            { "only_one_wall_top",   true },
            { "top_surface_density", top_surface_density },
        });
        Print print;
        init_and_process_print({ step_with_ledge() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return slice_lengths(print);
    };

    const SliceLengths solid = lengths_for("100%");
    const SliceLengths none  = lengths_for("0%");
    REQUIRE(solid.perimeters.size() == none.perimeters.size());
    CHECK_THAT(max_difference(solid.perimeters, none.perimeters), Catch::Matchers::WithinAbs(0., 1.0));
    CHECK_THAT(max_difference(solid.fills,      none.fills),      Catch::Matchers::WithinAbs(0., 1.0));
}

// On the ledge layer the inner walls are given up to the top fill, so that layer loses wall length.
// The handover needs a top fill that reaches the freed space: at a top surface density of 0% there is
// no top fill at all, and without top_surface_expansion the fill never grows over the walls. Either
// way the feature still runs, through the original generation, which keeps the inner walls up to the
// top boundary - putting that layer back between the plain and the one-wall slice.
TEST_CASE("Only one wall on top surfaces drops inner walls only where a top fill replaces them", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto ledge_perimeters_for = [wall_generator](bool only_one_wall_top, const char *top_surface_density, double expansion) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "only_one_wall_top",     only_one_wall_top },
            { "top_surface_density",   top_surface_density },
            { "top_surface_expansion", expansion },
        });
        Print print;
        init_and_process_print({ step_with_ledge() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return perimeter_length_at(print, ledge_z);
    };

    const double plain              = ledge_perimeters_for(false, "100%", 2.0);
    const double one_wall           = ledge_perimeters_for(true,  "100%", 2.0);
    const double one_wall_no_fill   = ledge_perimeters_for(true,  "0%",   2.0);
    const double one_wall_no_expand = ledge_perimeters_for(true,  "100%", 0.0);

    REQUIRE(plain > 0.);
    CHECK(one_wall < plain);
    // Both fall back to the original generation, which cuts the walls back to the top boundary but not past it.
    CHECK(one_wall_no_fill > one_wall);
    CHECK(one_wall_no_fill < plain);
    CHECK(one_wall_no_expand > one_wall);
    CHECK(one_wall_no_expand < plain);
}

// The bottom counterpart: the first layer is thinned to a single wall only where a bottom shell fills the
// space behind it. With no bottom shell layers the bottom surfaces are retyped as internal, so that wall
// would ring sparse infill on the bed - the option is switched off instead, and the GUI hides it in that
// state so a profile that left it enabled cannot act behind a hidden checkbox.
TEST_CASE("Only one wall on the first layer needs a bottom shell", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto first_layer_perimeters_for = [wall_generator](bool only_one_wall_first_layer, int bottom_shell_layers) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "only_one_wall_first_layer", only_one_wall_first_layer },
            { "bottom_shell_layers",       bottom_shell_layers },
        });
        Print print;
        init_and_process_print({ step_with_ledge() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return perimeter_length_at(print, first_layer_z);
    };

    const double plain             = first_layer_perimeters_for(false, 3);
    const double one_wall          = first_layer_perimeters_for(true,  3);
    // Both at zero bottom shell layers, so everything else that setting changes cancels out between them.
    const double plain_no_shell    = first_layer_perimeters_for(false, 0);
    const double one_wall_no_shell = first_layer_perimeters_for(true,  0);

    REQUIRE(plain > 0.);
    CHECK(one_wall < plain);
    // No bottom shell: the option is inert, down to the same walls an unchecked box gives.
    CHECK_THAT(one_wall_no_shell, Catch::Matchers::WithinAbs(plain_no_shell, 1.0));
}

namespace {

// A 40x40x5 base with a 10x10x10 post in each corner. The inner walls of the base's top layer run along the
// ledge between two posts, so every vertex of a loop sits inside the posts, which keep rising, while the side
// between two posts runs over the top surface.
Print &base_with_corner_posts(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "base_with_corner_posts.stl";
    object->add_volume(make_cube(40., 40., 5.), ModelVolumeType::MODEL_PART, false);
    for (const double x : { 0., 30. })
        for (const double y : { 0., 30. }) {
            TriangleMesh post = make_cube(10., 10., 10.);
            post.translate(float(x), float(y), 0.f);
            object->add_volume(std::move(post), ModelVolumeType::MODEL_PART, false);
        }
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

const Layer *layer_at(const Print &print, double print_z)
{
    for (const Layer *layer : print.objects().front()->layers())
        if (std::abs(layer->print_z - print_z) < 1e-4)
            return layer;
    return nullptr;
}

// Length of the top surface fill on a layer.
double top_fill_length(const Layer &layer)
{
    double len = 0.;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->fills.flatten().entities)
            if (is_top_surface(entity->role()))
                len += entity->length();
    return unscale<double>(len);
}

// Length of the inner-wall centerline lying inside the top surface fill on a layer.
double inner_wall_over_top_fill(const Layer &layer)
{
    double over = 0.;
    for (const LayerRegion *region : layer.regions()) {
        Polygons top_fill;
        for (const ExtrusionEntity *entity : region->fills.flatten().entities)
            if (is_top_surface(entity->role()))
                append(top_fill, entity->polygons_covered_by_width());
        if (top_fill.empty())
            continue;
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
            if (is_internal_perimeter(entity->role()))
                over += total_length(intersection_pl(entity->as_polylines(), top_fill));
    }
    return unscale<double>(over);
}

// Length of the inner walls on a layer.
double inner_wall_length(const Layer &layer)
{
    double len = 0.;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
            if (is_internal_perimeter(entity->role()))
                len += entity->length();
    return unscale<double>(len);
}

// Length of the inner-wall centerline inside the given area on a layer.
double inner_wall_length_inside(const Layer &layer, const ExPolygons &area)
{
    double len = 0.;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
            if (is_internal_perimeter(entity->role()))
                len += total_length(intersection_pl(entity->as_polylines(), area));
    return unscale<double>(len);
}

// One object made of the given parts, sliced.
Print &object_of_parts(Print &print, Model &model, const DynamicPrintConfig &config, std::vector<TriangleMesh> parts)
{
    ModelObject *object = model.add_object();
    object->name = "parts.stl";
    for (TriangleMesh &part : parts)
        object->add_volume(std::move(part), ModelVolumeType::MODEL_PART, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

// A 40x20x5 block carrying a 40x40 plate, which overhangs the block by a 20mm shelf on one side. The first
// layer of the plate has a bottom surface over the shelf and none over the block.
Print &block_with_shelf(Print &print, Model &model, const DynamicPrintConfig &config, double plate_height = 3.)
{
    TriangleMesh plate = make_cube(40., 40., plate_height);
    plate.translate(0.f, 0.f, 5.f);
    return object_of_parts(print, model, config, { make_cube(40., 20., 5.), std::move(plate) });
}

// A 40x40x3 plate on a 10x10x5 post under its middle. The first layer of the plate is a bridge around the post.
Print &plate_on_post(Print &print, Model &model, const DynamicPrintConfig &config)
{
    TriangleMesh post = make_cube(10., 10., 5.);
    post.translate(15.f, 15.f, 0.f);
    TriangleMesh plate = make_cube(40., 40., 3.);
    plate.translate(0.f, 0.f, 5.f);
    return object_of_parts(print, model, config, { std::move(post), std::move(plate) });
}

// The first layer of the plate.
const double shelf_z = 5.2;

// A frustum from radius 20 down to 10 over a height of 10, upside down: it widens at 45 degrees.
TriangleMesh widening_frustum()
{
    TriangleMesh mesh(its_make_frustum(20., 10.));
    mesh.mirror_z();
    return mesh;
}

// Length of the bridge infill inside the given area on a layer.
double bridge_fill_inside(const Layer &layer, const ExPolygons &area)
{
    double len = 0.;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->fills.flatten().entities)
            if (is_bridge(entity->role()))
                len += total_length(intersection_pl(entity->as_polylines(), area));
    return unscale<double>(len);
}

// The bottom surface of a layer, less 1mm along the layer below, where the walls running on over it may reach.
ExPolygons bottom_surface_core(const Layer &layer)
{
    return diff_ex(layer.lslices, offset(layer.lower_layer->lslices, scaled<float>(1.)));
}

// Length of the inner walls, overhanging ones included, inside the given area on a layer.
double inner_walls_inside(const Layer &layer, const ExPolygons &area)
{
    double len = 0.;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
            if (is_inner_wall(*entity))
                len += total_length(intersection_pl(entity->as_polylines(), area));
    return unscale<double>(len);
}

} // namespace

// The plate's inner walls over the shelf go, cut there by Arachne and dropped whole by classic, and the bottom
// fill takes their place. The block below and the plate's layers above have no bottom surface, so they keep their
// walls, and the first layer is left to only_one_wall_first_layer.
TEST_CASE("Only one wall on bottom surfaces drops the inner walls over a bottom surface", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    struct Result {
        double       inner_walls_over_shelf;
        SliceLengths lengths;
    };
    auto slice = [wall_generator](bool only_one_wall_bottom) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({ { "only_one_wall_bottom", only_one_wall_bottom } });
        Print print;
        Model model;
        block_with_shelf(print, model, config);
        const Layer *shelf = layer_at(print, shelf_z);
        REQUIRE(shelf != nullptr);
        REQUIRE(shelf->lower_layer != nullptr);
        return Result{ inner_walls_inside(*shelf, bottom_surface_core(*shelf)), slice_lengths(print) };
    };
    const Result plain    = slice(false);
    const Result one_wall = slice(true);

    // 3 walls: the 2 inner ones run along 3 sides of the shelf.
    REQUIRE(plain.inner_walls_over_shelf > 100.);
    CHECK_THAT(one_wall.inner_walls_over_shelf, Catch::Matchers::WithinAbs(0., 0.1));

    // Layers at initial_layer_print_height + k * layer_height.
    const size_t shelf_layer = size_t(std::lround((shelf_z - first_layer_z) / 0.2));
    REQUIRE(plain.lengths.fills.size() == one_wall.lengths.fills.size());
    REQUIRE(shelf_layer + 1 < plain.lengths.fills.size());
    CHECK(one_wall.lengths.fills[shelf_layer] > plain.lengths.fills[shelf_layer]);
    for (size_t i = 0; i < plain.lengths.perimeters.size(); ++ i)
        if (i != shelf_layer) {
            CAPTURE(i);
            CHECK_THAT(one_wall.lengths.perimeters[i], Catch::Matchers::WithinAbs(plain.lengths.perimeters[i], 1.0));
        }
}

// Zero bottom shell layers retype the bottom surfaces as internal, so the option has nothing to act on.
TEST_CASE("Only one wall on bottom surfaces needs a bottom shell", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto shelf_perimeters_for = [wall_generator](bool only_one_wall_bottom) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "only_one_wall_bottom", only_one_wall_bottom },
            { "bottom_shell_layers",  0 },
        });
        Print print;
        Model model;
        block_with_shelf(print, model, config);
        return perimeter_length_at(print, shelf_z);
    };

    const double plain = shelf_perimeters_for(false);
    REQUIRE(plain > 0.);
    CHECK_THAT(shelf_perimeters_for(true), Catch::Matchers::WithinAbs(plain, 1.0));
}

// Each layer of an overhanging slope has a bottom surface, a strip as wide as the slope steps out per layer: 0.2mm
// for a 45 degree slope at 0.2mm layers, narrower than the one wall threshold, so the slope keeps its walls.
TEST_CASE("Only one wall on bottom surfaces leaves the walls of an overhanging slope", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto lengths_for = [wall_generator](bool only_one_wall_bottom) {
        DynamicPrintConfig config = base_config(wall_generator);
        config.set_deserialize_strict({
            { "only_one_wall_bottom",  only_one_wall_bottom },
            { "min_width_top_surface", "300%" },
        });
        Print print;
        init_and_process_print({ widening_frustum() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return slice_lengths(print);
    };

    const SliceLengths plain    = lengths_for(false);
    const SliceLengths one_wall = lengths_for(true);
    REQUIRE(plain.perimeters.size() == one_wall.perimeters.size());
    CHECK_THAT(max_difference(plain.perimeters, one_wall.perimeters), Catch::Matchers::WithinAbs(0., 1.0));
}

namespace {

// A 30x20x2 roof bridging from a 10x20x5 block to a wall `wall` wide at the other end.
Print &roof_on_block_and_wall(Print &print, Model &model, const DynamicPrintConfig &config, double wall)
{
    TriangleMesh support = make_cube(wall, 20., 5.);
    support.translate(float(30. - wall), 0.f, 0.f);
    TriangleMesh roof = make_cube(30., 20., 2.);
    roof.translate(0.f, 0.f, 5.f);
    return object_of_parts(print, model, config, { make_cube(10., 20., 5.), std::move(support), std::move(roof) });
}

// Area of `area` on a layer, less a hairline along its edge, that no extrusion covers, in mm^2.
double uncovered_area(const Layer &layer, const ExPolygons &area)
{
    Polygons covered;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntityCollection *coll : { &region->perimeters, &region->fills, &region->thin_fills })
            for (const ExtrusionEntity *entity : coll->flatten().entities)
                append(covered, entity->polygons_covered_by_width());
    double uncovered = 0.;
    for (const ExPolygon &gap : opening_ex(diff_ex(offset_ex(area, -scaled<float>(0.05)), union_(covered)), scaled<float>(0.05)))
        uncovered += gap.area();
    return uncovered * SCALING_FACTOR * SCALING_FACTOR;
}

} // namespace

// The walls cut over the roof's bridge can reach past it onto the 1.5mm wall carrying it, and the fill has to take all
// they leave: no part of the wall's top is left without an extrusion.
TEST_CASE("Only one wall on bottom surfaces leaves no gap where it cuts the walls", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({ { "only_one_wall_bottom", true } });
    Print print;
    Model model;
    roof_on_block_and_wall(print, model, config, 1.5);
    const Layer *roof = layer_at(print, shelf_z);
    REQUIRE(roof != nullptr);
    REQUIRE(roof->lower_layer != nullptr);
    ExPolygons thin_wall;
    for (const ExPolygon &support : roof->lower_layer->lslices)
        if (support.area() < scaled<double>(2.) * scaled<double>(30.))
            thin_wall.emplace_back(support);
    REQUIRE(thin_wall.size() == 1);
    CHECK_THAT(uncovered_area(*roof, thin_wall), Catch::Matchers::WithinAbs(0., 0.5));
}

// Classic gives the bands of the walls it drops to the fill. On a rotated part, rounding leaves neighbouring bands a hair
// apart, and the fill would print the area on each side of that slit on its own.
TEST_CASE("The fill that takes the place of dropped classic walls is not split by slits", "[Perimeters][Regression]")
{
    const bool top = GENERATE(false, true);
    CAPTURE(top);

    DynamicPrintConfig config = base_config("classic");
    config.set_deserialize_strict({
        { top ? "only_one_wall_top" : "only_one_wall_bottom", true },
        { "top_surface_expansion", 0.4 },
        { "inner_wall_line_width", 0.45 },
    });
    // A block half as wide as the plate, under it or on top of it.
    TriangleMesh block = make_cube(40., 20., 3.);
    TriangleMesh plate = make_cube(40., 40., 3.);
    (top ? block : plate).translate(0.f, 0.f, 3.f);
    block.rotate_z(0.7f);
    plate.rotate_z(0.7f);
    Print print;
    Model model;
    object_of_parts(print, model, config, { std::move(block), std::move(plate) });

    auto outline_length = [](const ExPolygons &area) { return unscale<double>(total_length(to_polygons(area))); };
    size_t fills = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            CAPTURE(layer->print_z);
            const ExPolygons &area = region->fill_expolygons;
            CHECK_THAT(outline_length(area), Catch::Matchers::WithinAbs(outline_length(closing_ex(area, scaled<float>(0.005))), 0.1));
            fills += area.size();
        }
    CHECK(fills > 0);
}

// The bridge around the post has a hole over it, which only an inward expansion fills; the edge of the shelf's bridge
// runs along the block, and only an outward expansion pushes it over the block. Without the expansion neither bridge
// reaches more than its anchor into the part below.
TEST_CASE("Bottom surface expansion grows a bridge over the part below it in the chosen direction", "[Perimeters]")
{
    const std::string direction = GENERATE(as<std::string>{}, "inward_and_outward", "inward", "outward");
    CAPTURE(direction);

    // Bridge infill on the first layer of the plate, more than 3mm inside the part below it.
    auto bridge_over_part_below = [](const Print &print) {
        const Layer *layer = layer_at(print, shelf_z);
        REQUIRE(layer != nullptr);
        REQUIRE(layer->lower_layer != nullptr);
        return bridge_fill_inside(*layer, offset_ex(layer->lower_layer->lslices, -scaled<float>(3.)));
    };
    auto config_for = [&direction](double expansion) {
        DynamicPrintConfig config = base_config("arachne");
        config.set_deserialize_strict({
            { "bottom_surface_expansion",           expansion },
            { "bottom_surface_expansion_direction", direction },
        });
        return config;
    };
    auto over_post = [&](double expansion) {
        Print print;
        Model model;
        plate_on_post(print, model, config_for(expansion));
        return bridge_over_part_below(print);
    };
    auto over_block = [&](double expansion) {
        Print print;
        Model model;
        block_with_shelf(print, model, config_for(expansion));
        return bridge_over_part_below(print);
    };

    CHECK_THAT(over_post(0.), Catch::Matchers::WithinAbs(0., 0.5));
    CHECK_THAT(over_block(0.), Catch::Matchers::WithinAbs(0., 0.5));
    if (direction == "outward")
        CHECK_THAT(over_post(6.), Catch::Matchers::WithinAbs(0., 0.5));
    else
        CHECK(over_post(6.) > 10.);
    if (direction == "inward")
        CHECK_THAT(over_block(6.), Catch::Matchers::WithinAbs(0., 0.5));
    else
        CHECK(over_block(6.) > 10.);
}

// A one-layer plate on a block is a bridge over the shelf and a top surface over the block, with nothing else on that
// layer for the bridge to grow into: the top surface is never claimed.
TEST_CASE("Bottom surface expansion never claims a top surface", "[Perimeters]")
{
    auto fills_for = [](double expansion) {
        DynamicPrintConfig config = base_config("arachne");
        config.set_deserialize_strict({ { "bottom_surface_expansion", expansion } });
        Print print;
        Model model;
        block_with_shelf(print, model, config, 0.2);
        return slice_lengths(print).fills;
    };

    const std::vector<double> plain    = fills_for(0.);
    const std::vector<double> expanded = fills_for(6.);
    REQUIRE_FALSE(plain.empty());
    CHECK_THAT(max_difference(plain, expanded), Catch::Matchers::WithinAbs(0., 1.0));
}

// The bottom surface each layer of a 45 degree slope steps out by is a 0.2mm strip, narrower than two infill lines,
// so the expansion leaves it alone.
TEST_CASE("Bottom surface expansion leaves the steps of an overhanging slope alone", "[Perimeters]")
{
    auto lengths_for = [](double expansion) {
        DynamicPrintConfig config = base_config("arachne");
        config.set_deserialize_strict({ { "bottom_surface_expansion", expansion } });
        Print print;
        init_and_process_print({ widening_frustum() }, print, config);
        REQUIRE_FALSE(print.objects().empty());
        return slice_lengths(print);
    };

    const SliceLengths plain    = lengths_for(0.);
    const SliceLengths expanded = lengths_for(6.);
    REQUIRE(plain.fills.size() == expanded.fills.size());
    CHECK_THAT(max_difference(plain.fills, expanded.fills), Catch::Matchers::WithinAbs(0., 1.0));
    CHECK_THAT(max_difference(plain.perimeters, expanded.perimeters), Catch::Matchers::WithinAbs(0., 1.0));
}

// A wall runs over the top surface wherever any part of it is over that surface, which a per-vertex test does
// not see when the wall crosses the top between two vertices that both sit over the geometry that keeps
// rising. The inner walls of a base between its corner posts are exactly that: the top fill covers them, so
// the perimeter generator has to give them up rather than print the fill over them.
TEST_CASE("Only one wall on top surfaces keeps the top fill off inner walls that cross it between their vertices", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        { "only_one_wall_top",     true },
        { "top_surface_expansion", 2.0 },
    });
    Print print;
    Model model;
    base_with_corner_posts(print, model, config);

    const Layer *ledge = layer_at(print, ledge_z);
    REQUIRE(ledge != nullptr);
    // The ledge layer has a top fill to keep clear, and the layer below still has the inner walls, so the
    // check below is about which walls survive the ledge and not about the shape lacking either.
    REQUIRE(top_fill_length(*ledge) > 0.);
    const Layer *below = layer_at(print, ledge_z - 0.2);
    REQUIRE(below != nullptr);
    REQUIRE(inner_wall_length(*below) > 0.);

    CHECK(inner_wall_over_top_fill(*ledge) < 1.0);
}

// Arachne cuts its inner walls at the top surface instead of dropping them, so the walls under the posts stay. Each
// post sits on two outer sides of the base, each carrying both inner walls of wall_loops 3: 4 x 2 x 2 x 10mm, of
// which the cut at the inner sides of the posts may take some, but not half.
TEST_CASE("Only one wall on top surfaces keeps the Arachne inner walls under the geometry that keeps rising", "[Perimeters]")
{
    DynamicPrintConfig config = base_config("arachne");
    config.set_deserialize_strict({
        { "only_one_wall_top",     true },
        { "top_surface_expansion", 2.0 },
    });
    Print print;
    Model model;
    base_with_corner_posts(print, model, config);

    const Layer *ledge = layer_at(print, ledge_z);
    REQUIRE(ledge != nullptr);
    REQUIRE(ledge->upper_layer != nullptr);
    CHECK(inner_wall_length_inside(*ledge, ledge->upper_layer->lslices) > 0.5 * 4 * 2 * 2 * 10.);
}

// With the precise outer wall off and equal wall spacings, the first inner wall lies exactly on the edge of the band
// next to the outer wall that split_top_surfaces() counts as not top, while the top fill covers it. A ledge along the
// whole outer wall gives that wall no other crossing to be caught by.
TEST_CASE("Only one wall on top surfaces keeps the top fill off the inner wall beside the outer wall", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        { "only_one_wall_top",     true },
        { "top_surface_expansion", 2.0 },
        { "precise_outer_wall",    false },
    });
    Print print;
    init_and_process_print({ step_with_ledge() }, print, config);

    const Layer *ledge = layer_at(print, ledge_z);
    REQUIRE(ledge != nullptr);
    REQUIRE(top_fill_length(*ledge) > 0.);
    CHECK(inner_wall_over_top_fill(*ledge) < 1.0);
}

namespace {

// A 40x20x5 base carrying 1mm tall blocks of the given outlines.
Print &base_with_blocks(Print &print, Model &model, const DynamicPrintConfig &config, const std::vector<BoundingBoxf> &blocks)
{
    std::vector<TriangleMesh> parts{ make_cube(40., 20., 5.) };
    for (const BoundingBoxf &block : blocks) {
        // Sunk 1mm into the base.
        parts.emplace_back(make_cube(block.size().x(), block.size().y(), 2.));
        parts.back().translate(float(block.min.x()), float(block.min.y()), 4.f);
    }
    return object_of_parts(print, model, config, std::move(parts));
}

// Inner walls rerouted round the features on the top surface, the fill on both sides of one 0.25mm apart.
DynamicPrintConfig rerouted_walls_config(const char *wall_generator)
{
    DynamicPrintConfig config = base_config(wall_generator);
    config.set_deserialize_strict({
        { "only_one_wall_top",                true },
        { "min_width_top_surface",            "300%" },
        { "wall_loops",                       2 },
        { "outer_wall_line_width",            0.42 },
        { "inner_wall_line_width",            0.45 },
        { "top_surface_line_width",           0.42 },
        { "internal_solid_infill_line_width", 0.42 },
        { "infill_wall_overlap",              "25%" },
        { "top_bottom_infill_wall_overlap",   "25%" },
    });
    return config;
}

} // namespace

// The threshold takes the gap between two strokes of a letter, narrower than twice 1.35mm, for a part of the letter.
// The strokes are too narrow for inner walls, so the top fill runs on under the letter.
TEST_CASE("Only one wall on top surfaces leaves no inner walls round lettering", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    Print print;
    Model model;
    base_with_blocks(print, model, rerouted_walls_config(wall_generator),
                     { { { 15., 5. }, { 15.8, 15. } }, { { 17.3, 5. }, { 18.1, 15. } }, { { 15., 5. }, { 18.1, 5.8 } } });

    const Layer *top = layer_at(print, ledge_z);
    REQUIRE(top != nullptr);
    REQUIRE(top_fill_length(*top) > 0.);
    REQUIRE(inner_wall_length(*top->lower_layer) > 0.);
    CHECK(inner_wall_length(*top) < 1.0);
}

// Blocks wide enough for inner walls share the ones rerouted round them, which cross the gap between the blocks with
// the top fill on both sides.
TEST_CASE("Only one wall on top surfaces keeps the top fill off an inner wall with fill on both sides", "[Perimeters]")
{
    Print print;
    Model model;
    base_with_blocks(print, model, rerouted_walls_config("classic"),
                     { { { 10., 5. }, { 18., 15. } }, { { 20., 5. }, { 28., 15. } } });

    const Layer *top = layer_at(print, ledge_z);
    REQUIRE(top != nullptr);
    REQUIRE(top_fill_length(*top) > 0.);
    REQUIRE(inner_wall_length(*top) > 0.);
    CHECK(inner_wall_over_top_fill(*top) < 1.0);
}

TEST_CASE("A sparse infill modifier keeps top fill off rerouted inner walls", "[Perimeters][Regression]")
{
    const DynamicPrintConfig config = rerouted_walls_config("classic");
    Print print;
    Model model;
    base_with_blocks(print, model, config,
                     { { { 10., 5. }, { 18., 15. } }, { { 20., 5. }, { 28., 15. } } });
    TriangleMesh modifier = make_cube(20., 20., 6.);
    model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER, false)
        ->config.set_key_value("sparse_infill_density", new ConfigOptionPercent(60.));
    print.apply(model, config);
    print.process();

    const Layer *top = layer_at(print, ledge_z);
    REQUIRE(top != nullptr);
    REQUIRE(std::count_if(top->regions().begin(), top->regions().end(), [](const LayerRegion *region) {
        return !region->fill_expolygons.empty();
    }) > 1);
    REQUIRE(top_fill_length(*top) > 0.);
    REQUIRE(inner_wall_length(*top) > 0.);
    Polygons fill;
    for (const LayerRegion *region : top->regions())
        for (const ExtrusionEntity *entity : region->fills.flatten().entities)
            if (is_top_surface(entity->role()))
                append(fill, entity->polygons_covered_by_width());
    double overlap = 0.;
    for (const LayerRegion *region : top->regions())
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
            if (is_internal_perimeter(entity->role()))
                overlap += total_length(intersection_pl(entity->as_polylines(), fill));
    CHECK(unscale<double>(overlap) < 1.0);
}

// The numbers of the Orca Tolerance Test leave slivers of sparse infill under them that the top surface's gap closing
// covers but its expansion never reaches. They were printed as solid infill inside the top surface, and the concentric
// top fill circled them.
TEST_CASE("Only one wall on top surfaces leaves no other fill inside the top surface", "[Perimeters]")
{
    const double top_surface_expansion = GENERATE(0., 0.2);
    CAPTURE(top_surface_expansion);

    DynamicPrintConfig config = rerouted_walls_config("classic");
    config.set_deserialize_strict({
        { "top_surface_expansion",           top_surface_expansion },
        { "top_shell_layers",                5 },
        { "ensure_vertical_shell_thickness", "ensure_all" },
        { "minimum_sparse_infill_area",      15 },
        { "sparse_infill_line_width",        0.45 },
        { "infill_wall_overlap",             "15%" },
    });
    Model handy_model = Model::read_from_file(std::string(PROFILES_DIR) + "/../handy_models/OrcaToleranceTest.drc");
    REQUIRE(! handy_model.objects.empty());
    Print print;
    Model model;
    object_of_parts(print, model, config, { handy_model.objects.front()->volumes.front()->mesh() });

    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            ExPolygons top, other;
            for (const Surface &surface : region->fill_surfaces.surfaces)
                (surface.surface_type == stTop ? top : other).emplace_back(surface.expolygon);
            CAPTURE(layer->print_z);
            CHECK(area(intersection_ex(top, other)) * sqr(SCALING_FACTOR) < 0.0001);
        }
}

namespace {

// The last layer of the tab, whose top surface shares an island with the tube walls rising past it.
const double tab_top_z = 5.0;

// With the widths below the tube walls are 1.10mm wide once the precise outer wall offset (0.043mm a side) is
// taken off. That is narrower than 3 outer wall spacings (3 x 0.377 = 1.131mm), so an Arachne pass limited to a
// single wall fills it by widening its 2 beads, yet wide enough for the full 2 wall pass to add a middle wall
// (from 1.062mm).
const double narrow_wall = 1.186;

// A 20x30x10 tube with narrow_wall thick walls, and a 20x8x5 tab against its -Y side.
Print &tube_with_tab(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "tube_with_tab.stl";
    object->add_volume(make_cube(20., 30., 10.), ModelVolumeType::MODEL_PART, false);
    // Overlaps the tube wall by 0.5mm so the two parts slice as one island.
    TriangleMesh tab = make_cube(20., 8.5, 5.);
    tab.translate(0.f, -8.f, 0.f);
    object->add_volume(std::move(tab), ModelVolumeType::MODEL_PART, false);
    TriangleMesh bore = make_cube(20. - 2. * narrow_wall, 30. - 2. * narrow_wall, 12.);
    bore.translate(float(narrow_wall), float(narrow_wall), -1.f);
    object->add_volume(std::move(bore), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    return print;
}

// Every width the narrow_wall arithmetic depends on, so none of them rests on a default.
DynamicPrintConfig narrow_wall_config(bool only_one_wall_top, double top_surface_expansion)
{
    DynamicPrintConfig config = base_config("arachne");
    config.set_deserialize_strict({
        { "wall_loops",            2 },
        { "nozzle_diameter",       "0.4" },
        { "line_width",            0.42 },
        { "outer_wall_line_width", 0.42 },
        { "inner_wall_line_width", 0.45 },
        { "min_bead_width",        "85%" },
        { "precise_outer_wall",    true },
        { "wall_sequence",         "inner wall/outer wall" },
        { "only_one_wall_top",     only_one_wall_top },
        { "top_surface_expansion", top_surface_expansion },
    });
    return config;
}

// Inner wall length the layer at print_z extrudes within 3mm of its +Y edge: the tube wall facing away from the tab.
double far_wall_inner_wall_length(const Print &print, double print_z)
{
    for (const Layer *layer : print.objects().front()->layers()) {
        if (std::abs(layer->print_z - print_z) > EPSILON)
            continue;
        BoundingBox band = get_extents(layer->lslices);
        band.min.y()     = band.max.y() - scaled<coord_t>(3.);

        Polylines inner_walls;
        auto      collect = [&inner_walls](const ExtrusionPaths &paths) {
            for (const ExtrusionPath &path : paths)
                if (path.role() == erPerimeter)
                    inner_walls.emplace_back(path.as_polyline());
        };
        for (const LayerRegion *region : layer->regions()) {
            const ExtrusionEntityCollection walls = region->perimeters.flatten();
            for (const ExtrusionEntity *entity : walls.entities) {
                if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(entity))
                    collect(loop->paths);
                else if (const auto *multi_path = dynamic_cast<const ExtrusionMultiPath*>(entity))
                    collect(multi_path->paths);
                else if (const auto *path = dynamic_cast<const ExtrusionPath*>(entity))
                    collect({ *path });
            }
        }
        return unscaled<double>(total_length(intersection_pl(inner_walls, band.polygon())));
    }
    return 0.;
}

} // namespace

// only_one_wall_top first lays out an island with a single Arachne wall and generates the inner walls inside it.
// On a wall narrower than 3 outer wall spacings that single wall pass widens its 2 beads to fill the wall and leaves
// no room for the middle wall, which is only intended over the top surface. The tube walls away from the tab are not
// under the tab's top surface, so on the tab's last layer they keep the inner wall they get with the option off.
TEST_CASE("Only one wall on top surfaces keeps the inner walls of narrow walls away from the top surface", "[Perimeters]")
{
    // 0 re-onions the region beside the top surface, 2 clips the inner walls over it.
    const double top_surface_expansion = GENERATE(0.0, 2.0);
    CAPTURE(top_surface_expansion);

    struct TabTopLayer {
        double perimeters;
        double far_wall_inner_walls;
    };
    auto tab_top_layer_for = [top_surface_expansion](bool only_one_wall_top) {
        Print print;
        Model model;
        tube_with_tab(print, model, narrow_wall_config(only_one_wall_top, top_surface_expansion));
        print.process();
        REQUIRE_FALSE(print.objects().empty());
        return TabTopLayer{ perimeter_length_at(print, tab_top_z), far_wall_inner_wall_length(print, tab_top_z) };
    };

    const TabTopLayer plain    = tab_top_layer_for(false);
    const TabTopLayer one_wall = tab_top_layer_for(true);

    // The option acts on this layer: the inner walls under the tab's top surface are gone.
    REQUIRE(plain.far_wall_inner_walls > 10.);
    CHECK(one_wall.perimeters < plain.perimeters);
    CHECK_THAT(one_wall.far_wall_inner_walls, Catch::Matchers::WithinAbs(plain.far_wall_inner_walls, 1.0));
}

namespace {

// The layer that closes the cavity of box_over_cavity(), the first one printed over air.
const double cavity_ceiling_z = 6.2;

// A cone standing on its tip, flaring by 5mm of radius per mm of height: at a layer height of 0.2 every
// wall of a layer lands a full millimetre outside the one below, entirely off the layer below but right
// alongside the walls printed with it.
TriangleMesh flared_cone()
{
    TriangleMesh cone = make_cone(20., 4.);
    cone.mirror(Z);
    cone.translate(0., 0., 4.);
    return cone;
}

// A 30mm box holding a 20mm cavity from z=2 to z=6, with a 4mm hole punched down through the ceiling
// of that cavity. The layer at cavity_ceiling_z bridges the cavity, and the walls of the hole sit in
// the middle of that bridge, 15mm clear of anything the layer below supports.
Print &box_over_cavity(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "box_over_cavity.stl";
    object->add_volume(make_cube(30., 30., 8.), ModelVolumeType::MODEL_PART, false);
    TriangleMesh cavity = make_cube(20., 20., 4.);
    cavity.translate(5.f, 5.f, 2.f);
    object->add_volume(std::move(cavity), ModelVolumeType::NEGATIVE_VOLUME, false);
    TriangleMesh hole = make_cube(4., 4., 6.);
    hole.translate(13.f, 13.f, 5.f);
    object->add_volume(std::move(hole), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    return print;
}

// Every setting the assertions below depend on, so none of them rests on a default.
DynamicPrintConfig unsupported_walls_config(const char *wall_generator, bool unsupported_wall_last)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             wall_generator },
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
        { "wall_loops",                 3 },
        { "detect_overhang_wall",       true },
        // Outer wall first, so an unsupported loop only ends up last if the feature puts it there.
        { "wall_sequence",              "outer wall/inner wall" },
        { "is_infill_first",            false },
        { "sparse_infill_density",      "15%" },
        { "unsupported_wall_last",      unsupported_wall_last },
        { "gcode_comments",             true },
    });
    return config;
}

// A loop extruded entirely in mid air: every one of its paths is an overhang.
bool unsupported_loop(const ExtrusionEntity *entity)
{
    if (! entity->is_loop())
        return false;
    const ExtrusionPaths &paths = static_cast<const ExtrusionLoop *>(entity)->paths;
    return ! paths.empty() && std::all_of(paths.begin(), paths.end(),
                                          [](const ExtrusionPath &path) { return path.role() == erOverhangPerimeter; });
}

// The loops of every wall island of the print, island by island, in extrusion order.
std::vector<std::vector<const ExtrusionLoop*>> wall_islands(const Print &print)
{
    std::vector<std::vector<const ExtrusionLoop*>> islands;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *island : region->perimeters.entities) {
                std::vector<const ExtrusionLoop*> loops;
                for (const ExtrusionEntity *entity : static_cast<const ExtrusionEntityCollection*>(island)->entities)
                    if (entity->is_loop())
                        loops.push_back(static_cast<const ExtrusionLoop*>(entity));
                islands.push_back(std::move(loops));
            }
    return islands;
}

// Islands where a loop that is anchored is extruded after one that is not.
int islands_with_a_supported_loop_last(const Print &print)
{
    int count = 0;
    for (const std::vector<const ExtrusionLoop*> &loops : wall_islands(print)) {
        bool seen_unsupported = false;
        for (const ExtrusionLoop *loop : loops) {
            if (unsupported_loop(loop))
                seen_unsupported = true;
            else if (seen_unsupported) {
                ++ count;
                break;
            }
        }
    }
    return count;
}

// The unsupported loops of the print, and those of them held back for the infill.
std::vector<const ExtrusionLoop*> unsupported_loops(const Print &print, double print_z = -1.)
{
    std::vector<const ExtrusionLoop*> loops;
    for (const Layer *layer : print.objects().front()->layers()) {
        if (print_z >= 0. && std::abs(layer->print_z - print_z) > EPSILON)
            continue;
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *island : region->perimeters.entities)
                for (const ExtrusionEntity *entity : static_cast<const ExtrusionEntityCollection*>(island)->entities)
                    if (unsupported_loop(entity))
                        loops.push_back(static_cast<const ExtrusionLoop*>(entity));
    }
    return loops;
}

int loops_held_back_for_infill(const std::vector<const ExtrusionLoop*> &loops)
{
    return int(std::count_if(loops.begin(), loops.end(), [](const ExtrusionLoop *loop) { return loop->print_after_infill; }));
}

// The G-code emitted at `print_z`, so the order of one layer can be read on its own.
std::string layer_gcode(const std::string &gcode, double print_z)
{
    std::string out;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&out, print_z](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        if (std::abs(self.z() - print_z) < EPSILON)
            out += line.raw() + "\n";
    });
    return out;
}

} // namespace

// Whatever the wall order asks for, a loop with nothing under it cannot be extruded before the loops it
// leans on. The flared cone gives every layer an outer wall that lands completely off the one below, and
// the outer wall first sequence would otherwise put it down before any of them.
TEST_CASE("Unsupported wall loops are extruded after the walls that anchor them", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto slice_cone = [wall_generator](bool unsupported_wall_last, Print &print) {
        init_and_process_print({ flared_cone() }, print, unsupported_walls_config(wall_generator, unsupported_wall_last));
        REQUIRE_FALSE(print.objects().empty());
    };

    Print on;
    slice_cone(true, on);
    // Without unsupported loops to reorder the rest of the test would pass on an empty print.
    REQUIRE(unsupported_loops(on).size() > 0);
    CHECK(islands_with_a_supported_loop_last(on) == 0);

    SECTION("the held back loops run innermost first") {
        for (const std::vector<const ExtrusionLoop*> &loops : wall_islands(on)) {
            int previous_inset = std::numeric_limits<int>::max();
            for (const ExtrusionLoop *loop : loops)
                if (unsupported_loop(loop)) {
                    CHECK(loop->inset_idx <= previous_inset);
                    previous_inset = loop->inset_idx;
                }
        }
    }

    SECTION("switched off, the configured wall order is left alone") {
        Print off;
        slice_cone(false, off);
        REQUIRE(unsupported_loops(off).size() == unsupported_loops(on).size());
        // Outer wall first puts the unsupported outer wall ahead of the walls behind it.
        CHECK(islands_with_a_supported_loop_last(off) > 0);
    }
}

// A loop the walls cannot reach is a different case: only the bridges of its own layer will ever hold it,
// so it has to wait for them - while a loop that runs alongside a wall keeps its place, because the
// bridges anchor on it instead.
TEST_CASE("A wall loop out of reach of the layer below waits for the infill", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    Print print;
    Model model;
    box_over_cavity(print, model, unsupported_walls_config(wall_generator, true));
    print.process();

    const std::vector<const ExtrusionLoop*> hole_loops = unsupported_loops(print, cavity_ceiling_z);
    REQUIRE(hole_loops.size() > 0);
    CHECK(loops_held_back_for_infill(hole_loops) == int(hole_loops.size()));

    SECTION("a loop alongside a supported wall is not held back") {
        Print cone;
        init_and_process_print({ flared_cone() }, cone, unsupported_walls_config(wall_generator, true));
        const std::vector<const ExtrusionLoop*> loops = unsupported_loops(cone);
        REQUIRE(loops.size() > 0);
        CHECK(loops_held_back_for_infill(loops) == 0);
    }

    SECTION("switched off, no loop is held back") {
        Print off;
        Model off_model;
        box_over_cavity(off, off_model, unsupported_walls_config(wall_generator, false));
        off.process();
        const std::vector<const ExtrusionLoop*> loops = unsupported_loops(off, cavity_ceiling_z);
        REQUIRE(loops.size() == hole_loops.size());
        CHECK(loops_held_back_for_infill(loops) == 0);
    }
}

// The held back loops reach the G-code in a second pass, after the infill of their layer: on the layer
// that closes the cavity the walls of the hole are extruded once the bridge is down, so the layer emits
// perimeters, then infill, then the perimeters that were waiting for it.
TEST_CASE("Loops waiting for the infill are extruded after it", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    auto ceiling_roles = [wall_generator](bool unsupported_wall_last) {
        Print print;
        Model model;
        box_over_cavity(print, model, unsupported_walls_config(wall_generator, unsupported_wall_last));
        const std::string layer = layer_gcode(gcode(print), cavity_ceiling_z);
        REQUIRE_FALSE(layer.empty());
        return role_sequence(layer, { "perimeter", "infill" });
    };

    CHECK(ceiling_roles(true)  == std::vector<std::string>{ "perimeter", "infill", "perimeter" });
    CHECK(ceiling_roles(false) == std::vector<std::string>{ "perimeter", "infill" });
}

TEST_CASE("Infill first reaches the first layer only when enabled for it", "[Perimeters]")
{
    const bool first_layer_infill_first = GENERATE(false, true);
    CAPTURE(first_layer_infill_first);

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
        { "is_infill_first",            true },
        { "first_layer_infill_first",   first_layer_infill_first },
        { "gcode_comments",             true },
    });
    Print print;
    Model model;
    init_print({ cube(20.) }, print, model, config);
    const std::string gc = gcode(print);

    const std::vector<std::string> infill_first = { "infill", "perimeter" };
    const std::vector<std::string> walls_first  = { "perimeter", "infill" };
    CHECK(role_sequence(layer_gcode(gc, 0.2), { "perimeter", "infill" }) == (first_layer_infill_first ? infill_first : walls_first));
    CHECK(role_sequence(layer_gcode(gc, 0.4), { "perimeter", "infill" }) == infill_first);
}

namespace {

// The rib spans z=[0,5] and the slab z=[5,6], so this is the slab's first layer - the only one whose
// support comes from the rib rather than from the slab below it.
const double slab_first_layer_z = 5.2;

// Rib widths either side of what the wall generators can print. At a 0.4mm nozzle the classic generator
// builds nothing thinner than nozzle/3 = 0.133mm and Arachne drops anything below min_feature_size, 25%
// of the nozzle = 0.1mm. 0.08mm is under both thresholds, 0.3mm over both.
const double unprintable_rib = 0.08;
const double printable_rib   = 0.3;

// A 4x5mm anchor tower carrying a 20x5mm slab at z=[5,6], with a rib `rib_width` wide running the whole
// length of the slab beneath its y=0 edge; a `rib_width` of 0 leaves the rib out. Nothing else is under
// that edge, so whether the wall along it is an overhang rests entirely on the rib. Overhang detection
// grows the lower slices by half the nozzle diameter before it asks, which carries either rib past the
// 0.21mm from the slab edge to that wall - the unprintable one only fails to reach it once it is filtered
// out for being unprintable.
Print &slab_over_rib(Print &print, Model &model, double rib_width, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "slab_over_rib.stl";
    object->add_volume(make_cube(4., 5., 6.), ModelVolumeType::MODEL_PART, false);
    if (rib_width > 0.) {
        TriangleMesh rib = make_cube(20., rib_width, 5.);
        rib.translate(4.f, 0.f, 0.f);
        object->add_volume(std::move(rib), ModelVolumeType::MODEL_PART, false);
    }
    TriangleMesh slab = make_cube(20., 5., 1.);
    slab.translate(4.f, 0.f, 5.f);
    object->add_volume(std::move(slab), ModelVolumeType::MODEL_PART, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    return print;
}

// Every setting the assertions below depend on, so none of them rests on a default. The wall line widths
// are pinned because the rib widths above are chosen against the distance from the slab edge to its outer
// wall, and min_feature_size because it is one of the two thresholds under test.
DynamicPrintConfig printable_rib_config(const char *wall_generator, bool detect_thin_wall)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",                wall_generator },
        { "layer_height",                  0.2 },  // puts a layer boundary exactly on the top of the rib
        { "initial_layer_print_height",    0.2 },
        { "nozzle_diameter",               "0.4" },
        { "outer_wall_line_width",         0.42 },
        { "inner_wall_line_width",         0.45 },
        { "wall_loops",                    2 },
        { "detect_overhang_wall",          true },
        { "detect_thin_wall",              detect_thin_wall },
        { "min_feature_size",              "25%" },
        { "raft_layers",                   0 },
        // Anything that adds, drops or reorders walls would move length between the roles being counted.
        { "extra_perimeters_on_overhangs", false },
        { "overhang_reverse",              false },
        { "only_one_wall_top",             false },
        { "only_one_wall_first_layer",     false },
        { "unsupported_wall_last",         false },
        { "sparse_infill_density",         "15%" },
    });
    return config;
}

// Length of every overhang perimeter path on the layer at `print_z`, loops and open extrusions alike.
double overhang_length_at(const Print &print, double print_z)
{
    double len = 0.;
    const auto add_entity = [&len](const ExtrusionEntity *entity, auto &&self) -> void {
        const auto add_paths = [&len](const ExtrusionPaths &paths) {
            for (const ExtrusionPath &path : paths)
                if (path.role() == erOverhangPerimeter)
                    len += path.length();
        };
        if (const auto *coll = dynamic_cast<const ExtrusionEntityCollection*>(entity)) {
            for (const ExtrusionEntity *child : coll->entities)
                self(child, self);
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop*>(entity)) {
            add_paths(loop->paths);
        } else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath*>(entity)) {
            add_paths(multi->paths);
        } else if (const auto *path = dynamic_cast<const ExtrusionPath*>(entity)) {
            if (path->role() == erOverhangPerimeter)
                len += path->length();
        }
    };

    for (const Layer *layer : print.objects().front()->layers()) {
        if (std::abs(layer->print_z - print_z) > EPSILON)
            continue;
        for (const LayerRegion *region : layer->regions())
            add_entity(&region->perimeters, add_entity);
    }
    return len;
}

} // namespace

// A sliver the wall generator prints nothing for holds nothing up, so it cannot be what decides that the
// wall above it is not an overhang. The rib under the slab is the only thing that edge of the slab could
// rest on: below the threshold of the active generator the slab has to come out exactly as it does with
// no rib at all, and the last check is the control - a rib the generator does print anchors that wall,
// without which the first check would hold for want of any sensitivity to the rib.
TEST_CASE("A lower layer sliver too thin to print does not support the wall above it", "[Perimeters]")
{
    const char *wall_generator   = GENERATE("classic", "arachne");
    const bool  detect_thin_wall = GENERATE(true, false);
    CAPTURE(wall_generator, detect_thin_wall);

    auto overhang_for = [wall_generator, detect_thin_wall](double rib_width) {
        Print print;
        Model model;
        slab_over_rib(print, model, rib_width, printable_rib_config(wall_generator, detect_thin_wall));
        print.process();
        REQUIRE_FALSE(print.objects().empty());
        return overhang_length_at(print, slab_first_layer_z);
    };

    const double no_rib      = overhang_for(0.);
    const double unprintable = overhang_for(unprintable_rib);
    const double printable   = overhang_for(printable_rib);

    // Only where the slab meets the tower is it held up from below, so both of its 20mm walls overhang.
    REQUIRE(no_rib > scale_(30.));
    CHECK_THAT(unprintable, Catch::Matchers::WithinAbs(no_rib, scale_(1.)));
    // A rib that does get printed takes the 20mm outer wall running along it out of the overhangs.
    CHECK(printable < no_rib - scale_(15.));
}

namespace {

// Every setting the fuzzy skin assertions below depend on.
DynamicPrintConfig fuzzy_skin_config(const char *wall_generator)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             wall_generator },
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
        // One wall, so every wall point along the long sides belongs to the fuzzed outer wall.
        { "wall_loops",                 1 },
        { "fuzzy_skin",                 "external" },
        { "fuzzy_skin_noise_type",      "classic" },
        { "fuzzy_skin_thickness",       0.3 },
        { "fuzzy_skin_point_distance",  0.8 },
    });
    return config;
}

// How far the wall points over the middle 60% of the layer's length stray across its width, worst side.
// A negative result means there is no layer at `print_z`.
double mid_span_wall_spread(const Print &print, double print_z)
{
    for (const Layer *layer : print.objects().front()->layers()) {
        if (std::abs(layer->print_z - print_z) > 1e-4)
            continue;
        const BoundingBox bbox  = get_extents(layer->lslices);
        const coord_t     x_min = bbox.min.x() + bbox.size().x() / 5;
        const coord_t     x_max = bbox.max.x() - bbox.size().x() / 5;
        Points            points;
        for (const LayerRegion *region : layer->regions())
            region->perimeters.collect_points(points);
        coord_t spread = 0;
        for (const bool south : { true, false }) {
            coord_t lo = bbox.max.y(), hi = bbox.min.y();
            for (const Point &p : points)
                if (p.x() > x_min && p.x() < x_max && (p.y() < bbox.center().y()) == south) {
                    lo = std::min(lo, p.y());
                    hi = std::max(hi, p.y());
                }
            spread = std::max(spread, hi - lo);
        }
        return unscale<double>(spread);
    }
    return -1.;
}

} // namespace

// TestMesh::bridge is a 50x10mm deck from z=5 to z=8 on two 5mm-wide pillars, leaving a 40mm span. The deck's
// first layer (print_z 5.2) crosses the span unsupported; the layers above it rest on the deck.
TEST_CASE("Fuzzy skin leaves the walls of a bridge smooth", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    Print print;
    init_and_process_print({ TestMesh::bridge }, print, fuzzy_skin_config(wall_generator));
    REQUIRE_FALSE(print.objects().empty());

    // Control: one deck layer up the same walls rest on the deck, so they are fuzzed.
    CHECK(mid_span_wall_spread(print, 5.6) > 0.1);
    // Over the unsupported span the walls stay straight.
    const double bridged = mid_span_wall_spread(print, 5.2);
    CHECK(bridged >= 0.);
    CHECK(bridged < 0.001);
}

// One object: a 20x20x3mm block on the bed and a second one floating above it from z=5 to z=8. The layers in
// the gap are empty, so the floating block's first layer (print_z 5.2) has a layer below it with nothing
// printed on it; the layers above rest on the floating block.
TEST_CASE("Fuzzy skin leaves the walls over an empty layer smooth", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    TriangleMesh mesh     = make_cube(20., 20., 3.);
    TriangleMesh floating = make_cube(20., 20., 3.);
    floating.translate(0.f, 0.f, 5.f);
    mesh.merge(floating);

    Print print;
    init_and_process_print({ mesh }, print, fuzzy_skin_config(wall_generator));
    REQUIRE_FALSE(print.objects().empty());

    // Control: one layer up the walls rest on the floating block, so they are fuzzed.
    CHECK(mid_span_wall_spread(print, 5.6) > 0.1);
    // Nothing is printed under the first floating layer, so its walls stay straight.
    const double floating_first_layer = mid_span_wall_spread(print, 5.2);
    CHECK(floating_first_layer >= 0.);
    CHECK(floating_first_layer < 0.001);
}

namespace {

// A 20x20x5mm square tube whose walls are `wall` mm thick, except the far one at `far_wall` mm.
Print &square_tube(Print &print, Model &model, const DynamicPrintConfig &config, double wall, double far_wall)
{
    ModelObject *object = model.add_object();
    object->name = "square_tube.stl";
    object->add_volume(make_cube(20., 20., 5.), ModelVolumeType::MODEL_PART, false);
    TriangleMesh cavity = make_cube(20. - 2. * wall, 20. - wall - far_wall, 5.);
    cavity.translate(float(wall), float(wall), 0.f);
    object->add_volume(std::move(cavity), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

// Every setting the wall thicknesses below are measured against. With these widths the two outer walls of
// a 0.8mm wall touch, a 1mm wall leaves a gap between them for gap fill, and an inner wall needs about 1.5mm.
// Both one wall options are on, so the first and the last layer have a single wall whatever wall_loops asks.
DynamicPrintConfig hole_direction_config(int wall_loops, const char *wall_direction)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             "classic" },
        { "wall_direction",             wall_direction },
        { "wall_loops",                 wall_loops },
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
        { "outer_wall_line_width",      0.42 },
        { "inner_wall_line_width",      0.45 },
        { "detect_thin_wall",           false },
        { "filter_out_gap_fill",        0 },
        { "top_shell_layers",           3 },
        { "bottom_shell_layers",        3 },
        { "only_one_wall_top",          true },
        { "only_one_wall_first_layer",  true },
        { "overhang_reverse",           false },
        { "sparse_infill_density",      "15%" },
    });
    return config;
}

// The outer walls of a layer, contours and holes apart, and how many inner walls and gap fills it has.
struct WallDirections {
    std::vector<bool> contours_ccw;
    std::vector<bool> holes_ccw;
    int               inner_walls = 0;
    size_t            gap_fills   = 0;
};

std::vector<WallDirections> wall_directions(const Print &print)
{
    std::vector<WallDirections> out;
    for (const Layer *layer : print.objects().front()->layers()) {
        WallDirections &walls = out.emplace_back();
        for (const LayerRegion *region : layer->regions()) {
            walls.gap_fills += region->thin_fills.flatten().entities.size();
            for (const ExtrusionEntity *entity : region->perimeters.flatten().entities) {
                if (! entity->is_loop())
                    continue;
                const ExtrusionLoop *loop = static_cast<const ExtrusionLoop*>(entity);
                if (loop->inset_idx > 0)
                    ++ walls.inner_walls;
                else
                    (loop->loop_role() == elrHole ? walls.holes_ccw : walls.contours_ccw).push_back(loop->polygon().is_counter_clockwise());
            }
        }
    }
    return out;
}

} // namespace

// Holes run against the wall direction, so the inside of a hole keeps its direction on the layers where the
// hole opens into the contour. That holds on every layer, the single wall ones included, as soon as anything
// fits beside the outer wall of the hole: infill, an inner wall, or only gap fill. The 1mm tube with a 3mm far
// side is the shape that used to flip, where the far side has an inner wall on most layers and gap fill runs
// around the rest.
TEST_CASE("Holes run against the wall direction", "[Perimeters]")
{
    const auto [wall, far_wall] = GENERATE(std::make_pair(7., 7.), std::make_pair(1., 1.), std::make_pair(1., 3.));
    const int   wall_loops      = GENERATE(1, 2);
    const char *wall_direction  = GENERATE("ccw", "cw");
    CAPTURE(wall, far_wall, wall_loops, wall_direction);

    Print print;
    Model model;
    square_tube(print, model, hole_direction_config(wall_loops, wall_direction), wall, far_wall);
    const std::vector<WallDirections> layers = wall_directions(print);
    // 5mm at 0.2mm layers.
    REQUIRE(layers.size() == 25);
    // Without gap fill between the outer walls the thin tubes would test the case below instead.
    if (wall < 2.)
        REQUIRE(layers[layers.size() / 2].gap_fills > 0);

    const bool ccw = std::string(wall_direction) == "ccw";
    for (size_t i = 0; i < layers.size(); ++ i) {
        CAPTURE(i);
        REQUIRE(layers[i].contours_ccw.size() == 1);
        REQUIRE(layers[i].holes_ccw.size() == 1);
        CHECK(layers[i].contours_ccw.front() == ccw);
        CHECK(layers[i].holes_ccw.front() == ! ccw);
    }
}

// A hole whose outer wall touches the contour's all around, with nothing between them, runs with the contour
// on every layer, so the two walls of a thin tube are laid side by side in the same direction.
TEST_CASE("A hole whose outer wall touches the contour's runs with it", "[Perimeters]")
{
    const int   wall_loops     = GENERATE(1, 2);
    const char *wall_direction = GENERATE("ccw", "cw");
    CAPTURE(wall_loops, wall_direction);

    Print print;
    Model model;
    square_tube(print, model, hole_direction_config(wall_loops, wall_direction), 0.8, 0.8);
    const std::vector<WallDirections> layers = wall_directions(print);
    REQUIRE(layers.size() == 25);
    // Nothing fits between the two outer walls.
    REQUIRE(layers[layers.size() / 2].gap_fills == 0);
    REQUIRE(layers[layers.size() / 2].inner_walls == 0);

    const bool ccw = std::string(wall_direction) == "ccw";
    for (size_t i = 0; i < layers.size(); ++ i) {
        CAPTURE(i);
        REQUIRE(layers[i].contours_ccw.size() == 1);
        REQUIRE(layers[i].holes_ccw.size() == 1);
        CHECK(layers[i].contours_ccw.front() == ccw);
        CHECK(layers[i].holes_ccw.front() == ccw);
    }
}

namespace {

// The outer radius of round_tube().
const double tube_radius = 11.5;

// Every setting the tube walls below are measured against. With 0.5mm walls a 1mm tube wall holds only the two
// outer walls, touching, and every further 0.5mm makes room for one more inner wall.
DynamicPrintConfig tube_config(const char *wall_generator, int wall_loops)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             wall_generator },
        { "wall_loops",                 wall_loops },
        { "wall_sequence",              "inner wall/outer wall" },
        { "wall_direction",             "ccw" },
        { "layer_height",               0.2 },
        { "initial_layer_print_height", 0.2 },
        { "nozzle_diameter",            "0.4" },
        { "outer_wall_line_width",      0.5 },
        { "inner_wall_line_width",      0.5 },
        { "precise_outer_wall",         true },
        { "detect_thin_wall",           false },
        { "only_one_wall_top",          false },
        { "only_one_wall_first_layer",  false },
        { "brim_type",                  "no_brim" },
        { "detect_overhang_wall",       true },
        { "overhang_reverse",           false },
        { "overhang_reverse_threshold", "0%" },
    });
    return config;
}

// A 2mm tall round tube whose wall is `wall` mm thick.
Print &round_tube(Print &print, Model &model, const DynamicPrintConfig &config, double wall)
{
    ModelObject *object = model.add_object();
    object->name = "round_tube.stl";
    object->add_volume(make_cylinder(tube_radius, 2.), ModelVolumeType::MODEL_PART, false);
    object->add_volume(make_cylinder(tube_radius - wall, 2.), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

// The side of the tube wall a wall loop lies on. The centre is the middle of the tube wall, where Arachne lays the
// inner wall both sides share when the tube wall is too narrow for a pair of them.
enum class TubeSide { Contour, Hole, Centre };

struct TubeLoop {
    TubeSide side;
    int      inset;
    bool     ccw;
};

// The wall loops of every layer of round_tube() in extrusion order.
std::vector<std::vector<TubeLoop>> tube_loops(const Print &print, double wall)
{
    const double centre = tube_radius - 0.5 * wall;
    std::vector<std::vector<TubeLoop>> out;
    for (const Layer *layer : print.objects().front()->layers()) {
        const Vec2d axis = get_extents(layer->lslices).center().cast<double>();
        std::vector<TubeLoop> &loops = out.emplace_back();
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->perimeters.flatten().entities) {
                if (! entity->is_loop())
                    continue;
                const ExtrusionLoop *loop    = static_cast<const ExtrusionLoop*>(entity);
                const Polygon        polygon = loop->polygon();
                double               radius  = 0.;
                for (const Point &p : polygon.points)
                    radius += unscaled<double>((p.cast<double>() - axis).norm());
                radius /= double(polygon.points.size());
                const TubeSide side = radius > centre + 0.1 ? TubeSide::Contour : radius < centre - 0.1 ? TubeSide::Hole : TubeSide::Centre;
                loops.push_back({ side, loop->inset_idx, polygon.is_counter_clockwise() });
            }
    }
    return out;
}

// The insets one side of a wall is printed in, given its deepest inset: inside out for Inner/Outer, outside in for
// Outer/Inner, and for Inner/Outer/Inner the third wall onwards inside out, then the outer wall, then the first inner
// wall. Inner/Outer/Inner prints its first layer Inner/Outer, and outside in when there is no third wall.
std::vector<int> wall_sequence_insets(const std::string &wall_sequence, bool first_layer, int deepest)
{
    std::vector<int> insets;
    if (wall_sequence == "inner wall/outer wall" || (wall_sequence == "inner-outer-inner wall" && first_layer)) {
        for (int inset = deepest; inset >= 0; -- inset)
            insets.push_back(inset);
    } else if (wall_sequence == "outer wall/inner wall" || deepest < 2) {
        for (int inset = 0; inset <= deepest; ++ inset)
            insets.push_back(inset);
    } else {
        for (int inset = deepest; inset >= 2; -- inset)
            insets.push_back(inset);
        insets.push_back(0);
        insets.push_back(1);
    }
    return insets;
}

// Whether a wall of round_tube() runs with the contour: all but the walls of the hole, and those too when the hole
// is a thin wall hole, its outer wall touching the contour's with nothing between them.
bool runs_with_contour(const TubeLoop &loop, bool thin_wall_hole)
{
    return loop.side != TubeSide::Hole || thin_wall_hole;
}

// The insets of the walls on one side of a round_tube() layer, the shared centre line included, in extrusion order.
std::vector<int> side_insets(const std::vector<TubeLoop> &loops, TubeSide side)
{
    std::vector<int> insets;
    for (const TubeLoop &loop : loops)
        if (loop.side == side || loop.side == TubeSide::Centre)
            insets.push_back(loop.inset);
    return insets;
}

// The walls of a round_tube() layer in extrusion order, as side and inset: "c0 c1 h0 h1" is the contour's outer wall,
// then its first inner wall, then the same for the hole, and "m" marks the wall in the middle both sides share.
std::string wall_order(const std::vector<TubeLoop> &loops)
{
    std::string out;
    for (const TubeLoop &loop : loops)
        out += std::string(out.empty() ? "" : " ") + (loop.side == TubeSide::Contour ? "c" : loop.side == TubeSide::Hole ? "h" : "m") +
               std::to_string(loop.inset);
    return out;
}

} // namespace

// Each side of a tube wall prints its walls in the order the wall sequence asks for, from two walls a side up to
// four. The inner wall Arachne lays in the middle of a wall too narrow for a pair of them is an inner wall of both
// sides; Classic fills that middle with gap fill instead, so it has one wall less a side there.
TEST_CASE("Each side of a tube wall prints its walls in the wall sequence order", "[Perimeters]")
{
    struct TubeWall {
        double wall;
        int    wall_loops;
        // Walls a side, a shared inner wall included.
        int    arachne_walls;
        int    classic_walls;
    };
    const TubeWall tube = GENERATE(values<TubeWall>({
        { 1.5, 3, 2, 1 }, { 2.0, 2, 2, 2 }, { 2.5, 3, 3, 2 }, { 3.0, 3, 3, 3 }, { 4.0, 4, 4, 4 } }));
    const char       *wall_generator = GENERATE("classic", "arachne");
    const std::string wall_sequence  = GENERATE("inner wall/outer wall", "outer wall/inner wall", "inner-outer-inner wall");
    CAPTURE(tube.wall, tube.wall_loops, wall_generator, wall_sequence);

    DynamicPrintConfig config = tube_config(wall_generator, tube.wall_loops);
    config.set_deserialize_strict("wall_sequence", wall_sequence);
    Print print;
    Model model;
    round_tube(print, model, config, tube.wall);
    const std::vector<std::vector<TubeLoop>> layers = tube_loops(print, tube.wall);
    // 2mm at 0.2mm layers.
    REQUIRE(layers.size() == 10);

    const int walls = std::string(wall_generator) == "arachne" ? tube.arachne_walls : tube.classic_walls;
    for (size_t i = 0; i < layers.size(); ++ i) {
        for (const TubeSide side : { TubeSide::Contour, TubeSide::Hole }) {
            const bool contour_side = side == TubeSide::Contour;
            CAPTURE(i, contour_side);
            const std::vector<int> insets = side_insets(layers[i], side);
            REQUIRE(int(insets.size()) == walls);
            CHECK(insets == wall_sequence_insets(wall_sequence, i == 0, walls - 1));
        }
    }
}

// The outer wall of a thin wall hole touches the contour's with nothing between them. The hole is printed first, so
// the contour leans on it, unless the wall sequence puts the outer walls first.
TEST_CASE("A thin wall hole is printed before the contour unless the outer walls go first", "[Perimeters]")
{
    const char       *wall_generator = GENERATE("classic", "arachne");
    const std::string wall_sequence  = GENERATE("inner wall/outer wall", "outer wall/inner wall", "inner-outer-inner wall");
    CAPTURE(wall_generator, wall_sequence);

    DynamicPrintConfig config = tube_config(wall_generator, 3);
    config.set_deserialize_strict("wall_sequence", wall_sequence);
    Print print;
    Model model;
    round_tube(print, model, config, 1.);
    const std::vector<std::vector<TubeLoop>> layers = tube_loops(print, 1.);
    REQUIRE(layers.size() == 10);

    const TubeSide first = wall_sequence == "outer wall/inner wall" ? TubeSide::Contour : TubeSide::Hole;
    for (size_t i = 0; i < layers.size(); ++ i) {
        CAPTURE(i);
        REQUIRE(layers[i].size() == 2);
        REQUIRE(layers[i][0].side != layers[i][1].side);
        CHECK(layers[i].front().side == first);
    }
}

// A 1.5mm tube wall leaves Inner/Outer/Inner no third wall to sandwich, only the inner wall Arachne lays in the middle
// for both sides, or Classic's gap fill. Past the first layer it prints the hole first, then the contour, then the
// middle.
TEST_CASE("Inner/Outer/Inner prints the hole of a narrow tube wall first and the middle last", "[Perimeters]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    DynamicPrintConfig config = tube_config(wall_generator, 3);
    config.set_deserialize_strict("wall_sequence", "inner-outer-inner wall");
    Print print;
    Model model;
    round_tube(print, model, config, 1.5);
    const std::vector<std::vector<TubeLoop>> layers = tube_loops(print, 1.5);
    REQUIRE(layers.size() == 10);

    // Classic's gap fill is not a wall loop, and goes after the walls.
    const std::string expected = std::string(wall_generator) == "arachne" ? "h0 c0 m1" : "h0 c0";
    for (size_t i = 1; i < layers.size(); ++ i) {
        CAPTURE(i);
        CHECK(wall_order(layers[i]) == expected);
    }
}

namespace {

// Two 12mm radius cylinders 14mm apart, 2mm tall, with a round hole in the middle 1mm short of the waist on either
// side. At the waist the two outer walls touch with nothing between them, so each inner wall turns there and runs back
// along the other outer wall: an inner wall of both the contour and the hole.
Print &pinched_tube(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "pinched_tube.stl";
    for (const float y : { 7.f, -7.f }) {
        TriangleMesh lobe = make_cylinder(12., 2.);
        lobe.translate(0.f, y, 0.f);
        object->add_volume(std::move(lobe), ModelVolumeType::MODEL_PART, false);
    }
    // The waist is sqrt(12^2 - 7^2) = 9.75mm from the centre.
    object->add_volume(make_cylinder(8.75, 2.), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

} // namespace

// The inner walls the contour and the hole share go after both outer walls, and the walls beyond them before, so the
// hole's outer wall is sandwiched like the contour's instead of being printed last.
TEST_CASE("Inner/Outer/Inner prints both outer walls of a pinched wall before the inner walls they share", "[Perimeters]")
{
    DynamicPrintConfig config = tube_config("arachne", 3);
    config.set_deserialize_strict("wall_sequence", "inner-outer-inner wall");
    Print print;
    Model model;
    pinched_tube(print, model, config);
    const auto layers = print.objects().front()->layers();
    // 2mm at 0.2mm layers.
    REQUIRE(layers.size() == 10);

    // The first layer is printed Inner/Outer.
    for (size_t i = 1; i < layers.size(); ++ i) {
        CAPTURE(i);
        // The inset of each wall in extrusion order, and where the two outer walls are.
        std::vector<int> insets;
        int              contour = -1;
        int              hole    = -1;
        for (const LayerRegion *region : layers[i]->regions())
            for (const ExtrusionEntity *entity : region->perimeters.flatten().entities) {
                if (entity->inset_idx == 0 && entity->is_loop())
                    (static_cast<const ExtrusionLoop*>(entity)->loop_role() & elrHole ? hole : contour) = int(insets.size());
                insets.push_back(int(entity->inset_idx));
            }
        REQUIRE(contour >= 0);
        REQUIRE(hole >= 0);
        REQUIRE(std::count(insets.begin(), insets.end(), 1) > 0);
        REQUIRE(std::count(insets.begin(), insets.end(), 2) > 0);
        const int first_outer = std::min(contour, hole);
        const int last_outer  = std::max(contour, hole);
        CHECK(last_outer == first_outer + 1);
        for (int k = 0; k < int(insets.size()); ++ k) {
            CAPTURE(k, insets[k]);
            if (insets[k] >= 2)
                CHECK(k < first_outer);
            else if (insets[k] == 1)
                CHECK(k > last_outer);
        }
    }
}

TEST_CASE("Inner outer inner visits neighboring comb walls without crossing the comb repeatedly",
          "[Perimeters][Travel][Regression]")
{
    constexpr int teeth = 24;
    constexpr double pitch = 4.;
    constexpr double tooth_width = 1.8;
    constexpr double span = (teeth - 1) * pitch;
    TriangleMesh comb = make_cube(span + tooth_width, 0.8, 0.6);
    for (int i = 0; i < teeth; ++i) {
        TriangleMesh tooth = make_cube(tooth_width, 8., 0.6);
        tooth.translate(float(i * pitch), 0., 0.);
        comb.merge(tooth);
    }
    Print print;
    init_and_process_print({comb}, print, {
        {"wall_generator", "arachne"}, {"wall_sequence", "inner-outer-inner wall"},
        {"wall_loops", 3}, {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"outer_wall_line_width", 0.42}, {"inner_wall_line_width", 0.45},
        {"top_shell_layers", 0}, {"bottom_shell_layers", 0}, {"sparse_infill_density", "0%"},
        {"only_one_wall_top", false}, {"only_one_wall_first_layer", false},
        {"automatic_warp_mitigation", false}, {"perimeter_layering", "standard"}
    });
    REQUIRE(print.objects().front()->layers().size() >= 2);
    std::vector<double> centers;
    for (const LayerRegion *region : print.objects().front()->get_layer(1)->regions()) {
        const auto perimeters = region->perimeters.flatten();
        for (const ExtrusionEntity *entity : perimeters.entities) {
            if (entity->inset_idx != 1)
                continue;
            BoundingBox bounds;
            for (const Polyline &line : entity->as_polylines())
                bounds.merge(line.points);
            centers.push_back(unscale_(bounds.center().x()));
        }
    }
    REQUIRE(centers.size() >= teeth);
    double travel_x = 0.;
    for (size_t i = 1; i < centers.size(); ++i)
        travel_x += std::abs(centers[i] - centers[i - 1]);
    // A sweep across the teeth plus one return accommodates the deliberate
    // longest-wall relocation without accepting repeated cross-comb jumps.
    CAPTURE(centers, travel_x);
    CHECK(travel_x <= 2. * span);
}

namespace {

// A 24x24x2mm slab with a round hole of 3mm radius, and a 2mm wide collar around the hole rising to 4mm. On the slab's
// last layer the collar leaves a band around the hole that is not top surface, wide enough for three walls.
Print &collar_slab(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "collar_slab.stl";
    TriangleMesh slab = make_cube(24., 24., 2.);
    slab.translate(-12.f, -12.f, 0.f);
    object->add_volume(std::move(slab), ModelVolumeType::MODEL_PART, false);
    object->add_volume(make_cylinder(5., 4.), ModelVolumeType::MODEL_PART, false);
    object->add_volume(make_cylinder(3., 4.), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

// A 6mm radius cup, 3mm tall, with a 2mm wall and a 1.2mm floor. On the floor's last layer the cup's wall is a band
// beside the floor's top surface, wide enough for three walls inside the cup's outer wall.
Print &floored_cup(Print &print, Model &model, const DynamicPrintConfig &config)
{
    ModelObject *object = model.add_object();
    object->name = "floored_cup.stl";
    object->add_volume(make_cylinder(6., 3.), ModelVolumeType::MODEL_PART, false);
    TriangleMesh inside = make_cylinder(4., 3.);
    inside.translate(0.f, 0.f, 1.2f);
    object->add_volume(std::move(inside), ModelVolumeType::NEGATIVE_VOLUME, false);
    object->add_instance();
    object->ensure_on_bed();

    print.auto_assign_extruders(object);
    print.apply(model, config);
    print.validate();
    print.set_status_silent();
    print.process();
    return print;
}

} // namespace

// With only one wall on top and no top surface expansion, the inner walls of a layer with a top surface are generated in
// the band left beside it, starting from both of its edges. The wall along the top surface is still the third wall from
// the outer wall, so every wall sequence orders it by that depth: Inner/Outer prints it before the first inner wall,
// Outer/Inner after it, and Inner/Outer/Inner before the outer wall, with the first inner wall after it. Checked for a
// hole's outer wall beside a top surface (collar_slab) and for a contour beside one (floored_cup).
TEST_CASE("Walls beside a top surface keep their order by depth with only one wall on top", "[Perimeters]")
{
    const std::string shape         = GENERATE("hole", "contour");
    const std::string wall_sequence = GENERATE("inner wall/outer wall", "outer wall/inner wall", "inner-outer-inner wall");
    CAPTURE(shape, wall_sequence);
    DynamicPrintConfig config = tube_config("arachne", 3);
    config.set_deserialize_strict({
        { "wall_sequence",         wall_sequence },
        { "only_one_wall_top",     true },
        { "top_shell_layers",      3 },
        { "top_surface_density",   "100%" },
        { "top_surface_expansion", 0. },
    });
    Print print;
    Model model;
    if (shape == "hole")
        collar_slab(print, model, config);
    else
        floored_cup(print, model, config);

    // The slab's last layer at 2mm, or the floor's at 1.2mm. The walls around the axis as their mean distance from it, in
    // extrusion order.
    const double print_z = shape == "hole" ? 2. : 1.2;
    const Layer *layer   = nullptr;
    for (const Layer *l : print.objects().front()->layers())
        if (std::abs(l->print_z - print_z) < EPSILON)
            layer = l;
    REQUIRE(layer != nullptr);
    std::vector<double> radii;
    int                 outer = -1;
    for (const LayerRegion *region : layer->regions())
        for (const ExtrusionEntity *entity : region->perimeters.flatten().entities) {
            const Polyline polyline = entity->as_polyline();
            double         radius   = 0.;
            for (const Point &p : polyline.points)
                radius += unscaled<double>(p.cast<double>().norm());
            radius /= double(polyline.points.size());
            if (radius > 8.)
                continue; // the slab's own walls
            if (entity->inset_idx == 0)
                outer = int(radii.size());
            radii.push_back(radius);
        }
    REQUIRE(outer >= 0);
    // With 0.5mm walls the first inner wall is about 0.5mm from the outer wall, the third wall about 1mm. The positions
    // in extrusion order of the first inner walls and of the third walls and beyond.
    std::vector<int> first_inner;
    std::vector<int> third_wall;
    for (int k = 0; k < int(radii.size()); ++ k)
        if (k != outer)
            (std::abs(radii[k] - radii[outer]) > 0.75 ? third_wall : first_inner).push_back(k);
    CAPTURE(radii, outer);
    REQUIRE(! first_inner.empty());
    REQUIRE(! third_wall.empty());
    if (wall_sequence == "inner wall/outer wall") {
        CHECK(third_wall.back() < first_inner.front());
        CHECK(first_inner.back() < outer);
    } else if (wall_sequence == "outer wall/inner wall") {
        CHECK(outer < first_inner.front());
        CHECK(first_inner.back() < third_wall.front());
    } else {
        CHECK(third_wall.back() < outer);
        CHECK(outer < first_inner.front());
    }
}

// The contour's walls run in the wall direction and the hole's against it, except that the walls of a thin wall
// hole run with the contour, as does the inner wall Arachne shares between both sides of a 1.5mm tube wall.
TEST_CASE("Tube walls run in the wall direction and hole walls against it", "[Perimeters]")
{
    const double      wall           = GENERATE(1.0, 1.5, 2.0, 3.0);
    const char       *wall_generator = GENERATE("classic", "arachne");
    const std::string wall_direction = GENERATE("ccw", "cw");
    CAPTURE(wall, wall_generator, wall_direction);

    DynamicPrintConfig config = tube_config(wall_generator, 3);
    config.set_deserialize_strict("wall_direction", wall_direction);
    Print print;
    Model model;
    round_tube(print, model, config, wall);
    const std::vector<std::vector<TubeLoop>> layers = tube_loops(print, wall);
    REQUIRE(layers.size() == 10);

    const bool thin_wall_hole = wall == 1.;
    for (size_t i = 0; i < layers.size(); ++ i) {
        CAPTURE(i);
        REQUIRE(std::any_of(layers[i].begin(), layers[i].end(), [](const TubeLoop &loop) { return loop.side == TubeSide::Contour; }));
        REQUIRE(std::any_of(layers[i].begin(), layers[i].end(), [](const TubeLoop &loop) { return loop.side == TubeSide::Hole; }));
        for (const TubeLoop &loop : layers[i]) {
            CAPTURE(int(loop.side), loop.inset);
            CHECK(loop.ccw == (runs_with_contour(loop, thin_wall_hole) == (wall_direction == "ccw")));
        }
    }
}

// Reverse on even with no threshold reverses every wall of every other layer, or only the inner walls when it is
// restricted to them, and leaves the order of the walls alone.
TEST_CASE("Reverse on even reverses the tube walls of every other layer", "[Perimeters]")
{
    const double wall                  = GENERATE(1.0, 1.5, 3.0);
    const char  *wall_generator        = GENERATE("classic", "arachne");
    const bool   reverse_internal_only = GENERATE(false, true);
    CAPTURE(wall, wall_generator, reverse_internal_only);

    auto slice = [&](bool overhang_reverse) {
        DynamicPrintConfig config = tube_config(wall_generator, 3);
        config.set_deserialize_strict({
            { "overhang_reverse",               overhang_reverse },
            { "overhang_reverse_internal_only", reverse_internal_only },
        });
        Print print;
        Model model;
        round_tube(print, model, config, wall);
        return tube_loops(print, wall);
    };
    const std::vector<std::vector<TubeLoop>> plain    = slice(false);
    const std::vector<std::vector<TubeLoop>> reversed = slice(true);
    REQUIRE(plain.size() == 10);
    REQUIRE(reversed.size() == plain.size());

    for (size_t i = 0; i < plain.size(); ++ i) {
        CAPTURE(i);
        REQUIRE(reversed[i].size() == plain[i].size());
        for (size_t j = 0; j < plain[i].size(); ++ j) {
            CAPTURE(j);
            CHECK(reversed[i][j].side == plain[i][j].side);
            CHECK(reversed[i][j].inset == plain[i][j].inset);
            const bool flips = i % 2 == 1 && (! reverse_internal_only || plain[i][j].inset > 0);
            CHECK(reversed[i][j].ccw == (plain[i][j].ccw != flips));
        }
    }
}

namespace {

DynamicPrintConfig brim_tube_config(const char *wall_generator, const std::string &wall_sequence, const char *brim_type, double brim_width)
{
    DynamicPrintConfig config = tube_config(wall_generator, 3);
    config.set_deserialize_strict({
        { "wall_sequence", wall_sequence },
        { "brim_type",     brim_type },
        { "brim_width",    brim_width },
    });
    return config;
}

} // namespace

// A brim against the outer walls makes the first layer print them first, whatever the wall sequence, so the brim runs
// straight on into the outer wall: each side of the tube wall outside in, and the contour before a thin wall hole.
// Brims that may leave the outer walls bare keep the wall sequence, and so do the layers above.
TEST_CASE("A brim against the outer walls makes the first layer print them first", "[Perimeters]")
{
    struct Brim {
        const char *type;
        double      width;
        bool        outer_walls_first;
    };
    const Brim brim = GENERATE(values<Brim>({
        { "no_brim", 5., false }, { "inner_only", 5., false }, { "auto_brim", 5., false }, { "outer_only", 0., false },
        { "outer_only", 5., true }, { "outer_and_inner", 5., true }, { "leading_edge_only", 5., true } }));
    const double      wall           = GENERATE(1.0, 3.0);
    const char       *wall_generator = GENERATE("classic", "arachne");
    const std::string wall_sequence  = GENERATE("inner wall/outer wall", "inner-outer-inner wall");
    CAPTURE(brim.type, brim.width, wall, wall_generator, wall_sequence);

    Print print;
    Model model;
    round_tube(print, model, brim_tube_config(wall_generator, wall_sequence, brim.type, brim.width), wall);
    const std::vector<std::vector<TubeLoop>> layers = tube_loops(print, wall);
    REQUIRE(layers.size() == 10);

    // The thin wall hole has its outer wall a side, the 3mm tube wall three walls a side.
    const size_t walls = wall == 1. ? 1 : 3;
    for (const size_t i : { size_t(0), size_t(1) }) {
        const bool outer_walls_first = brim.outer_walls_first && i == 0;
        for (const TubeSide side : { TubeSide::Contour, TubeSide::Hole }) {
            const bool contour_side = side == TubeSide::Contour;
            CAPTURE(i, contour_side);
            const std::vector<int> insets = side_insets(layers[i], side);
            REQUIRE(insets.size() == walls);
            CHECK(insets == wall_sequence_insets(outer_walls_first ? "outer wall/inner wall" : wall_sequence, i == 0, int(walls) - 1));
        }
        if (wall == 1.)
            CHECK(layers[i].front().side == (outer_walls_first ? TubeSide::Contour : TubeSide::Hole));
    }
}

// Changing the brim of a sliced print regenerates the walls when the first layer's wall order changes with it, so
// the print gets the walls a slice from scratch with the new brim gets.
TEST_CASE("Changing the brim updates the wall order of the first layer", "[Perimeters]")
{
    struct BrimChange {
        const char *from_type;
        double      from_width;
        const char *to_type;
        double      to_width;
    };
    const BrimChange change = GENERATE(values<BrimChange>({
        { "outer_only", 0., "outer_only", 5. }, { "outer_only", 5., "outer_only", 0. },
        { "no_brim", 5., "outer_and_inner", 5. }, { "outer_and_inner", 5., "inner_only", 5. } }));
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(change.from_type, change.from_width, change.to_type, change.to_width, wall_generator);

    const std::string wall_sequence = "inner wall/outer wall";
    Print print;
    Model model;
    round_tube(print, model, brim_tube_config(wall_generator, wall_sequence, change.from_type, change.from_width), 3.);
    const std::string before = wall_order(tube_loops(print, 3.).front());
    print.apply(model, brim_tube_config(wall_generator, wall_sequence, change.to_type, change.to_width));
    print.process();
    const std::string after = wall_order(tube_loops(print, 3.).front());

    Print fresh_print;
    Model fresh_model;
    round_tube(fresh_print, fresh_model, brim_tube_config(wall_generator, wall_sequence, change.to_type, change.to_width), 3.);
    const std::string fresh = wall_order(tube_loops(fresh_print, 3.).front());

    // The change does turn the first layer around.
    REQUIRE(before != fresh);
    CHECK(after == fresh);
}

namespace {

// A spike tapering from a 2.0 x 2.1 mm foot to a 0.6 x 0.63 mm tip over 12 mm. Its layers are near-square
// rectangles, which Arachne prints as a single centre bead once they are narrower than about 1.7 line widths.
TriangleMesh near_square_spike()
{
    const float height = 12.f, foot = 2.f, tip = 0.6f, stretch = 1.05f;
    const float inset  = (foot - tip) / 2.f;
    indexed_triangle_set its;
    its.vertices = {
        { 0.f, 0.f, 0.f }, { foot * stretch, 0.f, 0.f }, { foot * stretch, foot, 0.f }, { 0.f, foot, 0.f },
        { inset * stretch, inset, height }, { (inset + tip) * stretch, inset, height },
        { (inset + tip) * stretch, inset + tip, height }, { inset * stretch, inset + tip, height },
    };
    its.indices = { { 0, 2, 1 }, { 0, 3, 2 }, { 4, 5, 6 }, { 4, 6, 7 } };
    for (int i = 0; i < 4; ++i) {
        const int next = (i + 1) % 4;
        its.indices.emplace_back(i, next, next + 4);
        its.indices.emplace_back(i, next + 4, i + 4);
    }
    return TriangleMesh(std::move(its));
}

} // namespace

TEST_CASE("A tapering near-square spike has walls on every layer", "[Perimeters][Regression]")
{
    const char *wall_generator = GENERATE("classic", "arachne");
    CAPTURE(wall_generator);

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "wall_generator",             wall_generator },
        { "nozzle_diameter",            "0.6" },
        { "line_width",                 0.62 },
        { "outer_wall_line_width",      0.62 },
        { "inner_wall_line_width",      0.62 },
        { "layer_height",               0.3 },
        { "initial_layer_print_height", 0.3 },
        { "wall_loops",                 2 },
        { "min_length_factor",          0.5 },
        { "min_feature_size",           "25%" },
        { "min_bead_width",             "85%" },
    });
    Print print;
    init_and_process_print({ near_square_spike() }, print, config);
    REQUIRE_FALSE(print.objects().empty());

    // 12 mm at 0.3 mm layers.
    const auto layers = print.objects().front()->layers();
    REQUIRE(layers.size() == 40);
    for (const Layer *layer : layers) {
        bool has_walls = false;
        for (const LayerRegion *region : layer->regions())
            if (!region->perimeters.empty())
                has_walls = true;
        CAPTURE(layer->print_z);
        CHECK(has_walls);
    }
}

TEST_CASE("Sharp inner corners leave no tiny loops where Arachne walls cross (#4897)", "[Perimeters]")
{
    // Two plates of 2 mm. Four lines of 0.5 mm fill them, and the crossing would take more.
    const bool one_wall_top = GENERATE(false, true);
    CAPTURE(one_wall_top);
    const auto tiny_walls = [one_wall_top](bool sharp_corners) {
        DynamicPrintConfig config = base_config("arachne");
        config.set_deserialize_strict({
            { "wall_sharp_inner_corners", sharp_corners },
            { "only_one_wall_top",        one_wall_top },
            { "nozzle_diameter",          "0.4" },
            { "line_width",               0.5 },
            { "outer_wall_line_width",    0.5 },
            { "inner_wall_line_width",    0.5 },
        });
        TriangleMesh along = make_cube(30., 2., 2.);
        // A ramp at one end, so that every layer has some top surface.
        for (stl_vertex &v : along.its.vertices)
            if (one_wall_top && v.x() > 29.f && v.z() > 1.f)
                v.x() = 20.f;
        along.translate(0.f, 14.f, 0.f);
        TriangleMesh across = make_cube(2., 30., 2.);
        across.translate(14.f, 0.f, 0.f);
        Print print;
        Model model;
        object_of_parts(print, model, config, { std::move(along), std::move(across) });

        size_t tiny = 0;
        for (const Layer *layer : print.objects().front()->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *wall : region->perimeters.flatten().entities)
                    tiny += wall->length() < scaled<double>(3.);
        return tiny;
    };
    CHECK(tiny_walls(false) > 0);
    CHECK(tiny_walls(true) == 0);
}

// The small support perimeter speed changes only the speed of supports, so a modifier that sets it and nothing else
// leaves the walls of the part shared.
TEST_CASE("A modifier that changes only the small support perimeter speed leaves the walls shared", "[Perimeters]")
{
    // A 30 x 30 x 4 mm box at 0.2 mm layers, with a modifier over x from 15 past its side at 30.
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        { "layer_height",                  0.2 },
        { "initial_layer_print_height",    0.2 },
        { "wall_loops",                    2 },
        { "small_support_perimeter_speed", "20" },
    });
    Print print;
    Model model;
    init_print({ make_cube(30, 30, 4) }, print, model, config, nullptr, false);
    TriangleMesh modifier = make_cube(20, 40, 10);
    modifier.translate(15, -5, -2);
    DynamicPrintConfig modifier_config;
    modifier_config.set_deserialize_strict({ { "small_support_perimeter_speed", "7" } });
    model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER, false)
        ->config.apply(modifier_config);
    print.apply(model, config);
    print.process();

    const auto &layers = print.objects().front()->layers();
    REQUIRE(layers.size() == 20);
    for (const Layer *layer : layers) {
        CAPTURE(layer->print_z);
        CHECK(wall_groups(*layer) == 1);
    }
}
