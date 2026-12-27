#include "test_helpers.hpp"

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <cstddef>

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

// The shelf ends at 4 mm but a wall on one side keeps rising.
TriangleMesh shelf()
{
    TriangleMesh part = make_cube(30., 24., 4.);
    TriangleMesh back = make_cube(5., 24., 1.);
    back.translate(0., 0., 4.);
    part.merge(back);
    return part;
}

DynamicPrintConfig deck_config(unsigned slots = 1)
{
    DynamicPrintConfig config = slots > 1 ? multifilament_config(slots) : DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "strength_preserving"}, {"strength_deck_density", true},
        {"hull_line_extra_perimeters", 0}, {"wall_loops", 2}, {"wall_generator", "classic"},
        {"nozzle_diameter", "0.4"}, {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_shell_layers", 4}, {"top_shell_thickness", 0.}, {"bottom_shell_layers", 3},
        {"bottom_shell_thickness", 0.}, {"top_surface_density", "100%"}, {"top_surface_expansion", 0.},
        {"sparse_infill_line_width", 0.45}, {"sparse_infill_pattern", "rectilinear"},
        {"sparse_infill_density", "15%"}, {"infill_combination", false}, {"thick_internal_bridges", false},
    });
    return config;
}

// Inspect the sliced paths after simplification. Do not treat a supplement
// from the layer below as proof that the original infill provides a seat.
double check_additions(const ConstLayerPtrsAdaptor &layers, size_t i)
{
    const LayerRegion &region = *layers[i]->get_region(0);
    double length = 0.;
    Polygons obstacles;
    Polygons next_course;
    for (size_t j = i + 1; j < layers.size() && j <= i + 8; ++j)
        for_each_extrusion_path(layers[j]->get_region(0)->fills, [&](const ExtrusionPath &p) {
            if (!p.shrinkage_compensation && layers[j]->print_z - p.height <= layers[i]->print_z + EPSILON)
                p.polygons_covered_by_width(next_course, 0.f);
        });
    for_each_extrusion_path(region.fills, [&](const ExtrusionPath &path) {
        if (!path.shrinkage_compensation)
            path.polygons_covered_by_width(obstacles, 0.f);
    });
    for_each_extrusion_path(region.fills, [&](const ExtrusionPath &path) {
        if (!path.shrinkage_compensation)
            return;
        REQUIRE(path.role() == erInternalInfill);
        REQUIRE(path.polyline.size() == 2);
        const Polyline line = path.polyline.to_polyline();
        const size_t combined = size_t(std::lround(path.height / layers[i]->height));
        REQUIRE(combined > 0);
        REQUIRE(combined <= i);
        CHECK_THAT(path.height, Catch::Matchers::WithinAbs(layers[i]->print_z - layers[i - combined]->print_z, EPSILON));
        const Polygons bead = path.polygons_covered_by_width();
        CHECK(intersection_ex(bead, obstacles).empty());
        polygons_append(obstacles, bead);
        for (size_t j = i; j > i - combined; --j) {
            const LayerRegion &other = *layers[j]->get_region(0);
            CHECK(intersection_ex(bead, other.perimeters.polygons_covered_by_width()).empty());
            if (j != i)
                CHECK(intersection_ex(bead, other.fills.polygons_covered_by_width()).empty());
        }
        Polygons seats;
        for_each_extrusion_path(layers[i - combined]->get_region(0)->fills, [&](const ExtrusionPath &p) {
            if ((p.role() == erInternalInfill || p.role() == erSolidInfill) && !p.shrinkage_compensation)
                p.polygons_covered_by_width(seats, 0.f);
        });
        ExPolygons support = union_ex(seats);
        CHECK(expolygons_contain(support, line.first_point()));
        CHECK(expolygons_contain(support, line.last_point()));
        CHECK_FALSE(intersection_pl(line, next_course).empty());
        for (const Polyline &span : diff_pl(line, seats))
            CHECK(span.length() <= 10 * scale_(path.width) + SCALED_EPSILON);
        length += line.length();
    });
    return length;
}

} // namespace

TEST_CASE("Sparse courses gain bounded support under a deck without replacing any paths", "[DeckDensity][LocalizedShrinkage]")
{
    DynamicPrintConfig config = deck_config();
    Print original, supported;
    Model model;
    config.set_deserialize_strict("strength_deck_density", "0");
    init_and_process_print({shelf()}, original, config);
    config.set_deserialize_strict("strength_deck_density", "1");
    init_print({shelf()}, supported, model, config);
    supported.process();
    const auto &before = original.objects().front()->layers();
    const auto &after = supported.objects().front()->layers();
    REQUIRE(after.size() == before.size());

    const size_t deck = size_t(std::lround(4. / config.opt_float("layer_height"))) - 1;
    REQUIRE(deck < after.size());
    const size_t first_solid = deck + 1 - config.opt_int("top_shell_layers");
    double roof_length = 0.;
    for_each_extrusion_path(before[deck]->get_region(0)->fills, [&](const ExtrusionPath &path) {
        if (path.role() == erTopSolidInfill)
            roof_length += path.length();
    });
    REQUIRE(roof_length > 0.);
    double previous = 0.;
    for (size_t i = 0; i < after.size(); ++i) {
        CAPTURE(i);
        const LayerRegion &a = *before[i]->get_region(0);
        const LayerRegion &b = *after[i]->get_region(0);
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        REQUIRE(a.fills.entities.size() <= b.fills.entities.size());
        for (size_t n = 0; n < a.fills.entities.size(); ++n) {
            const auto &old_path = *a.fills.entities[n], &new_path = *b.fills.entities[n];
            CHECK(old_path.as_polylines() == new_path.as_polylines());
            CHECK_THAT(new_path.total_volume(), Catch::Matchers::WithinAbs(old_path.total_volume(), EPSILON));
        }
        if (i + 3 < first_solid || i >= first_solid) {
            CHECK(a.fills.entities.size() == b.fills.entities.size());
            continue;
        }
        const double added = check_additions(after, i);
        CAPTURE(unscale<double>(added), unscale<double>(roof_length));
        CHECK(added > previous);
        CHECK(added < .15 * roof_length);
        previous = added;
    }

    config.set_deserialize_strict("strength_deck_density", "0");
    supported.apply(model, config);
    supported.process();
    const auto &restored = supported.objects().front()->layers();
    REQUIRE(restored.size() == before.size());
    for (size_t i = 0; i < restored.size(); ++i)
        CHECK(restored[i]->get_region(0)->fills.as_polylines() == before[i]->get_region(0)->fills.as_polylines());
}

TEST_CASE("Combined gyroid gains support only on its printed courses", "[DeckDensity][LocalizedShrinkage]")
{
    DynamicPrintConfig config = deck_config();
    config.set_deserialize_strict({
        {"sparse_infill_pattern", "gyroid"}, {"infill_combination", true},
        {"infill_combination_max_layer_height", "100%"}, {"top_shell_layers", 5},
        {"perimeter_layering", "brick"}, {"staggered_perimeters", true}, {"arc_overhang_enabled", true},
    });
    Print print;
    init_and_process_print({shelf()}, print, config);
    const auto &layers = print.objects().front()->layers();
    size_t augmented = 0;
    for (size_t i = 0; i < layers.size(); ++i) {
        bool added = false;
        for_each_extrusion_path(layers[i]->get_region(0)->fills, [&](const ExtrusionPath &path) {
            if (path.shrinkage_compensation) {
                CHECK_THAT(path.height, Catch::Matchers::WithinAbs(2 * layers[i]->height, EPSILON));
                added = true;
            }
        });
        if (added) {
            CAPTURE(i);
            CHECK(check_additions(layers, i) > 0.);
            ++augmented;
        }
    }
    CHECK(augmented > 0);
    CHECK(augmented <= 3);
}

TEST_CASE("A single sparse course can use its own solid floor, not a different filament", "[DeckDensity][LocalizedShrinkage]")
{
    const int floor_tool = GENERATE(1, 2);
    auto config = deck_config(2);
    config.set_deserialize_strict({
        {"bottom_shell_layers", 15}, {"internal_solid_filament_id", floor_tool}, {"sparse_infill_filament_id", 1},
        {"outer_wall_filament_id", 2}, {"enable_prime_tower", false}
    });
    Print print;
    init_and_process_print({shelf()}, print, config);
    const auto &layers = print.objects().front()->layers();
    REQUIRE(layers.size() > 15);
    REQUIRE(layers[14]->get_region(0)->region().extruder(frSolidInfill) == unsigned(floor_tool));
    const double length = check_additions(layers, 15);
    if (floor_tool == 1)
        CHECK(length > 0.);
    else
        CHECK(length == 0.);
}

TEST_CASE("Changing purge routing discards and restores deck additions", "[DeckDensity][LocalizedShrinkage]")
{
    auto config = deck_config(2);
    config.set_deserialize_strict({
        {"outer_wall_filament_id", 2}, {"enable_prime_tower", false},
        {"wipe_tower_x", 50}, {"wipe_tower_y", 50},
        {"flush_into_infill", true}, {"flush_into_objects", false}
    });
    Model model;
    Print print;
    init_print({shelf()}, print, model, config);
    auto additions = [&]() {
        REQUIRE(print.config().filament_diameter.size() == 2);
        REQUIRE(print.config().enable_prime_tower.value == config.opt_bool("enable_prime_tower"));
        REQUIRE(print.objects().front()->config().flush_into_infill.value == config.opt_bool("flush_into_infill"));
        print.process();
        size_t count = 0;
        for (const auto *layer : print.objects().front()->layers())
            for_each_extrusion_path(layer->get_region(0)->fills, [&](const ExtrusionPath &p) {
                count += p.role() == erInternalInfill && p.shrinkage_compensation;
            });
        return count;
    };
    const size_t baseline = additions();
    REQUIRE(baseline > 0);
    config.set_deserialize_strict("enable_prime_tower", "1");
    print.apply(model, config);
    CHECK(additions() == 0);
    config.set_deserialize_strict("flush_into_infill", "0");
    print.apply(model, config);
    CHECK(additions() == baseline);
    config.set_deserialize_strict("flush_into_objects", "1");
    print.apply(model, config);
    CHECK(additions() == 0);
}

TEST_CASE("Deck support leaves hollow parts and unsupported layouts alone", "[DeckDensity][LocalizedShrinkage]")
{
    DynamicPrintConfig config = deck_config();
    enum class Layout { OtherStrategy, Hollow, OpenTop, Aligned, FlatRoof };
    const auto layout = GENERATE(Layout::OtherStrategy, Layout::Hollow, Layout::OpenTop, Layout::Aligned, Layout::FlatRoof);
    CAPTURE(layout);
    if (layout == Layout::OtherStrategy)
        config.set_deserialize_strict("localized_shrinkage_strategy", "custom");
    else if (layout == Layout::Hollow)
        config.set_deserialize_strict("sparse_infill_density", "0%");
    else if (layout == Layout::OpenTop)
        config.set_deserialize_strict("top_surface_density", "0%");
    else if (layout == Layout::Aligned)
        config.set_deserialize_strict("sparse_infill_pattern", "alignedrectilinear");
    Print print;
    init_and_process_print({layout == Layout::FlatRoof ? make_cube(30., 24., 4.) : shelf()}, print, config);
    size_t added = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for_each_extrusion_path(layer->get_region(0)->fills, [&](const ExtrusionPath &path) {
            added += path.shrinkage_compensation;
        });
    CHECK(added == 0);
}
