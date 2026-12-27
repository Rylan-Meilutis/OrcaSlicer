#include "test_helpers.hpp"

#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Fill/DeckZones.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

// Direction matters. The connectors at both ends of every stroke must
// appear exactly once too, even when a new travel separates two bands.
auto segments(const ExtrusionEntity &entity)
{
    std::vector<std::array<coord_t, 6>> edges;
    for_each_extrusion_path(entity, [&](const ExtrusionPath &path) {
        const auto &points = path.polyline.points;
        for (size_t i = 1; i < points.size(); ++i) {
            const Point3 &a = points[i - 1], &b = points[i];
            edges.push_back({a.x(), a.y(), a.z(), b.x(), b.y(), b.z()});
        }
    });
    std::sort(edges.begin(), edges.end());
    return edges;
}

ExtrusionPath zigzag(size_t rows, double span)
{
    ExtrusionPath path(erSolidInfill, .08, .45f, .2f);
    for (size_t row = 0; row < rows; ++row) {
        path.polyline.points.push_back(Point3::new_scale(row % 2 ? span : 0., row * .4, 0.));
        path.polyline.points.push_back(Point3::new_scale(row % 2 ? 0. : span, row * .4, 0.));
    }
    return path;
}

} // namespace

TEST_CASE("Deck bands separate neighboring passes without losing any directed segment", "[DeckZones][LocalizedShrinkage]")
{
    const bool monotonic = GENERATE(false, true);
    ExtrusionEntityCollection island;
    island.no_sort = monotonic;
    const ExtrusionPath original = zigzag(48, 22.);
    island.append(original);
    REQUIRE(stagger_solid_deck_zones(island, monotonic));
    CHECK(island.no_sort);
    CHECK_FALSE(island.can_reverse());
    CHECK(island.first_point() == original.first_point());
    CHECK(island.last_point() == original.last_point());
    CHECK(segments(island) == segments(original));
    CHECK_THAT(island.total_volume(), Catch::Matchers::WithinAbs(original.total_volume(), EPSILON));
    REQUIRE(island.size() > 2);
    CHECK(island.size() <= 6);
    double travel = 0.;
    for (size_t i = 0; i < island.size(); ++i) {
        const auto &path = dynamic_cast<const ExtrusionPath &>(*island.entities[i]);
        CHECK(path.role() == original.role());
        CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinAbs(original.mm3_per_mm, EPSILON));
        CHECK_THAT(path.height, Catch::Matchers::WithinAbs(original.height, EPSILON));
        CHECK_THAT(path.width, Catch::Matchers::WithinAbs(original.width, EPSILON));
        const auto &points = path.polyline.points;
        CHECK(std::search(original.polyline.points.begin(), original.polyline.points.end(), points.begin(), points.end()) !=
              original.polyline.points.end());
        if (i > 0) {
            const Point previous = island.entities[i - 1]->last_point();
            CHECK(previous.distance_to(path.first_point()) > scale_(4 * path.width));
            travel += previous.distance_to(path.first_point());
        }
    }
    CHECK(travel <= .1 * original.length());
}

TEST_CASE("The G-code writer preserves the staggered sequence instead of rejoining a raster", "[DeckZones][LocalizedShrinkage]")
{
    Print print;
    Model model;
    init_print({make_cube(50., 42., .6)}, print, model, {
        {"layer_height", .2}, {"initial_layer_print_height", .2}, {"wall_loops", 2},
        {"top_shell_layers", 1}, {"bottom_shell_layers", 1}, {"top_shell_thickness", 0.}, {"bottom_shell_thickness", 0.},
        {"sparse_infill_density", "0%"}, {"enable_arc_fitting", "disabled"}
    });
    print.process();
    auto &fills = print.objects().front()->layers().at(1)->regions().front()->fills;
    fills.clear();
    ExtrusionEntityCollection island;
    island.append(zigzag(48, 22.));
    REQUIRE(stagger_solid_deck_zones(island, false));
    fills.append(island);
    // Within each band Y never decreases. Joining the bands by nearest
    // endpoints instead would remove every backwards travel.
    double expected = 0.;
    for (size_t i = 1; i < island.size(); ++i)
        expected = std::max(expected, unscale<double>(island.entities[i - 1]->last_point().y() -
                                                      island.entities[i]->first_point().y()));
    REQUIRE(expected > 0.);
    GCodeProcessorResult result;
    gcode(print, &result);
    double actual = 0., previous = 0.;
    for (const auto &move : result.moves)
        if (move.type == EMoveType::Extrude && move.extrusion_role == erSolidInfill) {
            actual = std::max(actual, previous - move.position.y());
            previous = move.position.y();
        }
    CHECK_THAT(actual, Catch::Matchers::WithinAbs(expected, .002));
}

TEST_CASE("Deck scheduling leaves ordered, special and short rasters untouched", "[DeckZones][LocalizedShrinkage]")
{
    ExtrusionEntityCollection island;
    ExtrusionPath path = zigzag(48, 22.);
    enum Scenario { Ordered, NonReversible, VariableHeight, VariableFlow, ShellRemainder, MixedRoles, TooFewTurns, ExcessTravel };
    const auto scenario = GENERATE(Ordered, NonReversible, VariableHeight, VariableFlow, ShellRemainder, MixedRoles, TooFewTurns, ExcessTravel);
    CAPTURE(scenario);
    switch (scenario) {
    case Ordered:        island.no_sort = true; break;
    case NonReversible:  path.set_reverse(); break;
    case VariableHeight: path.polyline.points.back().z() = 1; break;
    case VariableFlow:   path.np_flow.assign(path.polyline.size() - 1, 1.f); break;
    case ShellRemainder: path.nonplanar_replacement_remainder = true; break;
    case MixedRoles: {
        auto bridge = zigzag(12, 22.);
        bridge.set_extrusion_role(erInternalBridgeInfill);
        island.append(bridge);
        break;
    }
    case TooFewTurns: path = zigzag(12, 22.); break;
    case ExcessTravel: path = zigzag(48, 2.); break;
    }
    island.append(path);
    const auto before = segments(island);
    const bool ordered = island.no_sort;
    CHECK_FALSE(stagger_solid_deck_zones(island, false));
    CHECK(island.no_sort == ordered);
    CHECK(segments(island) == before);
}

TEST_CASE("Deck staggering requires a landing at each new endpoint", "[DeckZones][LocalizedShrinkage]")
{
    ExtrusionEntityCollection island;
    island.append(zigzag(48, 22.));
    const auto before = segments(island);
    auto strip = [](double low, double high) {
        return ExPolygon(Polygon({Point::new_scale(-1., low), Point::new_scale(1., low),
                                  Point::new_scale(1., high), Point::new_scale(-1., high)}));
    };
    // The first nominal landing at row 8 lies in the break. Both of
    // its neighbors are missing in one case, just the upper one in the other.
    const bool neighbor = GENERATE(false, true);
    const ExPolygons landing{strip(0., neighbor ? 2.6 : 2.2), strip(4.2, 20.)};
    CHECK(stagger_solid_deck_zones(island, false, &landing) == neighbor);
    CHECK(segments(island) == before);
    for (size_t i = 1; i < island.size(); ++i) {
        const Point restart = island.entities[i]->first_point();
        CHECK((landing[0].contains(restart) || landing[1].contains(restart)));
    }
}

TEST_CASE("Only buried solid passes under a shelf change order when deck bands are enabled", "[DeckZones][LocalizedShrinkage]")
{
    const bool monotonic = GENERATE(false, true);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"localized_shrinkage_strategy", "strength_preserving"}, {"strength_solid_zones", false},
        {"strength_solid_direction", false}, {"strength_deck_density", false}, {"hull_line_extra_perimeters", 0},
        {"internal_solid_infill_pattern", monotonic ? "monotonic" : "rectilinear"},
        {"solid_infill_direction", 45.}, {"filament_type", monotonic ? "PLA" : "ASA"},
        {"layer_height", .2}, {"initial_layer_print_height", .2}, {"wall_generator", "classic"}, {"wall_loops", 2},
        {"top_shell_layers", 5}, {"top_shell_thickness", 0.}, {"bottom_shell_layers", 3}, {"bottom_shell_thickness", 0.},
        {"top_surface_density", "100%"}, {"top_surface_expansion", 0.}, {"sparse_infill_density", "15%"},
        {"thick_internal_bridges", false}, {"gap_fill_target", "nowhere"}, {"enable_arc_fitting", "disabled"}
    });
    TriangleMesh shelf = make_cube(42., 32., 4.);
    TriangleMesh wall = make_cube(4., 32., 1.);
    wall.translate(0., 0., 4.);
    shelf.merge(wall);
    Print original, planned;
    Model model;
    init_and_process_print({shelf}, original, config);
    config.set_deserialize_strict("strength_solid_zones", "1");
    init_print({shelf}, planned, model, config);
    planned.process();
    const auto &before = original.objects().front()->layers();
    const auto &after = planned.objects().front()->layers();
    REQUIRE(before.size() == after.size());
    size_t changed = 0, untouched_neighbors = 0;
    for (size_t i = 0; i < before.size(); ++i) {
        CAPTURE(i);
        const LayerRegion &a = *before[i]->get_region(0), &b = *after[i]->get_region(0);
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        // The continuing wall can have sparse fill beside the solid shelf
        // in the same layer region. The planner operates on each island.
        REQUIRE(a.fills.size() == b.fills.size());
        size_t neighbors = 0;
        const size_t previous = changed;
        for (size_t j = 0; j < a.fills.size(); ++j) {
            CAPTURE(j);
            const auto &old_island = dynamic_cast<const ExtrusionEntityCollection &>(*a.fills.entities[j]);
            const auto &new_island = dynamic_cast<const ExtrusionEntityCollection &>(*b.fills.entities[j]);
            CHECK(old_island.role() == new_island.role());
            CHECK_THAT(new_island.total_volume(), Catch::Matchers::WithinAbs(old_island.total_volume(), EPSILON));
            if (old_island.as_polylines() == new_island.as_polylines()) {
                CHECK(old_island.no_sort == new_island.no_sort);
                neighbors += old_island.role() != erSolidInfill;
                continue;
            }
            ++changed;
            CHECK(before[i]->print_z < 4.);
            CHECK(before[i]->print_z > 4. - config.opt_int("top_shell_layers") * config.opt_float("layer_height"));
            CHECK(old_island.role() == erSolidInfill);
            CHECK(new_island.role() == erSolidInfill);
            CHECK(new_island.no_sort);
            CHECK(segments(old_island) == segments(new_island));
            CHECK(new_island.items_count() > old_island.items_count());
            CHECK(new_island.items_count() <= old_island.items_count() + 5);
        }
        if (changed > previous)
            untouched_neighbors += neighbors;
    }
    REQUIRE(changed > 0);
    CHECK(untouched_neighbors > 0);
    config.set_deserialize_strict("strength_solid_zones", "0");
    planned.apply(model, config);
    planned.process();
    const auto &restored = planned.objects().front()->layers();
    REQUIRE(restored.size() == before.size());
    for (size_t i = 0; i < before.size(); ++i)
        CHECK(before[i]->get_region(0)->fills.as_polylines() == restored[i]->get_region(0)->fills.as_polylines());
}

TEST_CASE("Pinning and releasing the inherited solid angle refreshes only adaptive infill", "[DeckZones][LocalizedShrinkage]")
{
    enum class Planner { Direction, Zones, Automatic, Disabled };
    const auto planner = GENERATE(Planner::Direction, Planner::Zones, Planner::Automatic, Planner::Disabled);
    CAPTURE(planner);
    const bool automatic = planner == Planner::Automatic;
    const bool adaptive = planner != Planner::Disabled;
    const auto config = multifilament_config(1, {
        {"localized_shrinkage_strategy", "strength_preserving"}, {"strength_deck_density", false},
        {"strength_solid_direction", planner == Planner::Direction}, {"strength_solid_zones", planner == Planner::Zones},
        {"automatic_warp_mitigation", automatic}, {"warp_balance_solid_infill", automatic},
        {"hull_line_extra_perimeters", 0}, {"filament_type", "PLA"}, {"solid_infill_direction", 45.},
        {"internal_solid_infill_pattern", "monotonic"}, {"internal_solid_infill_line_width", .45},
        {"solid_infill_rotate_template", ""}, {"align_infill_direction_to_model", false}, {"gap_fill_target", "nowhere"},
        {"layer_height", .2}, {"initial_layer_print_height", .2}, {"wall_generator", "classic"}, {"wall_loops", 2},
        {"top_shell_layers", 5}, {"top_shell_thickness", 0.}, {"bottom_shell_layers", 3}, {"bottom_shell_thickness", 0.},
        {"top_surface_density", "100%"}, {"top_surface_expansion", 0.}, {"sparse_infill_density", "100%"},
        {"gcode_comments", true}
    });
    TriangleMesh shelf = make_cube(56., 18., 2.);
    TriangleMesh wall = make_cube(4., 18., 1.);
    wall.translate(0., 0., 2.);
    shelf.merge(wall);
    shelf.rotate_z(float(PI / 4.));
    Print print;
    Model model;
    init_print({shelf}, print, model, config);
    ModelObject &object = *model.objects.front();
    ModelConfig *pin = &object.config;
    if (planner == Planner::Zones)
        pin = &object.volumes.front()->config;
    if (planner == Planner::Direction) {
        // Keep the height range itself unchanged throughout the live edits.
        pin = &object.layer_config_ranges[{0., 3.}];
        pin->set("layer_height", .2);
        print.apply(model, config);
    }
    const auto paths = [&] {
        print.process();
        std::vector<Polylines> result;
        for (const Layer *layer : print.objects().front()->layers())
            result.push_back(layer->get_region(0)->fills.as_polylines());
        return result;
    };
    const auto apply = [&] {
        print.apply(model, config);
        CHECK(print.objects().front()->is_step_done(posPrepareInfill));
        CHECK(print.objects().front()->is_step_done(posInfill) == !adaptive);
        return paths();
    };
    const auto inherited = paths();
    REQUIRE_FALSE(inherited.empty());
    pin->set("solid_infill_direction", config.opt_float("solid_infill_direction"));
    const auto pinned = apply();
    CHECK((pinned != inherited) == adaptive);
    print.apply(model, config);
    CHECK(print.objects().front()->is_step_done(posInfill));
    REQUIRE(pin->erase("solid_infill_direction"));
    const auto restored = apply();
    CHECK(restored == inherited);
}
