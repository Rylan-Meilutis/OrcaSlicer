#include "test_helpers.hpp"

#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/SurfaceCollection.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <utility>
#include <vector>

using namespace Slic3r;
using namespace Slic3r::Test;

namespace {

constexpr double shelf_height = 4.;
constexpr double shelf_width = 18.;
constexpr double line_width = .45;

// The default raster runs straight into the short end wall every other layer.
TriangleMesh shelf(bool wall = true)
{
    TriangleMesh part = make_cube(56., shelf_width, shelf_height);
    if (wall) {
        TriangleMesh end = make_cube(4., shelf_width, 1.);
        end.translate(0., 0., shelf_height);
        part.merge(end);
    }
    part.rotate_z(float(PI / 4.));
    return part;
}

DynamicPrintConfig deck_config(unsigned filaments = 1)
{
    return multifilament_config(filaments, {
        {"localized_shrinkage_strategy", "strength_preserving"}, {"strength_deck_density", false},
        {"strength_solid_direction", false}, {"strength_solid_zones", false}, {"automatic_warp_mitigation", false},
        {"hull_line_extra_perimeters", 0}, {"wall_loops", 2}, {"wall_generator", "classic"},
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2}, {"top_shell_layers", 6},
        {"top_shell_thickness", 0.}, {"bottom_shell_layers", 3}, {"bottom_shell_thickness", 0.},
        {"sparse_infill_density", "100%"}, {"top_surface_density", "100%"}, {"top_surface_expansion", 0.},
        {"internal_solid_infill_line_width", line_width}, {"internal_solid_infill_pattern", "monotonic"},
        {"solid_infill_direction", 45.}, {"solid_infill_rotate_template", ""}, {"gap_fill_target", "nowhere"},
        {"align_infill_direction_to_model", false}, {"detect_narrow_internal_solid_infill", false},
        {"zaa_enabled", false}, {"zaa_dont_alternate_fill_direction", false}, {"thick_internal_bridges", false}
    });
}

Vec2d longest_run(const LayerRegion &region)
{
    Vec2d longest = Vec2d::Zero();
    for (const Polyline &path : region.fills.as_polylines())
        for (const Line &line : path.lines()) {
            const Vec2d run = unscale(line.b) - unscale(line.a);
            if (run.squaredNorm() > longest.squaredNorm())
                longest = run;
        }
    return longest;
}

} // namespace

TEST_CASE("Buried deck rasters shorten wall-normal runs and retain crossed solid coverage", "[DeckRaster][LocalizedShrinkage]")
{
    const auto [material, pattern, zones] = GENERATE(table<const char *, const char *, bool>({
        {"PLA", "monotonic", false}, {"PETG", "rectilinear", false},
        {"ASA", "monotonic", true}, {"PA-CF", "rectilinear", true}
    }));
    CAPTURE(material, pattern, zones);
    auto config = deck_config();
    config.set_deserialize_strict({{"filament_type", material}, {"internal_solid_infill_pattern", pattern}});
    Model model;
    Print baseline, adapted;
    init_and_process_print({shelf()}, baseline, config);
    config.set_deserialize_strict({{"strength_solid_direction", true}, {"strength_solid_zones", zones}});
    init_print({shelf()}, adapted, model, config);
    adapted.process();
    const auto &before = baseline.objects().front()->layers();
    const auto &after = adapted.objects().front()->layers();
    REQUIRE(before.size() == after.size());
    Vec2d previous = Vec2d::Zero();
    double peak_before = 0., peak_after = 0.;
    const Vec2d normal = Vec2d(1., 1.).normalized();
    int changed = 0;
    for (size_t i = 0; i < before.size(); ++i) {
        const long depth = std::lround((shelf_height - before[i]->print_z) / config.opt_float("layer_height"));
        CAPTURE(i, depth);
        const auto &a = *before[i]->get_region(0);
        const auto &b = *after[i]->get_region(0);
        CHECK(a.perimeters.as_polylines() == b.perimeters.as_polylines());
        if (depth < 1 || depth > 3) {
            CHECK(a.fills.as_polylines() == b.fills.as_polylines());
            continue;
        }
        REQUIRE(a.fills.role() == erSolidInfill);
        REQUIRE(b.fills.role() == erSolidInfill);
        CHECK_THAT(b.fills.total_volume(), Catch::Matchers::WithinRel(a.fills.total_volume(), .01));
        const ExPolygons core = offset_ex(a.fill_surfaces.surfaces, -scale_(line_width));
        REQUIRE_FALSE(core.empty());
        CHECK(diff(core, b.fills.polygons_covered_by_width()).empty());
        const Vec2d run = longest_run(b);
        REQUIRE(run.norm() > shelf_width);
        CHECK(run.norm() < shelf_width * std::sqrt(2.));
        if (changed > 0)
            CHECK_THAT(previous.dot(run.normalized()), Catch::Matchers::WithinAbs(0., .001));
        previous = run.normalized();
        peak_before = std::max(peak_before, std::abs(longest_run(a).dot(normal)));
        peak_after = std::max(peak_after, std::abs(run.dot(normal)));
        ++changed;
    }
    CHECK(changed == 3);
    CHECK(peak_after < peak_before / 2.);

    config.set_deserialize_strict({{"strength_solid_direction", false}, {"strength_solid_zones", false}});
    adapted.apply(model, config);
    adapted.process();
    const auto &restored = adapted.objects().front()->layers();
    REQUIRE(restored.size() == before.size());
    for (size_t i = 0; i < before.size(); ++i)
        CHECK(restored[i]->get_region(0)->fills.as_polylines() == before[i]->get_region(0)->fills.as_polylines());
}

TEST_CASE("Deck controls respect custom directions and skip unsupported or ordinary roofs", "[DeckRaster][LocalizedShrinkage]")
{
    auto config = deck_config();
    bool wall = true;
    std::vector<std::vector<ConfigBase::SetDeserializeItem>> overrides;
    enum Scenario { Disabled, NoWall, BridgeOnly, Concentric, CustomAngle, PinnedAngle, Alternating, LockedDirection };
    const auto scenario = GENERATE(Disabled, NoWall, BridgeOnly, Concentric, CustomAngle, PinnedAngle, Alternating, LockedDirection);
    CAPTURE(scenario);
    switch (scenario) {
    case Disabled: config.set_deserialize_strict("localized_shrinkage_strategy", "disabled"); break;
    case NoWall: wall = false; break;
    case BridgeOnly: config.set_deserialize_strict({{"sparse_infill_density", "15%"}, {"top_shell_layers", 3}}); break;
    case Concentric: config.set_deserialize_strict("internal_solid_infill_pattern", "concentric"); break;
    case CustomAngle: config.set_deserialize_strict("solid_infill_direction", "42"); break;
    case PinnedAngle: overrides.push_back({{"solid_infill_direction", "45"}}); break;
    case Alternating: config.set_deserialize_strict("solid_infill_rotate_template", "45,135"); break;
    case LockedDirection:
        config.set_deserialize_strict({{"zaa_enabled", true}, {"zaa_dont_alternate_fill_direction", true}});
        break;
    }

    Print before, after;
    Model model;
    init_print({shelf(wall)}, before, model, config, overrides.empty() ? nullptr : &overrides);
    before.process();
    config.set_deserialize_strict({{"strength_solid_direction", true}, {"strength_solid_zones", true}});
    after.apply(model, config);
    after.process();
    const auto &original = before.objects().front()->layers();
    const auto &current = after.objects().front()->layers();
    REQUIRE_FALSE(original.empty());
    REQUIRE(original.size() == current.size());
    for (size_t i = 0; i < original.size(); ++i) {
        CAPTURE(i);
        CHECK(original[i]->get_region(0)->fills.as_polylines() == current[i]->get_region(0)->fills.as_polylines());
    }
}

TEST_CASE("A mixed wall supports a deck only where it deposits an ordinary bead", "[DeckRaster][LocalizedShrinkage]")
{
    auto config = deck_config();
    config.set_deserialize_strict("strength_solid_direction", "1");
    Print print;
    init_and_process_print({shelf()}, print, config);
    Layer *layer = print.get_object(size_t(0))->get_layer_at_printz(shelf_height - config.opt_float("layer_height"), EPSILON);
    REQUIRE(layer != nullptr);
    REQUIRE(layer->lower_layer != nullptr);
    LayerRegion &below = *layer->lower_layer->get_region(0);
    // Leave one small window. Only the lower side of the loop crosses it.
    const Point c = get_extents(below.slices.surfaces).center();
    const Polygon window({c + Point::new_scale(-.1, -.1), c + Point::new_scale(.1, -.1),
                          c + Point::new_scale(.1, .1), c + Point::new_scale(-.1, .1)});
    below.fill_surfaces.set(diff_ex(below.slices.surfaces, Polygons{window}), stInternalSolid);
    const Point left = c + Point::new_scale(-2., 0.), right = c + Point::new_scale(2., 0.);
    ExtrusionPath seat(erPerimeter, .08, .45f, .2f);
    seat.polyline = Polyline3(Polyline(left, right));
    ExtrusionPath rest(erPerimeter, .08, .45f, .2f);
    rest.polyline = Polyline3(Polyline({right, c + Point::new_scale(0., 2.), left}));
    const auto raster = [&](bool seat_first) {
        below.perimeters.clear();
        below.perimeters.append(ExtrusionLoop(seat_first ? ExtrusionPaths{seat, rest} : ExtrusionPaths{rest, seat}));
        layer->make_fills(nullptr);
        return longest_run(*layer->get_region(0)).norm();
    };
    rest.set_extrusion_role(erOverhangPerimeter);
    CHECK(raster(false) < shelf_width * std::sqrt(2.));
    rest.set_extrusion_role(erPerimeter);
    seat.set_extrusion_role(erOverhangPerimeter);
    CHECK(raster(false) > 2. * shelf_width);
    CHECK(raster(true) > 2. * shelf_width);
    seat.set_extrusion_role(erPerimeter);
    seat.set_force_no_extrusion(true);
    CHECK(raster(true) > 2. * shelf_width);
}

TEST_CASE("A deck finds shared walls in their owning region and respects their filament", "[DeckRaster][LocalizedShrinkage]")
{
    const int wall_filament = GENERATE(1, 2);
    auto config = deck_config(2);
    config.set_deserialize_strict({
        {"enable_prime_tower", false}, {"internal_solid_filament_id", 1},
        {"outer_wall_filament_id", wall_filament}, {"inner_wall_filament_id", wall_filament}
    });
    Model model;
    Print print;
    init_print({shelf()}, print, model, config, nullptr, false);
    // With equal densities the first region owns both sets of walls. Only
    // the second shelf opts into rotation.
    TriangleMesh second = shelf();
    second.translate(65., 0., 0.);
    DynamicPrintConfig settings;
    settings.set_deserialize_strict("strength_solid_direction", "1");
    model.objects.front()->add_volume(std::move(second), ModelVolumeType::MODEL_PART, false)->config.apply(settings);
    print.apply(model, config);
    print.process();
    const Layer *layer = print.get_object(size_t(0))->get_layer_at_printz(shelf_height - config.opt_float("layer_height"), EPSILON);
    REQUIRE(layer != nullptr);
    REQUIRE(layer->region_count() == 2);
    const auto &owner = *layer->get_region(0);
    const auto &guest = *layer->get_region(1);
    REQUIRE_FALSE(owner.region().config().strength_solid_direction.value);
    REQUIRE(guest.region().config().strength_solid_direction.value);
    REQUIRE_FALSE(owner.perimeters.empty());
    REQUIRE(guest.perimeters.empty());
    REQUIRE(owner.region().config().outer_wall_filament_id.value == wall_filament);
    CHECK(longest_run(owner).norm() > 2. * shelf_width);
    if (wall_filament == 1)
        CHECK(longest_run(guest).norm() < shelf_width * std::sqrt(2.));
    else
        CHECK(longest_run(guest).norm() > 2. * shelf_width);
}
