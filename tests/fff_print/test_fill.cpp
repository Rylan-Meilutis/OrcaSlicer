#include <catch2/catch_all.hpp>
#include "libslic3r/Format/ProjectStrategy.hpp"
#include <catch2/matchers/catch_matchers_string.hpp>
#include <exception>
#include "libslic3r/ArcFitter.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Semver.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/Fill/FillProgress.hpp"
#include "libslic3r/PrintBase.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <initializer_list>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <functional>
#include "libslic3r/Fill/FillBase.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/Point.hpp"
#include <iterator>
#include "libslic3r/Polygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Line.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Model.hpp"
#include <map>
#include <memory>
#include <math.h>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <Eigen/Geometry>
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/AABBTreeLines.hpp"
#include "libslic3r/Fill/Fill.hpp"
#include "libslic3r/Fill/FillAdaptive.hpp"
#include "libslic3r/Fill/FillGyroid.hpp"
#include "libslic3r/Fill/AdaptiveInfillField.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Format/DRC.hpp"
#include "libslic3r/Format/bbs_3mf.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleMeshSlicer.hpp"
#include "libslic3r/GCode/ArcCooling.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Geometry.hpp"
#include "libslic3r/Geometry/Circle.hpp"
#include "libslic3r/Geometry/ConvexHull.hpp"
#include "libslic3r/IntersectionPoints.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/LocalesUtils.hpp"
#include "libslic3r/MeshBoolean.hpp"
#include "libslic3r/NonplanarSurface.hpp"
#include "libslic3r/SLA/IndexedMesh.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/SVG.hpp"
#include "libslic3r/Tesselate.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r/libslic3r.h"

#include "test_helpers.hpp"
#include "test_utils.hpp"

using namespace Slic3r;

namespace {
DynamicPrintConfig cosmetic_relief_config(bool enabled)
{
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"cosmetic_top_relief", enabled}, {"cosmetic_top_relief_gap", 0.2},
        {"cosmetic_top_relief_spacing", 10.}, {"layer_height", 0.2},
        {"initial_layer_print_height", 0.2}, {"wall_loops", 3},
        {"top_shell_layers", 3}, {"bottom_shell_layers", 3},
        {"top_shell_thickness", 0.}, {"bottom_shell_thickness", 0.},
        {"sparse_infill_density", "15%"}, {"top_surface_density", "100%"},
        {"top_surface_expansion", 0.}, {"only_one_wall_top", false},
        {"ironing_type", "no ironing"}, {"wall_generator", "classic"}
    });
    return config;
}

std::vector<Points> relief_paths(const ExtrusionEntityCollection &collection)
{
    std::vector<Points> paths;
    for (const Polyline &line : collection.as_polylines())
        paths.push_back(line.points);
    return paths;
}
}

TEST_CASE("Cosmetic relief changes only supported top infill and leaves open grooves", "[Fill][CosmeticTopRelief]")
{
    const char *pattern = GENERATE("monotonic", "monotonicline", "rectilinear", "alignedrectilinear",
                                   "concentric", "spiralinset", "hilbertcurve", "archimedeanchords", "octagramspiral");
    const char *generator = GENERATE("classic", "arachne");
    const bool small_island = GENERATE(false, true);
    CAPTURE(pattern, generator, small_island);
    TriangleMesh mesh = make_cube(40., 30., 2.);
    if (small_island) {
        TriangleMesh small = make_cube(10., 10., 2.);
        small.translate(50., 0., 0.);
        mesh.merge(small);
    }
    Print normal, relieved;
    DynamicPrintConfig config = cosmetic_relief_config(false);
    config.set_deserialize_strict({{"top_surface_pattern", pattern}, {"wall_generator", generator}});
    Test::init_and_process_print({mesh}, normal, config);
    config.set_deserialize_strict({{"cosmetic_top_relief", true}});
    Test::init_and_process_print({mesh}, relieved, config);
    const auto &original_layers = normal.objects().front()->layers();
    const auto &layers = relieved.objects().front()->layers();
    REQUIRE(layers.size() == original_layers.size());
    REQUIRE(layers.size() > 1);
    for (size_t i = 0; i < layers.size(); ++i) {
        const LayerRegion &a = *original_layers[i]->regions().front();
        const LayerRegion &b = *layers[i]->regions().front();
        CHECK(relief_paths(a.perimeters) == relief_paths(b.perimeters));
        if (i + 1 < layers.size())
            CHECK(relief_paths(a.fills) == relief_paths(b.fills));
        else {
            REQUIRE_FALSE(b.fills.empty());
            CHECK(relief_paths(a.fills) != relief_paths(b.fills));
            const ExPolygons covered = union_ex(b.fills.polygons_covered_by_width(10));
            const BoundingBox box = get_extents(to_expolygons(a.fill_surfaces.surfaces));
            // Test a narrow strip through the first X groove, including bead
            // widths, so endpoint joins or gap fill cannot silently close it.
            const coord_t x = box.min.x() + scale_(10.);
            const coord_t y0 = box.min.y() + scale_(1.);
            const coord_t y1 = box.max.y() - scale_(1.);
            const coord_t half_gap = scale_(0.04);
            Polygon groove(Points{{x-half_gap,y0}, {x+half_gap,y0}, {x+half_gap,y1}, {x-half_gap,y1}});
            CHECK(intersection_ex(covered, Polygons{groove}).empty());
        }
    }
}

TEST_CASE("Cosmetic relief leaves small islands and single skins unchanged", "[Fill][CosmeticTopRelief]")
{
    const int scenario = GENERATE(0, 1, 2);
    CAPTURE(scenario);
    DynamicPrintConfig config = cosmetic_relief_config(false);
    if (scenario == 0)
        config.set_deserialize_strict({{"top_shell_layers", 1}});
    const double width = scenario == 1 ? 10. : 40.;
    const double height = scenario == 2 ? 0.2 : 2.;
    Print normal, relieved;
    Test::init_and_process_print({make_cube(width, width, height)}, normal, config);
    config.set_deserialize_strict({{"cosmetic_top_relief", true}});
    Test::init_and_process_print({make_cube(width, width, height)}, relieved, config);
    const auto &a = normal.objects().front()->layers();
    const auto &b = relieved.objects().front()->layers();
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        CHECK(relief_paths(a[i]->regions().front()->fills) == relief_paths(b[i]->regions().front()->fills));
        CHECK(relief_paths(a[i]->regions().front()->perimeters) == relief_paths(b[i]->regions().front()->perimeters));
    }
}

TEST_CASE("Cosmetic relief edits invalidate infill and can be disabled without changing walls", "[Fill][CosmeticTopRelief]")
{
    DynamicPrintConfig config = cosmetic_relief_config(false);
    CHECK_FALSE(DynamicPrintConfig::full_print_config().opt_bool("cosmetic_top_relief"));
    Print print;
    Model model;
    Test::init_print({make_cube(40., 30., 2.)}, print, model, config);
    print.process();
    const auto baseline = relief_paths(print.objects().front()->layers().back()->regions().front()->fills);
    config.set_deserialize_strict({{"cosmetic_top_relief", true}});
    print.apply(model, config);
    CHECK(print.objects().front()->is_step_done(posPerimeters));
    CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
    print.process();
    config.set_deserialize_strict({{"ironing_type", "top"}});
    print.apply(model, config);
    print.process();
    auto top_coverage = [&]() {
        const auto &fills = print.objects().front()->layers().back()->regions().front()->fills;
        for (const ExtrusionEntity *entity : fills.flatten().entities)
            CHECK(entity->role() != erIroning);
        return area(union_ex(fills.polygons_covered_by_width()));
    };
    const double narrow_gap_area = top_coverage();
    config.set_deserialize_strict({{"cosmetic_top_relief_gap", 0.6}});
    print.apply(model, config);
    CHECK(print.objects().front()->is_step_done(posPerimeters));
    CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
    print.process();
    CHECK(top_coverage() < narrow_gap_area);
    config.set_deserialize_strict({{"cosmetic_top_relief_spacing", 5.}});
    print.apply(model, config);
    CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
    print.process();
    CHECK(top_coverage() < narrow_gap_area);
    config.set_deserialize_strict({{"cosmetic_top_relief", false}, {"ironing_type", "no ironing"}});
    print.apply(model, config);
    print.process();
    CHECK(relief_paths(print.objects().front()->layers().back()->regions().front()->fills) == baseline);
}

TEST_CASE("Cosmetic relief does not cut a thin roof above a bridge", "[Fill][CosmeticTopRelief]")
{
    TriangleMesh roof = make_cube(40., 30., 0.4);
    roof.translate(0., 0., 2.);
    roof.merge(make_cube(3., 30., 2.));
    TriangleMesh pillar = make_cube(3., 30., 2.);
    pillar.translate(37., 0., 0.);
    roof.merge(pillar);
    DynamicPrintConfig config = cosmetic_relief_config(false);
    config.set_deserialize_strict({{"enable_support", false}});
    Print normal, relieved;
    Test::init_and_process_print({roof}, normal, config);
    config.set_deserialize_strict({{"cosmetic_top_relief", true}});
    Test::init_and_process_print({roof}, relieved, config);
    const auto &a = normal.objects().front()->layers();
    const auto &b = relieved.objects().front()->layers();
    REQUIRE(a.size() == b.size());
    bool bridge_seen = false;
    for (size_t i = 0; i < a.size(); ++i) {
        const LayerRegion &region = *a[i]->regions().front();
        bridge_seen |= region.fill_surfaces.has(stBottomBridge);
        CHECK(relief_paths(region.fills) == relief_paths(b[i]->regions().front()->fills));
        CHECK(relief_paths(region.perimeters) == relief_paths(b[i]->regions().front()->perimeters));
    }
    CHECK(bridge_seen);
}

TEST_CASE("Buried relief sections solid layers without cutting the cosmetic cap or walls", "[Fill][BuriedTopRelief]")
{
    const char *generator = GENERATE("classic", "arachne");
    const char *pattern = GENERATE("monotonicline", "concentric", "archimedeanchords");
    CAPTURE(generator, pattern);
    DynamicPrintConfig config = cosmetic_relief_config(false);
    config.set_deserialize_strict({{"wall_generator", generator}, {"top_surface_pattern", pattern},
        {"top_shell_layers", 5}, {"buried_top_relief_depth", 0.8},
        {"buried_top_relief_tooth_depth", 1.}, {"buried_top_relief_tooth_pitch", 4.},
        {"buried_top_relief_wall_rim", 1.}});
    Print normal, relieved;
    Test::init_and_process_print({make_cube(40., 30., 3.)}, normal, config);
    // Buried mode must override stale cosmetic-only settings, leaving the cap
    // continuous even when opening a project that previously cut exposed tops.
    config.set_deserialize_strict({{"buried_top_relief", true}, {"cosmetic_top_relief", true}});
    Test::init_and_process_print({make_cube(40., 30., 3.)}, relieved, config);
    const auto &a = normal.objects().front()->layers();
    const auto &b = relieved.objects().front()->layers();
    REQUIRE(a.size() == b.size());
    size_t changed = 0;
    for (size_t i = 0; i < a.size(); ++i) {
        const LayerRegion &before = *a[i]->regions().front();
        const LayerRegion &after = *b[i]->regions().front();
        CHECK(relief_paths(before.perimeters) == relief_paths(after.perimeters));
        const bool differs = relief_paths(before.fills) != relief_paths(after.fills);
        if (i + 3 >= a.size())
            CHECK_FALSE(differs);
        if (differs) {
            ++changed;
            CHECK(a.back()->print_z - a[i]->print_z <= 0.8 + EPSILON);
            CHECK(before.fill_surfaces.has(stInternalSolid));
            CHECK_FALSE(before.fill_surfaces.has(stTop));
            CHECK_FALSE(before.fill_surfaces.has(stBottomBridge));
            CHECK(area(union_ex(after.fills.polygons_covered_by_width())) <
                  area(union_ex(before.fills.polygons_covered_by_width())));
        }
    }
    CHECK(changed >= 1);
    CHECK(relief_paths(a.back()->regions().front()->fills) == relief_paths(b.back()->regions().front()->fills));
    CHECK(relief_paths(a.front()->regions().front()->fills) == relief_paths(b.front()->regions().front()->fills));
}

TEST_CASE("Buried relief settings reslice and preserve ironing on the smooth cap", "[Fill][BuriedTopRelief]")
{
    DynamicPrintConfig config = cosmetic_relief_config(false);
    config.set_deserialize_strict({{"top_shell_layers", 5}, {"ironing_type", "top"}});
    CHECK_FALSE(config.opt_bool("buried_top_relief"));
    Model model;
    Print print;
    Test::init_print({make_cube(40., 30., 3.)}, print, model, config);
    print.process();
    const auto top = relief_paths(print.objects().front()->layers().back()->regions().front()->fills);
    size_t ironing = 0;
    for (const ExtrusionEntity *entity : print.objects().front()->layers().back()->regions().front()->fills.flatten().entities)
        ironing += entity->role() == erIroning;
    REQUIRE(ironing > 0);
    const std::vector<std::pair<std::string, std::string>> changes = {
        {"buried_top_relief", "1"}, {"buried_top_relief_depth", "0.6"},
        {"buried_top_relief_tooth_depth", "2"}, {"buried_top_relief_tooth_pitch", "6"},
        {"buried_top_relief_wall_rim", "1.5"}, {"cosmetic_top_relief_gap", "0.3"},
        {"cosmetic_top_relief_spacing", "8"}, {"buried_top_relief", "0"}
    };
    for (const auto &[key, value] : changes) {
        CAPTURE(key, value);
        config.set_deserialize_strict({{key, value}});
        print.apply(model, config);
        CHECK(print.objects().front()->is_step_done(posPerimeters));
        CHECK_FALSE(print.objects().front()->is_step_done(posInfill));
        print.process();
        CHECK(relief_paths(print.objects().front()->layers().back()->regions().front()->fills) == top);
    }
}

TEST_CASE("Buried relief skips roofs with too few shell layers", "[Fill][BuriedTopRelief]")
{
    const int shells = GENERATE(1, 2, 3);
    DynamicPrintConfig config = cosmetic_relief_config(false);
    config.set_deserialize_strict({{"top_shell_layers", shells}});
    Print normal, relieved;
    Test::init_and_process_print({make_cube(40., 30., 2.)}, normal, config);
    config.set_deserialize_strict({{"buried_top_relief", true}});
    Test::init_and_process_print({make_cube(40., 30., 2.)}, relieved, config);
    const auto &a = normal.objects().front()->layers();
    const auto &b = relieved.objects().front()->layers();
    REQUIRE(a.size() == b.size());
    for (size_t i = 0; i < a.size(); ++i)
        CHECK(relief_paths(a[i]->regions().front()->fills) == relief_paths(b[i]->regions().front()->fills));
}

// Manual coverage for user projects, which are not distributed with the tests.
TEST_CASE("Buried relief in a supplied project preserves visible tops and perimeters", "[Fill][.BuriedReliefProject]")
{
    const char *path = std::getenv("ORCA_RELIEF_PROJECT");
    if (path == nullptr) SKIP("Set ORCA_RELIEF_PROJECT to a 3MF with a broad solid top");
    ScopedSlic3rTemporaryDir temporary_dir("buried_relief_project");
    DynamicPrintConfig imported;
    ConfigSubstitutionContext substitutions{ForwardCompatibilitySubstitutionRule::Enable};
    PlateDataPtrs plates;
    std::vector<Preset *> presets;
    bool is_bbl = false;
    Semver version;
    auto model = Model::read_from_file(path, &imported, &substitutions,
        LoadStrategy::LoadModel | LoadStrategy::LoadConfig | LoadStrategy::AddDefaultInstances,
        &plates, &presets, &is_bbl, &version);
    release_PlateData_list(plates);
    for (Preset *preset : presets) delete preset;
    auto config = DynamicPrintConfig::full_print_config();
    config.apply(imported);
    config.set_deserialize_strict({{"buried_top_relief", false}, {"cosmetic_top_relief", false}});
    Print normal, relieved;
    normal.apply(model, config);
    normal.process();
    config.set_deserialize_strict({{"buried_top_relief", true}});
    relieved.apply(model, config);
    relieved.process();
    REQUIRE(normal.objects().size() == relieved.objects().size());
    size_t changed = 0, caps = 0;
    auto top_paths = [](const ExtrusionEntityCollection &fills) {
        Polylines paths;
        for (const ExtrusionEntity *entity : fills.flatten().entities)
            if (entity->role() == erTopSolidInfill || entity->role() == erIroning)
                entity->collect_polylines(paths);
        std::vector<Points> points;
        for (const Polyline &line : paths) points.push_back(line.points);
        return points;
    };
    for (size_t o = 0; o < normal.objects().size(); ++o) {
        const auto &a = normal.objects()[o]->layers();
        const auto &b = relieved.objects()[o]->layers();
        REQUIRE(a.size() == b.size());
        for (size_t z = 0; z < a.size(); ++z) {
            REQUIRE(a[z]->regions().size() == b[z]->regions().size());
            for (size_t r = 0; r < a[z]->regions().size(); ++r) {
                CAPTURE(o, z, r);
                const LayerRegion &before = *a[z]->regions()[r], &after = *b[z]->regions()[r];
                CHECK(relief_paths(before.perimeters) == relief_paths(after.perimeters));
                CHECK(top_paths(before.fills) == top_paths(after.fills));
                caps += !top_paths(before.fills).empty();
                if (relief_paths(before.fills) != relief_paths(after.fills)) {
                    CHECK(before.fill_surfaces.has(stInternalSolid));
                    ++changed;
                }
            }
        }
    }
    INFO("Changed buried layer-regions: " << changed << "; preserved top layer-regions: " << caps);
    CHECK(changed > 0);
    CHECK(caps > 0);
}

TEST_CASE("Temperature tower arc bridges retain coherent supported courses", "[Fill][ArcOverhang][Tower]")
{
    TriangleMesh tower;
    const std::string path = std::string(TEST_DATA_DIR) + "/../../resources/calib/temperature_tower/temperature_tower.drc";
    REQUIRE(load_drc(path.c_str(), &tower));
    // Each block repeats the bridge geometry; retain the first complete bridge.
    indexed_triangle_set lower;
    cut_mesh(tower.its, 10.f - float(EPSILON), nullptr, &lower);
    const auto bridge_density = GENERATE("50%", "100%");
    Print print;
    Test::init_and_process_print({TriangleMesh(std::move(lower))}, print, {
        {"arc_overhang_enabled", "1"}, {"arc_overhang_recursive_fill", "1"},
        {"arc_overhang_bridge_distance", "0"}, {"arc_overhang_min_overhang_distance", "0"},
        {"enable_support", "0"}, {"layer_height", "0.2"},
        {"nozzle_diameter", "0.4"}, {"inner_wall_line_width", "0.45"},
        {"resolution", "0.01"}, {"arc_overhang_overlap", "0"},
        {"bridge_density", bridge_density}
    });
    size_t count = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        size_t arcs = 0, short_arcs = 0;
        double length = 0.;
        Polygons covered;
        ExPolygons bridges;
        for (const LayerRegion *region : layer->regions()) {
            region->perimeters.polygons_covered_by_width(covered, 0.f);
            for (const Surface &surface : region->fill_surfaces.surfaces)
                if (surface.surface_type == stBottomBridge) bridges.push_back(surface.expolygon);
            const auto flattened = region->fills.flatten();
            for (const ExtrusionEntity *entity : flattened.entities) {
                entity->polygons_covered_by_width(covered, 0.f);
                if (entity->role() == erArcOverhang || entity->role() == erArcBridge) {
                    CHECK_THAT(entity->min_mm3_per_mm(), Catch::Matchers::WithinRel(M_PI * 0.45 * 0.45 / 4., 1e-5));
                    ++arcs;
                    length += unscale<double>(entity->length());
                    if (entity->length() < scale_(2.)) ++short_arcs;
                }
            }
        }
        if (arcs) {
            CAPTURE(bridge_density, layer->print_z, arcs, short_arcs, length);
            // Long courses must dominate, not a mosaic of nozzle-scale restarts.
            CHECK(length / arcs > 6. * 0.45);
            CHECK(short_arcs < 2. * arcs / 3.);
            bridges = union_ex(bridges);
            const auto total_area = [](const ExPolygons &regions) {
                return std::accumulate(regions.begin(), regions.end(), 0.,
                    [](double sum, const ExPolygon &region) { return sum + std::abs(region.area()); });
            };
            const double target_area = total_area(bridges);
            REQUIRE(target_area > 0.);
            const ExPolygons holes = diff_ex(bridges, union_ex(covered));
            if (const char *diagnostic = std::getenv("ORCA_ARC_REGRESSION_SVG")) {
                SVG svg(diagnostic, get_extents(bridges));
                svg.draw(bridges, "white");
                svg.draw(union_ex(covered), "blue");
                svg.draw(holes, "red");
            }
            const double missing_area = total_area(holes);
            CHECK(missing_area < 0.05 * target_area);
        }
        count += arcs;
    }
    REQUIRE(count > 0);
}

TEST_CASE("External bridge overlap matches the equivalent density including fitted strand flow", "[Fill][BridgeOverlap]")
{
    auto bridge_paths = [](double overlap, double density) {
        Print print;
        Test::init_and_process_print({Test::TestMesh::bridge}, print, {
            {"bridge_line_overlap", overlap}, {"bridge_density", density},
            {"arc_overhang_enabled", false}, {"thick_bridges", true},
            {"bridge_flow", 1.}, {"enable_support", false}
        });
        double length = 0., volume = 0.;
        for (const Layer *layer : print.objects().front()->layers())
            for (const LayerRegion *region : layer->regions()) {
                const auto paths = region->fills.flatten();
                for (const ExtrusionEntity *entity : paths.entities)
                    if (entity->role() == erBridgeInfill) {
                        length += entity->length();
                        volume += entity->total_volume();
                    }
            }
        return std::make_pair(length, volume);
    };
    const auto normal = bridge_paths(0., 100.);
    const auto overlap = bridge_paths(20., 100.);
    const auto density = bridge_paths(0., 125.);
    const auto override_density = bridge_paths(20., 50.);
    REQUIRE(normal.first > 0.);
    CHECK(overlap.first > normal.first);
    CHECK_THAT(overlap.first, Catch::Matchers::WithinAbs(density.first, 1e-6));
    CHECK_THAT(overlap.first, Catch::Matchers::WithinAbs(override_density.first, 1e-6));
    // Bridge fitting can narrow the lines to fit one more strand. Match the
    // fitted 125% reference, not the unrelated 100% line count and diameter.
    CHECK_THAT(overlap.second, Catch::Matchers::WithinAbs(density.second, 1e-6));
    CHECK_THAT(overlap.second, Catch::Matchers::WithinAbs(override_density.second, 1e-6));
}

TEST_CASE("Non-planar candidate marking preserves wall direction and rejected brick geometry",
          "[Fill][NonplanarSurface][CandidateWallGraph][Regression]")
{
    const std::string container = GENERATE(std::string("path"),
        std::string("multipath"), std::string("loop"));
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "nonplanar_top_surface"},
        {"nonplanar_top_surface", true}, {"nonplanar_top_surface_min_height", 0.001},
        {"nonplanar_top_surface_resolution", 0.1}
    });
    Layer &layer = const_cast<Layer &>(*print.objects().front()->layers().front());
    LayerRegion &region = *layer.regions().front();
    region.fills.clear();
    region.perimeters.clear();
    const Flow flow(0.45f, 0.2f, 0.4f);
    ExtrusionPath first(erPerimeter, flow.mm3_per_mm(), flow.width(), flow.height());
    first.inset_idx = 1;
    first.staggered_perimeter = true;
    first.z_contoured = true;
    first.polyline.points = {
        Point3(scale_(0.2), scale_(0.2), scale_(0.1)),
        Point3(scale_(1.8), scale_(0.2), scale_(0.1)),
        Point3(scale_(1.8), scale_(1.8), scale_(0.1))};
    ExtrusionPath second(first);
    second.polyline.points = {first.last_point3(),
        Point3(scale_(0.2), scale_(1.8), scale_(0.1))};
    if (container == "loop")
        second.polyline.points.push_back(first.first_point3());
    if (container == "path")
        region.perimeters.entities.push_back(first.clone());
    else if (container == "multipath") {
        auto *chain = new ExtrusionMultiPath(ExtrusionPaths{first, second});
        chain->inset_idx = 1;
        region.perimeters.entities.push_back(chain);
    } else {
        auto *loop = new ExtrusionLoop(ExtrusionPaths{first, second});
        loop->inset_idx = 1;
        region.perimeters.entities.push_back(loop);
    }
    indexed_triangle_set triangles;
    triangles.vertices = {Vec3f(0, 0, 0.24f), Vec3f(2, 0, 0.28f),
                          Vec3f(2, 2, 0.28f), Vec3f(0, 2, 0.24f)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    const TriangleMesh surface_mesh(triangles);
    sla::IndexedMesh surface(surface_mesh);
    surface.ground_level_offset(-surface.ground_level());
    layer.make_nonplanar_top_surfaces(surface, {{1, 1}}, {});
    REQUIRE(region.perimeters.entities.size() == 1);
    if (container == "loop") {
        const auto *loop = dynamic_cast<const ExtrusionLoop *>(region.perimeters.entities.front());
        REQUIRE(loop != nullptr);
        REQUIRE(loop->paths.size() == 2);
        CHECK(loop->paths[0].nonplanar_surface);
        CHECK(loop->paths[1].nonplanar_surface);
        CHECK(loop->paths[0].last_point3() == loop->paths[1].first_point3());
        CHECK(loop->paths[1].last_point3() == loop->paths[0].first_point3());
    } else {
        const ExtrusionPath *restored = nullptr;
        if (container == "path")
            restored = dynamic_cast<const ExtrusionPath *>(region.perimeters.entities.front());
        else {
            const auto *chain = dynamic_cast<const ExtrusionMultiPath *>(region.perimeters.entities.front());
            REQUIRE(chain != nullptr);
            REQUIRE(chain->paths.size() == 2);
            CHECK(chain->paths[1].polyline.points == second.polyline.points);
            restored = &chain->paths.front();
        }
        REQUIRE(restored != nullptr);
        CHECK(restored->polyline.points == first.polyline.points);
        CHECK(restored->staggered_perimeter);
        CHECK(restored->z_contoured);
        CHECK_FALSE(restored->nonplanar_surface);
        CHECK_THAT(restored->mm3_per_mm, Catch::Matchers::WithinAbs(first.mm3_per_mm, 1e-9));
        CHECK_THAT(restored->height, Catch::Matchers::WithinAbs(first.height, 1e-6));
    }
}

TEST_CASE("Source-course projection uses print-space heights for translated meshes",
          "[Fill][NonplanarSurface][SourceCourseProjection][Regression]")
{
    const double mesh_shift = GENERATE(-24., 0., 100.);
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"nonplanar_top_surface_resolution", 0.2}
    });
    Layer &layer = const_cast<Layer &>(*print.objects().front()->layers().front());
    LayerRegion &region = *layer.regions().front();
    region.fills.clear();
    const Flow flow(0.45f, 0.2f, 0.4f);
    ExtrusionPath source(erSolidInfill, flow.mm3_per_mm(), flow.width(), flow.height());
    source.polyline = Polyline3(Points3{
        Point3(scale_(1.), scale_(1.), scale_(0.)),
        Point3(scale_(9.), scale_(1.), scale_(0.))});
    region.fills.entities.push_back(source.clone());

    indexed_triangle_set triangles;
    triangles.vertices = {Vec3f(0, 0, mesh_shift + 2.), Vec3f(10, 0, mesh_shift + 3.),
                          Vec3f(10, 10, mesh_shift + 3.), Vec3f(0, 10, mesh_shift + 2.)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    TriangleMesh surface(triangles);
    sla::IndexedMesh indexed(surface);
    indexed.ground_level_offset(mesh_shift - indexed.ground_level());
    const ExPolygons domain{ExPolygon(Polygon(Points{
        Point(scale_(0.), scale_(0.)), Point(scale_(10.), scale_(0.)),
        Point(scale_(10.), scale_(10.)), Point(scale_(0.), scale_(10.))}))};
    const double destination_z = 3.;
    ExtrusionEntityCollection projected;
    projected.entities = project_nonplanar_source_course(
        region, indexed, domain, {1, 1}, domain, destination_z, 4.);
    REQUIRE(projected.entities.size() == 1);
    const auto *path = dynamic_cast<const ExtrusionPath *>(projected.entities.front());
    REQUIRE(path != nullptr);
    REQUIRE(path->polyline.points.size() >= 2);
    CHECK(path->role() == erTopSolidInfill);
    CHECK_THAT(path->width, Catch::Matchers::WithinAbs(source.width, 1e-6));
    CHECK_THAT(path->mm3_per_mm, Catch::Matchers::WithinAbs(source.mm3_per_mm, 1e-9));
    CHECK_THAT(unscale<double>(path->polyline.to_polyline().length()),
               Catch::Matchers::WithinAbs(8., 1e-5));
    for (const Point3 &point : path->polyline.points) {
        CHECK_THAT(destination_z + unscale_(point.z()),
                   Catch::Matchers::WithinAbs(2. + 0.1 * unscale_(point.x()), 1e-5));
        CHECK_THAT(unscale_(point.y()), Catch::Matchers::WithinAbs(1., 1e-5));
    }
    // Converting coordinate spaces must not relax the physical reach limit.
    ExtrusionEntityCollection out_of_reach;
    out_of_reach.entities = project_nonplanar_source_course(
        region, indexed, domain, {1, 1}, domain, destination_z, 0.1);
    CHECK(out_of_reach.empty());
}

TEST_CASE("Native solid courses fill their own roof domain without a source raster",
          "[Fill][NonplanarSurface][NativeSolidCourse]")
{
    const std::string pattern = GENERATE(std::string("rectilinear"), std::string("monotonic"));
    Print print;
    Test::init_and_process_print({make_cube(12., 12., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"nonplanar_top_surface_resolution", 0.2},
        {"internal_solid_infill_pattern", pattern}, {"solid_infill_direction", 0.}
    });
    LayerRegion &region = *print.objects().front()->layers().front()->regions().front();
    region.fills.clear();
    indexed_triangle_set triangles;
    triangles.vertices = {Vec3f(0, 0, 2), Vec3f(10, 0, 3),
                          Vec3f(10, 10, 3), Vec3f(0, 10, 2)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    TriangleMesh surface(triangles);
    sla::IndexedMesh mesh(surface);
    mesh.ground_level_offset(-mesh.ground_level());
    const ExPolygons domain{ExPolygon(Polygon(Points{
        Point(scale_(0.), scale_(0.)), Point(scale_(10.), scale_(0.)),
        Point(scale_(10.), scale_(10.)), Point(scale_(0.), scale_(10.))}))};
    const NonplanarCourseProjection course{{3., 1.}, 3.};
    bool complete = false;
    ExtrusionEntityCollection generated;
    generated.entities = generate_nonplanar_solid_course(region, mesh, domain, {1, 1},
        domain, course, 3., 4., 0.2, 1, false, complete);
    REQUIRE(complete);
    REQUIRE_FALSE(generated.empty());
    CHECK(region.fills.empty());
    Polygons deposited;
    for (const ExtrusionEntity *entity : generated.entities) {
        CHECK(entity->role() == erSolidInfill);
        entity->polygons_covered_by_width(deposited, 0.f);
        const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
        REQUIRE(path != nullptr);
        for (const Point3 &point : path->polyline.points)
            CHECK_THAT(3. + unscale_(point.z()),
                Catch::Matchers::WithinAbs(2. + 0.1 * unscale_(point.x()), 0.005));
    }
    // The interior must have no missing scanline; edge rounding belongs to
    // wall/skin ownership rather than an invented square nozzle footprint.
    const Flow flow = region.flow(frSolidInfill, 0.2);
    CHECK(diff_ex(offset_ex(domain, -flow.scaled_width()), union_ex(deposited),
        ApplySafetyOffset::Yes).empty());
    generated.clear();
    generated.entities = generate_nonplanar_solid_course(region, mesh, domain, {1, 1},
        domain, course, 3., 0.1, 0.2, 1, false, complete);
    CHECK_FALSE(complete);
    CHECK(generated.empty());
}

TEST_CASE("Source-course projection does not turn failed scanlines into isolated fragments",
          "[Fill][NonplanarSurface][SourceCourseProjection][Regression]")
{
    const bool reverse = GENERATE(false, true);
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"nonplanar_top_surface_resolution", 0.2}
    });
    LayerRegion &region = *print.objects().front()->layers().front()->regions().front();
    region.fills.clear();
    const Flow flow(0.45f, 0.2f, 0.4f);
    ExtrusionPath source(erSolidInfill, flow.mm3_per_mm(), flow.width(), flow.height());
    // Both ends are reachable but the connected scanline leaves the reach
    // envelope in the middle. Neither surviving end may become a new path.
    source.polyline = Polyline3(Points3{
        Point3(scale_(1.), scale_(1.), scale_(0.)),
        // A native corner below the former 0.005 mm simplification threshold
        // must not disappear merely because its course acquires a Z field.
        Point3(scale_(5.), scale_(1.001), scale_(0.)),
        Point3(scale_(9.), scale_(1.), scale_(0.)),
        Point3(scale_(9.), scale_(2.), scale_(0.)), Point3(scale_(1.), scale_(2.), scale_(0.))});
    if (reverse)
        source.polyline.reverse();
    region.fills.entities.push_back(source.clone());

    indexed_triangle_set triangles;
    triangles.vertices = {Vec3f(0, 0, 2), Vec3f(10, 0, 3),
                          Vec3f(10, 10, 3), Vec3f(0, 10, 2)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    TriangleMesh surface(triangles);
    sla::IndexedMesh mesh(surface);
    mesh.ground_level_offset(-mesh.ground_level());
    const ExPolygons domain{ExPolygon(Polygon(Points{
        Point(scale_(0.), scale_(0.)), Point(scale_(10.), scale_(0.)),
        Point(scale_(10.), scale_(10.)), Point(scale_(0.), scale_(10.))}))};
    ExtrusionEntityCollection rejected;
    rejected.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 2.3);
    CHECK(rejected.empty());
    REQUIRE(region.fills.entities.size() == 1);
    CHECK(region.fills.entities.front()->first_point() == source.first_point());
    CHECK(region.fills.entities.front()->last_point() == source.last_point());

    // The same line is retained whole when every sample is reachable.
    ExtrusionEntityCollection accepted;
    accepted.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 4.);
    REQUIRE(accepted.entities.size() == 1);
    CHECK(accepted.entities.front()->first_point() == source.first_point());
    CHECK(accepted.entities.front()->last_point() == source.last_point());

    ExtrusionPath neighbor(source);
    neighbor.polyline = Polyline3(Points3{
        Point3(scale_(1.), scale_(3.), scale_(0.)),
        Point3(scale_(2.), scale_(3.), scale_(0.))});
    region.fills.entities.push_back(neighbor.clone());
    ExtrusionEntityCollection mixed;
    mixed.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 2.3);
    REQUIRE(mixed.entities.size() == 1);
    CHECK(mixed.entities.front()->first_point() == neighbor.first_point());
    CHECK(mixed.entities.front()->last_point() == neighbor.last_point());
    // A complete structural course cannot silently lose the inaccessible
    // scanline while keeping a neighboring row. This differs from optional
    // finishing-fragment discovery above.
    const NonplanarCourseProjection course{{3., 1.}, 3.};
    ExtrusionEntityCollection native;
    bool projection_complete = true;
    native.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 2.3, &course, &projection_complete);
    CHECK(native.empty());
    CHECK_FALSE(projection_complete);
    native.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 4., &course, &projection_complete);
    CHECK(projection_complete);
    REQUIRE(native.entities.size() == 2);
    const auto *native_path = dynamic_cast<const ExtrusionPath *>(native.entities.front());
    REQUIRE(native_path != nullptr);
    auto next_vertex = native_path->polyline.points.begin();
    for (const Point3 &vertex : source.polyline.points) {
        next_vertex = std::find_if(next_vertex, native_path->polyline.points.end(),
            [&](const Point3 &point) { return point.to_point() == vertex.to_point(); });
        REQUIRE(next_vertex != native_path->polyline.points.end());
        ++next_vertex;
    }
}

TEST_CASE("Native course projection preserves infill roles and follows its own height field",
          "[Fill][NonplanarSurface][SourceCourseProjection][Regression]")
{
    const ExtrusionRole role = GENERATE(erInternalInfill, erSolidInfill,
        erInternalBridgeInfill, erTopSolidInfill);
    const double blend = GENERATE(0., 0.25, 1.);
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"nonplanar_top_surface_resolution", 0.2}
    });
    LayerRegion &region = *print.objects().front()->layers().front()->regions().front();
    region.fills.clear();
    const Flow flow(0.45f, 0.2f, 0.4f);
    ExtrusionPath source(role, flow.mm3_per_mm(), flow.width(), flow.height());
    source.polyline = Polyline3(Points3{
        Point3(scale_(1.), scale_(1.), scale_(0.)),
        Point3(scale_(5.), scale_(1.), scale_(0.)),
        Point3(scale_(5.), scale_(8.), scale_(0.))});
    region.fills.entities.push_back(source.clone());
    indexed_triangle_set triangles;
    triangles.vertices = {Vec3f(0, 0, 2), Vec3f(10, 0, 3),
                          Vec3f(10, 10, 3), Vec3f(0, 10, 2)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    TriangleMesh surface(triangles);
    sla::IndexedMesh mesh(surface);
    mesh.ground_level_offset(-mesh.ground_level());
    const ExPolygons domain{ExPolygon(Polygon(Points{
        Point(scale_(0.), scale_(0.)), Point(scale_(10.), scale_(0.)),
        Point(scale_(10.), scale_(10.)), Point(scale_(0.), scale_(10.))}))};
    const NonplanarCourseProjection course{{0.2 + blend * 2.8, blend}, 3.};
    ExtrusionEntityCollection projected;
    projected.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, 3., 3., &course);
    REQUIRE(projected.entities.size() == 1);
    const auto *path = dynamic_cast<const ExtrusionPath *>(projected.entities.front());
    REQUIRE(path != nullptr);
    CHECK(path->role() == role);
    CHECK(path->first_point() == source.first_point());
    CHECK(path->last_point() == source.last_point());
    CHECK_THAT(path->polyline.to_polyline().length(),
        Catch::Matchers::WithinAbs(source.polyline.to_polyline().length(), scale_(0.00001)));
    CHECK_THAT(path->mm3_per_mm, Catch::Matchers::WithinAbs(source.mm3_per_mm, 1e-9));
    CHECK_FALSE(path->nonplanar_clearance_validated);
    CHECK(path->nonplanar_transition == (blend < 1.));
    for (const Point3 &point : path->polyline.points)
        CHECK_THAT(3. + unscale_(point.z()), Catch::Matchers::WithinAbs(
            0.2 + blend * (2. + 0.1 * unscale_(point.x()) - 0.2), 1e-5));
}

TEST_CASE("Native course projection retains sparse patterns instead of repeating the top raster",
          "[Fill][NonplanarSurface][SourceCourseProjection][Regression]")
{
    const std::string pattern = GENERATE(std::string("rectilinear"), std::string("gyroid"));
    Print print;
    Test::init_and_process_print({make_cube(20., 20., 6.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"nonplanar_top_surface_resolution", 0.2},
        {"sparse_infill_pattern", pattern}, {"sparse_infill_density", "15%"},
        {"top_shell_layers", 3}, {"bottom_shell_layers", 3},
        {"top_shell_thickness", 0.6}, {"bottom_shell_thickness", 0.6},
        {"wall_loops", 2}
    });
    const Layer &layer = *print.objects().front()->layers()[10];
    LayerRegion &region = *layer.regions().front();
    const Polylines source = region.fills.as_polylines();
    REQUIRE_FALSE(source.empty());
    BoundingBox bounds = get_extents(layer.lslices);
    bounds.offset(scale_(1.));
    const Vec2d lo = unscale(bounds.min), hi = unscale(bounds.max);
    const double z = layer.print_z;
    indexed_triangle_set triangles;
    triangles.vertices = {
        Vec3f(lo.x(), lo.y(), z + 0.6), Vec3f(hi.x(), lo.y(), z + 1.),
        Vec3f(hi.x(), hi.y(), z + 1.), Vec3f(lo.x(), hi.y(), z + 0.6)};
    triangles.indices = {Vec3i32(0, 1, 2), Vec3i32(0, 2, 3)};
    TriangleMesh surface(triangles);
    sla::IndexedMesh mesh(surface);
    mesh.ground_level_offset(-mesh.ground_level());
    const ExPolygons domain{ExPolygon(bounds.polygon())};
    const NonplanarCourseProjection course{{z + 0.5, 0.5}, z + 1.};
    ExtrusionEntityCollection projected;
    projected.entities = project_nonplanar_source_course(
        region, mesh, domain, {1, 1}, domain, z, 1., &course);
    REQUIRE_FALSE(projected.empty());
    for (const ExtrusionEntity *entity : projected.entities) {
        CHECK(entity->role() == erInternalInfill);
        const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
        REQUIRE(path != nullptr);
        CHECK_FALSE(path->nonplanar_clearance_validated);
    }
    double source_length = 0., projected_length = 0.;
    for (const Polyline &line : source)
        source_length += line.length();
    for (const Polyline &line : projected.as_polylines())
        projected_length += line.length();
    CHECK_THAT(projected_length, Catch::Matchers::WithinRel(source_length, 0.001));
    // The source fill is neither consumed nor replaced during candidate projection.
    CHECK(region.fills.as_polylines() == source);
}

TEST_CASE("Native non-planar foundations reject raised neighboring brick paths",
          "[Fill][NonplanarSurface][NativeFoundation][Regression]")
{
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"perimeter_layering", "standard"}
    });
    const Layer *layer = print.objects().front()->layers().front();
    LayerRegion &foundation = *layer->regions().front();
    foundation.perimeters.clear();
    foundation.fills.clear();
    ExtrusionPath base(erBridgeInfill, 0.08, 0.4, 0.2);
    base.polyline.points = {Point3(scale_(0.), scale_(0.), scale_(0.)),
                           Point3(scale_(1.), scale_(0.), scale_(0.))};
    foundation.fills.entities.push_back(base.clone());
    ExtrusionPath first(base);
    first.set_extrusion_role(erSolidInfill);
    first.height = 0.08;
    for (Point3 &point : first.polyline.points)
        point.z() = scale_(0.08);
    const ExtrusionEntitiesPtr course{&first}; // Borrowed, no owning collection.
    CHECK(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));

    ExtrusionPath brick(base);
    brick.set_extrusion_role(erPerimeter);
    brick.staggered_perimeter = true;
    for (Point3 &point : brick.polyline.points)
        point.z() = scale_(0.1);
    foundation.perimeters.entities.push_back(brick.clone());
    // The flat bridge still supplies contact, but the raised wall would
    // intersect the first angled course. It cannot be filtered out as support.
    CHECK_FALSE(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));
}

TEST_CASE("Native flat foundations support continuously varying first-course thickness",
          "[Fill][NonplanarSurface][NativeFoundation][Regression]")
{
    Print print;
    Test::init_and_process_print({make_cube(2., 2., 1.)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"perimeter_layering", "standard"}
    });
    const Layer *layer = print.objects().front()->layers().front();
    LayerRegion &foundation = *layer->regions().front();
    foundation.perimeters.clear();
    foundation.fills.clear();
    ExtrusionPath base(erSolidInfill, 0.08, 0.4, 0.2);
    base.polyline.points = {Point3(0, 0, 0), Point3(scale_(8.), scale_(0.), scale_(0.))};
    foundation.fills.entities.push_back(base.clone());
    ExtrusionPath ramp(base);
    ramp.polyline.points.front().z() = scale_(0.08);
    ramp.polyline.points.back().z() = scale_(0.28);
    const ExtrusionEntitiesPtr course{&ramp};
    CHECK(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));
    ramp.reverse();
    CHECK(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));
    // Local thickness limits and lateral bonding remain required.
    ramp.polyline.points.front().z() = scale_(0.31);
    CHECK_FALSE(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));
    ramp.polyline.points.front().z() = scale_(0.28);
    for (Point3 &point : ramp.polyline.points)
        point.y() = scale_(0.8);
    CHECK_FALSE(native_foundation_supports_course(course, foundation,
        layer->print_z, layer->print_z, 0.07, 0.3));
}

TEST_CASE("First non-planar courses use only printed foundations at the matching parent inset",
          "[Fill][NonplanarSurface][NonplanarFoundation][Regression]")
{
    const bool future_foundation = GENERATE(false, true);
    const bool contoured_foundation = GENERATE(false, true);
    const unsigned int foundation_inset = GENERATE(1u, 2u);
    const double gap = GENERATE(0.25, 0.35);
    CAPTURE(future_foundation, contoured_foundation, foundation_inset, gap);
    Print print;
    const TriangleMesh mesh = make_cube(2., 2., 1.);
    Test::init_and_process_print({mesh}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"max_layer_height", "0.3"}, {"nozzle_diameter", "0.4"},
        {"top_surface_z_mode", "disabled"}, {"perimeter_layering", "standard"}
    });
    std::vector<Layer *> layers;
    for (Layer *layer : print.objects().front()->layers())
        layers.push_back(layer);
    REQUIRE(layers.size() >= 3);
    for (Layer *layer : layers)
        for (LayerRegion *region : layer->regions()) {
            region->perimeters.clear();
            region->fills.clear();
        }
    const Flow flow(0.45f, 0.2f, 0.4f);
    const auto wall_path = [&](double z) {
        Points3 points;
        for (const Vec2d &xy : {Vec2d(0.5, 0.5), Vec2d(1.5, 0.5),
                                Vec2d(1.5, 1.5), Vec2d(0.5, 1.5), Vec2d(0.5, 0.5)})
            points.emplace_back(scale_(xy.x()), scale_(xy.y()),
                scale_(z + (contoured_foundation ? 0.02 * (xy.x() - 0.5) : 0.)));
        ExtrusionPath path(erPerimeter, flow.mm3_per_mm(), flow.width(), flow.height());
        path.polyline = Polyline3(std::move(points));
        return path;
    };
    const size_t foundation_owner = future_foundation ? 2 : 0;
    ExtrusionPath foundation = wall_path(0.2 - layers[foundation_owner]->print_z);
    foundation.z_contoured = contoured_foundation;
    auto *base = new ExtrusionLoop(foundation);
    base->inset_idx = foundation_inset; // Native generators may only set the parent inset.
    layers[foundation_owner]->regions().front()->perimeters.entities.push_back(base);

    ExtrusionPath feature = wall_path(0.2 + gap - layers[1]->print_z);
    feature.inset_idx = 1;
    feature.nonplanar_surface = true;
    feature.nonplanar_feature_transition = true;
    feature.nonplanar_feature_course = 1;
    auto *upper = new ExtrusionLoop(feature);
    upper->inset_idx = 1;
    layers[1]->regions().front()->perimeters.entities.push_back(upper);
    // No new surface patches: exercise validation of the existing wall graph.
    consolidate_nonplanar_top_surfaces(layers, sla::IndexedMesh(mesh), {});
    REQUIRE(layers[1]->regions().front()->perimeters.entities.size() == 1);
    const auto *result = dynamic_cast<const ExtrusionLoop *>(
        layers[1]->regions().front()->perimeters.entities.front());
    REQUIRE(result != nullptr);
    REQUIRE(result->paths.size() == 1);
    const auto &path = result->paths.front();
    const double expected_height = !future_foundation && foundation_inset == 1 && gap <= 0.3 ? gap : 0.2;
    CHECK_THAT(path.height, Catch::Matchers::WithinAbs(expected_height, 1e-6));
    CHECK_THAT(path.mm3_per_mm,
        Catch::Matchers::WithinAbs(flow.with_height(expected_height).mm3_per_mm(), 1e-6));
    CHECK(path.polyline.points == feature.polyline.points);
    CHECK(path.inset_idx == 1);
    REQUIRE_FALSE(layers[foundation_owner]->regions().front()->perimeters.empty());
    const auto *support_loop = dynamic_cast<const ExtrusionLoop *>(
        layers[foundation_owner]->regions().front()->perimeters.entities.front());
    REQUIRE(support_loop != nullptr);
    REQUIRE_FALSE(support_loop->paths.empty());
    CHECK(support_loop->paths.front().inset_idx == int(foundation_inset));
    CHECK(support_loop->paths.front().polyline.points == foundation.polyline.points);
}

bool test_if_solid_surface_filled(const ExPolygon& expolygon, double flow_spacing, double angle = 0, double density = 1.0);

static bool print_has_arc_overhang(const Print &print)
{
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                    if (is_arc_fill(entity->role()))
                        return true;
    return false;
}

static std::optional<ExtrusionPath> first_arc_overhang_path(const Print &print)
{
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                    if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                        path != nullptr && is_arc_fill(path->role()) && path->mm3_per_mm > 0.)
                        return *path;
    return std::nullopt;
}

static std::vector<const ExtrusionPath *> test_extrusion_paths(const ExtrusionEntity &entity)
{
    std::vector<const ExtrusionPath *> paths;
    const auto collect = [&](auto &&self, const ExtrusionEntity &item) -> void {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&item))
            paths.push_back(path);
        else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&item))
            for (const ExtrusionPath &path : loop->paths)
                paths.push_back(&path);
        else if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(&item))
            for (const ExtrusionPath &path : multi->paths)
                paths.push_back(&path);
        else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&item))
            for (const ExtrusionEntity *child : collection->entities)
                self(self, *child);
    };
    collect(collect, entity);
    return paths;
}

static std::vector<ExtrusionPath> nonplanar_top_paths(const Print &print)
{
    std::vector<ExtrusionPath> paths;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionPath *path : test_extrusion_paths(region->fills))
                    if (path->nonplanar_surface && path->role() == erTopSolidInfill)
                        paths.push_back(*path);
    return paths;
}

static std::vector<ExtrusionPath> nonplanar_perimeter_paths(const Print &print)
{
    std::vector<ExtrusionPath> paths;
    const auto collect = [&paths](const ExtrusionEntityCollection &collection) {
        for (const ExtrusionEntity *entity : collection.flatten().entities)
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                if (path->nonplanar_surface && is_perimeter(path->role()))
                    paths.push_back(*path);
            } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity)) {
                for (const ExtrusionPath &path : loop->paths)
                    if (path.nonplanar_surface && is_perimeter(path.role()))
                        paths.push_back(path);
            } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity)) {
                for (const ExtrusionPath &path : multipath->paths)
                    if (path.nonplanar_surface && is_perimeter(path.role()))
                        paths.push_back(path);
            }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                collect(region->perimeters);
                collect(region->fills);
            }
    return paths;
}

// A candidate is not necessarily printable. Rejection must preserve a complete
// conventional slice, not merely make the no-crossing assertions vacuously true.
static bool check_rejected_nonplanar_fallback(const Print &print)
{
    if (!nonplanar_top_paths(print).empty() || !nonplanar_perimeter_paths(print).empty())
        return false;
    DynamicPrintConfig config = print.full_print_config();
    // Keep the native wall/solid-layer preparation identical, but exclude all
    // sloped candidates before they can modify paths. Hybrid Z contouring is
    // still exercised by both prints.
    config.set_deserialize_strict({{"nonplanar_top_surface_max_angle", 0.}});
    Print reference;
    reference.apply(print.model(), config);
    reference.process();
    REQUIRE(print.objects().size() == reference.objects().size());
    size_t checked_paths = 0;
    for (size_t object_idx = 0; object_idx < print.objects().size(); ++object_idx) {
        const auto &actual_layers = print.objects()[object_idx]->layers();
        const auto &expected_layers = reference.objects()[object_idx]->layers();
        REQUIRE(actual_layers.size() == expected_layers.size());
        for (size_t layer_idx = 0; layer_idx < actual_layers.size(); ++layer_idx) {
            const Layer &actual = *actual_layers[layer_idx];
            const Layer &expected = *expected_layers[layer_idx];
            CAPTURE(object_idx, layer_idx);
            CHECK_THAT(actual.print_z, Catch::Matchers::WithinAbs(expected.print_z, 1e-6));
            REQUIRE(actual.regions().size() == expected.regions().size());
            for (size_t region_idx = 0; region_idx < actual.regions().size(); ++region_idx) {
                const LayerRegion &a = *actual.regions()[region_idx];
                const LayerRegion &b = *expected.regions()[region_idx];
                for (const auto &[actual_collection, expected_collection] :
                     {std::make_pair(&a.perimeters, &b.perimeters),
                      std::make_pair(&a.fills, &b.fills)}) {
                    const auto paths = test_extrusion_paths(*actual_collection);
                    const auto expected_paths = test_extrusion_paths(*expected_collection);
                    REQUIRE(paths.size() == expected_paths.size());
                    for (size_t path_idx = 0; path_idx < paths.size(); ++path_idx) {
                        const ExtrusionPath &path = *paths[path_idx];
                        const ExtrusionPath &expected_path = *expected_paths[path_idx];
                        CHECK(path.polyline.points == expected_path.polyline.points);
                        CHECK(path.role() == expected_path.role());
                        CHECK_THAT(path.width, Catch::Matchers::WithinAbs(expected_path.width, 1e-6));
                        CHECK_THAT(path.height, Catch::Matchers::WithinAbs(expected_path.height, 1e-6));
                        CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinAbs(expected_path.mm3_per_mm, 1e-6));
                        ++checked_paths;
                    }
                }
            }
        }
    }
    REQUIRE(checked_paths > 0);
    return true;
}

static bool has_variable_z_nonplanar_path(const ExtrusionEntity &entity)
{
    const auto variable_path = [](const ExtrusionPath &path) {
        if (!path.nonplanar_surface || path.polyline.points.empty())
            return false;
        const auto [minimum, maximum] = std::minmax_element(
            path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &left, const Point3 &right) {
                return left.z() < right.z();
            });
        return maximum->z() - minimum->z() >= scale_(0.001);
    };
    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
        return variable_path(*path);
    if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
        return std::any_of(
            multipath->paths.begin(), multipath->paths.end(), variable_path);
    if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
        return std::any_of(loop->paths.begin(), loop->paths.end(), variable_path);
    if (const auto *collection =
            dynamic_cast<const ExtrusionEntityCollection *>(&entity))
        return std::any_of(
            collection->entities.begin(), collection->entities.end(),
            [](const ExtrusionEntity *child) {
                return has_variable_z_nonplanar_path(*child);
            });
    return false;
}

static bool has_connected_nonplanar_wall_loop(const Print &print)
{
    const auto connected = [](const ExtrusionPaths &paths) {
        if (paths.empty() || paths.front().first_point3() != paths.back().last_point3())
            return false;
        bool has_nonplanar = false;
        for (size_t idx = 0; idx < paths.size(); ++idx) {
            if (!is_perimeter(paths[idx].role()))
                return false;
            has_nonplanar |= paths[idx].nonplanar_surface;
            if (idx > 0 && paths[idx - 1].last_point3() != paths[idx].first_point3())
                return false;
        }
        return has_nonplanar;
    };
    const auto inspect = [&](auto &&self, const ExtrusionEntity &entity) -> bool {
        if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            return connected(loop->paths);
        if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
            return connected(multipath->paths);
        if (const auto *collection =
                dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            return std::any_of(collection->entities.begin(), collection->entities.end(),
                [&](const ExtrusionEntity *child) { return self(self, *child); });
        return false;
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                if (std::any_of(region->perimeters.entities.begin(),
                        region->perimeters.entities.end(),
                        [&](const ExtrusionEntity *entity) {
                            return inspect(inspect, *entity);
                        }))
                    return true;
    return false;
}

static void append_nonplanar_wall_insets_in_order(
    const ExtrusionEntity &entity, std::vector<unsigned int> &insets)
{
    const auto contains_nonplanar = [](auto &&self,
                                       const ExtrusionEntity &candidate) -> bool {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&candidate))
            return path->nonplanar_surface && is_perimeter(path->role());
        if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&candidate))
            return std::any_of(loop->paths.begin(), loop->paths.end(),
                [](const ExtrusionPath &path) {
                    return path.nonplanar_surface && is_perimeter(path.role());
                });
        if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&candidate))
            return std::any_of(multipath->paths.begin(), multipath->paths.end(),
                [](const ExtrusionPath &path) {
                    return path.nonplanar_surface && is_perimeter(path.role());
                });
        if (const auto *collection =
                dynamic_cast<const ExtrusionEntityCollection *>(&candidate))
            return std::any_of(collection->entities.begin(), collection->entities.end(),
                [&](const ExtrusionEntity *child) { return self(self, *child); });
        return false;
    };
    if (!contains_nonplanar(contains_nonplanar, entity))
        return;
    if (const auto *collection =
                   dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
        for (const ExtrusionEntity *child : collection->entities) {
            if (child->inset_idx >= 0 && is_perimeter(child->role()))
                insets.emplace_back(child->inset_idx);
            else
                append_nonplanar_wall_insets_in_order(*child, insets);
        }
    } else if (entity.inset_idx >= 0 && is_perimeter(entity.role()))
        insets.emplace_back(entity.inset_idx);
}

static std::vector<unsigned int> nonplanar_wall_inset_order(const Print &print)
{
    std::vector<unsigned int> insets;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                for (const ExtrusionEntity *entity : region->perimeters.entities)
                    append_nonplanar_wall_insets_in_order(*entity, insets);
                for (const ExtrusionEntity *entity : region->fills.entities)
                    append_nonplanar_wall_insets_in_order(*entity, insets);
            }
    insets.erase(std::remove_if(insets.begin(), insets.end(),
        [](unsigned int inset) { return inset > 2; }), insets.end());
    // Clipping a wall at the replacement boundary may split one inset into
    // several consecutive path fragments. They are still one scheduled wall,
    // so compare changes in inset rather than mistaking those fragments for
    // three separately ordered walls.
    insets.erase(std::unique(insets.begin(), insets.end()), insets.end());
    // The first complete three-wall course is sufficient to verify the
    // configured order; subsequent courses repeat that sequence.
    if (insets.size() > 3)
        insets.resize(3);
    return insets;
}

static size_t perimeter_path_count(const Print &print, ExtrusionRole role)
{
    size_t count = 0;
    auto count_paths = [role, &count](const ExtrusionEntity &entity) {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
            count += path->role() == role;
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
            count += std::count_if(loop->paths.begin(), loop->paths.end(),
                [role](const ExtrusionPath &path) { return path.role() == role; });
        } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
            count += std::count_if(multipath->paths.begin(), multipath->paths.end(),
                [role](const ExtrusionPath &path) { return path.role() == role; });
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
                    count_paths(*entity);
    return count;
}

static size_t staggered_perimeter_path_count(const Print &print)
{
    size_t count = 0;
    auto count_paths = [&count](const ExtrusionEntity &entity) {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
            count += path->staggered_perimeter;
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
            count += std::count_if(loop->paths.begin(), loop->paths.end(),
                [](const ExtrusionPath &path) { return path.staggered_perimeter; });
        } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
            count += std::count_if(multipath->paths.begin(), multipath->paths.end(),
                [](const ExtrusionPath &path) { return path.staggered_perimeter; });
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->perimeters.flatten().entities)
                    count_paths(*entity);
    return count;
}

static size_t interlocking_perimeter_path_count(const Print &print)
{
    size_t count = 0;
    const auto count_paths = [&count](auto &&self,
                                      const ExtrusionEntity &entity) -> void {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
            count += path->nonplanar_interlocking_wall;
        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
            for (const ExtrusionPath &path : loop->paths)
                count += path.nonplanar_interlocking_wall;
        } else if (const auto *multipath =
                       dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
            for (const ExtrusionPath &path : multipath->paths)
                count += path.nonplanar_interlocking_wall;
        } else if (const auto *collection =
                       dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
            for (const ExtrusionEntity *child : collection->entities)
                self(self, *child);
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->perimeters.entities)
                    count_paths(count_paths, *entity);
    return count;
}

static bool has_nonplanar_path_with_role(const Print &print, ExtrusionRole role)
{
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionPath *path : test_extrusion_paths(region->fills))
                    if (path->nonplanar_surface && path->role() == role)
                        return true;
    return false;
}

static bool has_planar_path_inside_nonplanar_top_coverage(const Print &print)
{
    for (const PrintObject *object : print.objects()) {
        for (const Layer *layer : object->layers()) {
            Polygons coverage;
            for (const LayerRegion *region : layer->regions()) {
                for (const ExtrusionPath *path : test_extrusion_paths(region->fills)) {
                    if (path->nonplanar_surface && path->role() == erTopSolidInfill)
                        path->polygons_covered_by_spacing(coverage, float(scale_(0.02)));
                }
            }
            if (coverage.empty())
                continue;
            const ExPolygons interior = offset_ex(union_ex(coverage), -scale_(0.01));
            const auto overlaps = [&interior](const ExtrusionPath &path) {
                if (path.nonplanar_surface || path.role() != erPerimeter ||
                    path.inset_idx == 0 || path.polyline.points.empty())
                    return false;
                coord_t min_x = path.polyline.points.front().x();
                coord_t max_x = min_x;
                coord_t min_y = path.polyline.points.front().y();
                coord_t max_y = min_y;
                for (const Point3 &point : path.polyline.points) {
                    min_x = std::min(min_x, point.x());
                    max_x = std::max(max_x, point.x());
                    min_y = std::min(min_y, point.y());
                    max_y = std::max(max_y, point.y());
                }
                // Ignore legitimate compact features (for example the
                // chimney bore). The regression is the large inner-wall box
                // spanning the accepted roof patch.
                if (unscale_(max_x - min_x) < 12. ||
                    unscale_(max_y - min_y) < 8.)
                    return false;
                return !intersection_pl(
                    Polylines{path.polyline.to_polyline()}, interior).empty();
            };
            for (const LayerRegion *region : layer->regions()) {
                for (const ExtrusionEntityCollection *collection : {&region->fills, &region->perimeters}) {
                    for (const ExtrusionEntity *entity : collection->flatten().entities) {
                        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                            if (overlaps(*path))
                                return true;
                        } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity)) {
                            if (std::any_of(loop->paths.begin(), loop->paths.end(), overlaps))
                                return true;
                        } else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity)) {
                            if (std::any_of(multipath->paths.begin(), multipath->paths.end(), overlaps))
                                return true;
                        }
                    }
                }
            }
        }
    }
    return false;
}

static TriangleMesh shallow_top_wedge(double angle_degrees)
{
    TriangleMesh cube = Slic3r::Test::cube(20.);
    std::vector<Vec3f> vertices = cube.its.vertices;
    const std::vector<Vec3i32> faces = cube.its.indices;
    const float top_z = std::max_element(vertices.begin(), vertices.end(),
        [](const Vec3f &lhs, const Vec3f &rhs) { return lhs.z() < rhs.z(); })->z();
    const float slope = float(std::tan(angle_degrees * M_PI / 180.));
    for (Vec3f &vertex : vertices)
        if (std::abs(vertex.z() - top_z) < float(EPSILON))
            vertex.z() += slope * vertex.x();
    return TriangleMesh(std::move(vertices), std::move(faces));
}

template<class BottomZ, class TopZ>
static TriangleMesh extrude_sloped_footprint(const ExPolygon &footprint,
                                              BottomZ bottom_z, TopZ top_z)
{
    std::vector<Vec3f> vertices;
    std::vector<Vec3i32> faces;
    const auto append_triangle_soup = [&](const std::vector<Vec2f> &triangles,
                                          const auto &z_at) {
        REQUIRE(triangles.size() % 3 == 0);
        for (size_t idx = 0; idx < triangles.size(); idx += 3) {
            const int32_t first = int32_t(vertices.size());
            for (size_t point_idx = 0; point_idx < 3; ++point_idx) {
                const Vec2f &point = triangles[idx + point_idx];
                vertices.emplace_back(point.x(), point.y(), float(z_at(point.x())));
            }
            faces.emplace_back(first, first + 1, first + 2);
        }
    };
    append_triangle_soup(triangulate_expolygon_2f(footprint, NORMALS_DOWN), bottom_z);
    append_triangle_soup(triangulate_expolygon_2f(footprint, NORMALS_UP), top_z);

    const auto append_sides = [&](const Polygon &polygon) {
        for (size_t idx = 0; idx < polygon.points.size(); ++idx) {
            const Point &a_scaled = polygon.points[idx];
            const Point &b_scaled = polygon.points[(idx + 1) % polygon.points.size()];
            const Vec2f a(float(unscale_(a_scaled.x())), float(unscale_(a_scaled.y())));
            const Vec2f b(float(unscale_(b_scaled.x())), float(unscale_(b_scaled.y())));
            const int32_t first = int32_t(vertices.size());
            vertices.emplace_back(a.x(), a.y(), float(bottom_z(a.x())));
            vertices.emplace_back(b.x(), b.y(), float(bottom_z(b.x())));
            vertices.emplace_back(b.x(), b.y(), float(top_z(b.x())));
            vertices.emplace_back(a.x(), a.y(), float(top_z(a.x())));
            faces.emplace_back(first, first + 1, first + 2);
            faces.emplace_back(first, first + 2, first + 3);
        }
    };
    append_sides(footprint.contour);
    for (const Polygon &hole : footprint.holes)
        append_sides(hole);
    TriangleMesh mesh(std::move(vertices), std::move(faces));
    its_merge_vertices(mesh.its);
    return mesh;
}

// A compact version of the Benchy cabin/roof topology: a shallow sloped roof
// interrupted by an open, hollow chimney. It catches regressions where the
// non-planar patch closes itself with a new inner-wall box, or consumes either
// side of the chimney wall while replacing the roof's planar top courses.
static TriangleMesh benchy_roof_with_chimney(double angle_degrees)
{
    constexpr double width = 24.;
    constexpr double depth = 20.;
    constexpr double roof_height = 12.;
    constexpr double chimney_x = 7.;
    constexpr double chimney_y = 10.;
    // Deliberately thick enough for three requested walls on both sides of the
    // annulus. A thinner cosmetic tube would legitimately collapse inner
    // insets under Arachne and could not detect a missing-wall regression.
    constexpr double chimney_outer_radius = 5.0;
    constexpr double chimney_inner_radius = 1.5;
    constexpr double chimney_top = 22.;
    const double slope = std::tan(angle_degrees * M_PI / 180.);

    Polygon rectangle({Point::new_scale(0., 0.), Point::new_scale(width, 0.),
                       Point::new_scale(width, depth), Point::new_scale(0., depth)});
    ExPolygon roof_footprint(rectangle);
    TriangleMesh model = extrude_sloped_footprint(
        roof_footprint, [](double) { return 0.; },
        [slope](double x) { return roof_height + slope * x; });

    Polygon chimney_outer = make_circle_num_segments(scale_(chimney_outer_radius), 64);
    chimney_outer.translate(Point::new_scale(chimney_x, chimney_y));
    ExPolygon chimney_footprint(chimney_outer);
    TriangleMesh chimney = extrude_sloped_footprint(
        chimney_footprint,
        [slope](double x) { return roof_height - 0.6 + slope * x; },
        [](double) { return chimney_top; });
    MeshBoolean::cgal::plus(model, chimney);

    // Build a single watertight volume. Merely merging overlapping triangle
    // soups makes the roof/chimney intersection non-manifold and can itself
    // make upper chimney contours disappear, masking the slicing regression
    // this fixture is intended to detect.
    Polygon chimney_bore = make_circle_num_segments(scale_(chimney_inner_radius), 48);
    chimney_bore.translate(Point::new_scale(chimney_x, chimney_y));
    TriangleMesh bore = extrude_sloped_footprint(
        ExPolygon(chimney_bore), [](double) { return -1.; },
        [](double) { return chimney_top + 1.; });
    MeshBoolean::cgal::minus(model, bore);
    return model;
}

static bool arc_paths_have_proper_crossing(const Polylines &paths,
                                           std::string *details = nullptr,
                                           double endpoint_epsilon = scale_(0.225))
{
    struct PathLine {
        Line line;
        size_t path_idx;
        size_t line_idx;
    };
    std::vector<PathLine> lines;
    for (size_t path_idx = 0; path_idx < paths.size(); ++path_idx)
        for (size_t line_idx = 1; line_idx < paths[path_idx].points.size(); ++line_idx)
            lines.push_back({Line(paths[path_idx].points[line_idx - 1],
                                  paths[path_idx].points[line_idx]),
                             path_idx, line_idx - 1});

    // Exact sweep broad phase: recursive fills have many more segments than
    // one concentric family. Do not spend quadratic time on disjoint boxes.
    std::sort(lines.begin(), lines.end(), [](const PathLine &a, const PathLine &b) {
        return std::min(a.line.a.x(), a.line.b.x()) < std::min(b.line.a.x(), b.line.b.x());
    });
    for (size_t first_idx = 0; first_idx < lines.size(); ++first_idx) {
        for (size_t second_idx = first_idx + 1; second_idx < lines.size(); ++second_idx) {
            const PathLine &first = lines[first_idx];
            const PathLine &second = lines[second_idx];
            if (std::min(second.line.a.x(), second.line.b.x()) > std::max(first.line.a.x(), first.line.b.x()))
                break;
            if (std::min(second.line.a.y(), second.line.b.y()) > std::max(first.line.a.y(), first.line.b.y()) ||
                std::max(second.line.a.y(), second.line.b.y()) < std::min(first.line.a.y(), first.line.b.y()))
                continue;
            if (first.path_idx == second.path_idx &&
                std::max(second.line_idx, first.line_idx) - std::min(second.line_idx, first.line_idx) <= 1)
                continue;
            Point intersection;
            if (!first.line.intersection(second.line, &intersection))
                continue;
            const Vec2d p = first.line.a.cast<double>();
            const Vec2d q = second.line.a.cast<double>();
            const Vec2d r = (first.line.b - first.line.a).cast<double>();
            const Vec2d s = (second.line.b - second.line.a).cast<double>();
            const auto cross = [](const Vec2d &lhs, const Vec2d &rhs) {
                return lhs.x() * rhs.y() - lhs.y() * rhs.x();
            };
            const double denominator = cross(r, s);
            if (std::abs(denominator) <= std::numeric_limits<double>::epsilon())
                continue;
            const double first_position = cross(q - p, s) / denominator;
            const double second_position      = cross(q - p, r) / denominator;
            const auto path_endpoint_distance = [&paths, &intersection](size_t path_idx) {
                return std::min((intersection - paths[path_idx].first_point()).cast<double>().norm(),
                                (intersection - paths[path_idx].last_point()).cast<double>().norm());
            };
            const double first_endpoint_distance  = path_endpoint_distance(first.path_idx);
            const double second_endpoint_distance = path_endpoint_distance(second.path_idx);
            // Parent/child arcs intentionally meet at a path endpoint. Arc
            // fitting and three-decimal G-code coordinates can move the
            // centerline intersection away from that endpoint, but it remains
            // an anchored T-junction while it lies within half of the standard
            // 0.45 mm deposited bead. An intersection farther into both
            // complete paths is a real crossing.
            // A child arc is allowed to terminate on its supporting parent.
            // Only an intersection in the interior of both complete paths
            // means extrusion actually continues across an existing path.
            if (first_endpoint_distance > endpoint_epsilon && second_endpoint_distance > endpoint_epsilon) {
                if (details != nullptr) {
                    std::ostringstream message;
                    message << "paths " << first.path_idx << "/" << second.path_idx << ", segments " << first.line_idx << "/"
                            << second.line_idx << ", intersection " << unscale<double>(intersection.x()) << ","
                            << unscale<double>(intersection.y()) << ", endpoint distances " << unscale<double>(first_endpoint_distance)
                            << "/" << unscale<double>(second_endpoint_distance) << " mm";
                    *details = message.str();
                }
                return true;
            }
        }
    }
    return false;
}

static bool arc_paths_cross_obstacles(const Polylines &arcs,
                                      const Polylines &obstacles,
                                      std::string *details = nullptr)
{
    for (size_t arc_idx = 0; arc_idx < arcs.size(); ++arc_idx) {
        const Polyline &arc = arcs[arc_idx];
        for (size_t arc_line_idx = 1;
             arc_line_idx < arc.points.size(); ++arc_line_idx) {
            const Line arc_line(
                arc.points[arc_line_idx - 1], arc.points[arc_line_idx]);
            for (size_t obstacle_idx = 0;
                 obstacle_idx < obstacles.size(); ++obstacle_idx) {
                const Polyline &obstacle = obstacles[obstacle_idx];
                for (size_t obstacle_line_idx = 1;
                     obstacle_line_idx < obstacle.points.size();
                     ++obstacle_line_idx) {
                    const Line obstacle_line(
                        obstacle.points[obstacle_line_idx - 1],
                        obstacle.points[obstacle_line_idx]);
                    Point intersection;
                    if (!arc_line.intersection(
                            obstacle_line, &intersection))
                        continue;
                    const double arc_endpoint_distance = std::min(
                        (intersection - arc.first_point())
                            .cast<double>().norm(),
                        (intersection - arc.last_point())
                            .cast<double>().norm());
                    // An arc may begin or terminate on a retained wall. Any
                    // intersection farther into the arc means the nozzle
                    // extrudes through that already printed perimeter.
                    if (arc_endpoint_distance <= scale_(0.05))
                        continue;
                    if (details != nullptr) {
                        std::ostringstream message;
                        message << "arc " << arc_idx << " segment "
                                << arc_line_idx - 1 << " crosses obstacle "
                                << obstacle_idx << " segment "
                                << obstacle_line_idx - 1 << " at "
                                << unscale<double>(intersection.x()) << ","
                                << unscale<double>(intersection.y())
                                << ", arc endpoint distance "
                                << unscale<double>(arc_endpoint_distance)
                                << " mm";
                        *details = message.str();
                    }
                    return true;
                }
            }
        }
    }
    return false;
}

static bool arc_paths_track_obstacles(const Polylines &arcs,
                                      const Polylines &obstacles,
                                      coord_t minimum_centerline_clearance,
                                      coord_t allowed_endpoint_lead,
                                      std::string *details = nullptr)
{
    const Lines obstacle_lines = to_lines(obstacles);
    const double sample_step = scale_(0.05);
    for (size_t arc_idx = 0; arc_idx < arcs.size(); ++arc_idx) {
        const Polyline &arc = arcs[arc_idx];
        const double total_length = arc.length();
        double path_position = 0.;
        for (size_t line_idx = 1; line_idx < arc.points.size(); ++line_idx) {
            const Point &start = arc.points[line_idx - 1];
            const Point &end = arc.points[line_idx];
            const Vec2d delta = (end - start).cast<double>();
            const double length = delta.norm();
            const size_t samples = std::max<size_t>(
                1, size_t(std::ceil(length / sample_step)));
            for (size_t sample_idx = 0; sample_idx <= samples; ++sample_idx) {
                const double segment_position =
                    double(sample_idx) / double(samples);
                const double position =
                    path_position + segment_position * length;
                if (position <= allowed_endpoint_lead ||
                    total_length - position <= allowed_endpoint_lead)
                    continue;
                const Vec2d sample =
                    start.cast<double>() + segment_position * delta;
                const Point point(coord_t(std::lround(sample.x())),
                                  coord_t(std::lround(sample.y())));
                const double clearance_squared = std::accumulate(
                    obstacle_lines.begin(), obstacle_lines.end(),
                    std::numeric_limits<double>::max(),
                    [&point](double nearest, const Line &obstacle) {
                        return std::min(
                            nearest,
                            obstacle.distance_to_squared(point));
                    });
                if (clearance_squared >=
                    double(minimum_centerline_clearance) *
                        double(minimum_centerline_clearance))
                    continue;
                if (details != nullptr) {
                    std::ostringstream message;
                    message << "arc " << arc_idx << " tracks a retained wall "
                            << unscale<double>(std::sqrt(clearance_squared))
                            << " mm away at "
                            << unscale<double>(point.x()) << ","
                            << unscale<double>(point.y());
                    *details = message.str();
                }
                return true;
            }
            path_position += length;
        }
    }
    return false;
}

static bool arc_paths_have_sustained_endpoint_retrace(
    const Polylines &arcs, coord_t centerline_clearance,
    coord_t minimum_run, bool trailing,
    std::string *details = nullptr, bool include_interior = false,
    double maximum_path_length = std::numeric_limits<double>::max())
{
    Lines printed;
    const double sample_step = scale_(0.05);
    for (size_t arc_idx = 0; arc_idx < arcs.size(); ++arc_idx) {
        Polyline inspected = arcs[arc_idx];
        if (inspected.length() > maximum_path_length) {
            append(printed, to_lines(arcs[arc_idx]));
            continue;
        }
        if (trailing)
            inspected.reverse();
        double close_run = 0.;
        bool left_leading_contact = false;
        for (size_t point_idx = 1;
             point_idx < inspected.points.size(); ++point_idx) {
            const Vec2d start =
                inspected.points[point_idx - 1].cast<double>();
            const Vec2d delta =
                (inspected.points[point_idx] -
                 inspected.points[point_idx - 1]).cast<double>();
            const double length = delta.norm();
            const size_t samples = std::max<size_t>(
                1, size_t(std::ceil(length / sample_step)));
            const double interval = length / double(samples);
            for (size_t sample_idx = 0;
                 sample_idx < samples; ++sample_idx) {
                const Vec2d position =
                    start + delta *
                                ((double(sample_idx) + 0.5) /
                                 double(samples));
                const Point sample(
                    coord_t(std::lround(position.x())),
                    coord_t(std::lround(position.y())));
                const double distance_squared = std::accumulate(
                    printed.begin(), printed.end(),
                    std::numeric_limits<double>::max(),
                    [&sample, &delta](double nearest, const Line &line) {
                        const Vec2d printed_delta =
                            (line.b - line.a).cast<double>();
                        const double direction_norm_squared =
                            delta.squaredNorm() *
                            printed_delta.squaredNorm();
                        const double dot =
                            delta.dot(printed_delta);
                        if (direction_norm_squared <= 0. ||
                            dot * dot <
                                0.82 * direction_norm_squared)
                            return nearest;
                        return std::min(
                            nearest,
                            line.distance_to_squared(sample));
                    });
                if (distance_squared <
                    double(centerline_clearance) *
                        double(centerline_clearance)) {
                    close_run += interval;
                    if (close_run >= minimum_run) {
                        if (details != nullptr) {
                            std::ostringstream message;
                            message << "arc " << arc_idx
                                    << " has a sustained "
                                    << (trailing ? "trailing" : "leading")
                                    << " retrace for "
                                    << unscale<double>(close_run) << " mm";
                            *details = message.str();
                        }
                        return true;
                    }
                } else {
                    if (include_interior) {
                        close_run = 0.;
                        continue;
                    }
                    left_leading_contact = true;
                    break;
                }
            }
            if (left_leading_contact)
                break;
        }
        append(printed, to_lines(arcs[arc_idx]));
    }
    return false;
}

static TriangleMesh make_arc_bridge_validation_model(double width, double length)
{
    constexpr double support_depth = 3.;
    constexpr double support_height = 1.;
    constexpr double roof_height = 0.6;
    TriangleMesh model = make_cube(width, support_depth, support_height);
    TriangleMesh opposite_support =
        make_cube(width, support_depth, support_height);
    opposite_support.translate(0., length - support_depth, 0.);
    model.merge(opposite_support);
    TriangleMesh roof = make_cube(width, length, roof_height);
    roof.translate(0., 0., support_height);
    model.merge(roof);
    return model;
}

TEST_CASE("Arc overhang fill produces curved paths inside its bridge surface", "[Fill][ArcOverhang]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(20., 0.),
        Point::new_scale(20., 10.),
        Point::new_scale(0., 10.)
    });
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->angle = 0.f;
    filler->bounding_box = get_extents(expolygon);

    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline &path) {
        return path.points.size() > 3;
    }));
    CHECK(diff_pl(paths, offset(expolygon, float(SCALED_EPSILON * 10))).empty());
}

TEST_CASE("Arc overhangs keep consecutive starts on the current side", "[Fill][ArcOverhang][Travel]")
{
    const bool native_anchors = GENERATE(false, true);
    const bool recursive = GENERATE(false, true);
    const double height = GENERATE(10., 30.);
    CAPTURE(native_anchors, recursive, height);
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(20., 0.),
        Point::new_scale(20., height),
        Point::new_scale(0., height)
    });
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = recursive;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;

    // Both ends may be supported by the previous layer rather than by a
    // current-layer wall centerline. This is the native slicing path, which
    // must make the same short, alternating travels as standalone fill.
    const ExPolygons anchors{expolygon};
    const Polylines no_walls;
    if (native_anchors) {
        params.arc_root_anchor_regions = &anchors;
        params.arc_anchor_regions = &anchors;
        params.arc_support_paths = &no_walls;
        params.arc_obstacle_paths = &no_walls;
    }

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE(paths.size() > 1);
    for (size_t idx = 1; idx < paths.size(); ++idx) {
        const Point previous = paths[idx - 1].last_point();
        INFO("path index: " << idx
             << ", previous: " << unscale<double>(previous.x())
             << ", " << unscale<double>(previous.y())
             << ", first: " << unscale<double>(paths[idx].first_point().x())
             << ", " << unscale<double>(paths[idx].first_point().y())
             << ", last: " << unscale<double>(paths[idx].last_point().x())
             << ", " << unscale<double>(paths[idx].last_point().y()));
        CHECK((paths[idx].first_point() - previous).squaredNorm() <=
              (paths[idx].last_point() - previous).squaredNorm());
    }
}

TEST_CASE("A grounded arc ledge stays continuous up to a retained wall", "[Fill][ArcOverhang][Travel][Regression]")
{
    const bool interrupted = GENERATE(false, true);
    const auto rect = [](double x, double y, double w, double h) {
        return ExPolygon(Points{Point::new_scale(x, y), Point::new_scale(x + w, y),
                                Point::new_scale(x + w, y + h), Point::new_scale(x, y + h)});
    };
    const ExPolygon region = rect(0., 0., 20., 5.5);
    const ExPolygons foundation{rect(0., 0., 20., 1.4)};
    const ExPolygons walls = interrupted ? ExPolygons{rect(9.8, -1., 0.4, 3.)} : ExPolygons{};
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.extrusion_role = erArcOverhang;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    params.arc_obstacle_regions = &walls;
    Polylines prior;
    params.arc_prior_paths = &prior;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    REQUIRE(paths.size() == prior.size());
    const auto &starter = paths.front();
    CHECK(starter.first_point().distance_to(starter.last_point()) > scale_(interrupted ? 8. : 17.));
    CHECK(diff_pl(Polylines{starter}, foundation).empty());
    if (interrupted)
        CHECK(intersection_pl(paths, offset_ex(walls, -float(scale_(0.01)))).empty());
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    for (size_t i = 0; i < paths.size(); ++i)
        CHECK(paths[i].points == prior[i].points);
}

TEST_CASE("Primary arc overhangs cover the bottom and start on its perimeter", "[Fill][ArcOverhang][Coverage]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(30., 0.),
        Point::new_scale(30., 20.),
        Point::new_scale(0., 20.)
    });
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = false;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());

    const coord_t spacing = scale_(filler->spacing);
    ExPolygons uncovered = diff_ex(
        ExPolygons{expolygon}, union_ex(offset(paths, float(0.52 * spacing))));
    uncovered = opening_ex(uncovered, float(0.75 * spacing));
    const double uncovered_area = std::accumulate(
        uncovered.begin(), uncovered.end(), 0.,
        [](double total, const ExPolygon &part) { return total + std::abs(part.area()); });
    CHECK(uncovered_area < 0.01 * std::abs(expolygon.area()));

    const Lines perimeter = to_lines(expolygon);
    // Fill is clipped at the perimeter's inner extrusion edge, half a line
    // width from the model contour. Starts within that overlap are supported by
    // the perimeter even though they are not on its centerline.
    const double anchor_tolerance_squared = std::pow(0.6 * spacing, 2);
    for (const Polyline &path : paths) {
        double nearest_perimeter_distance_squared = std::numeric_limits<double>::max();
        for (const Line &line : perimeter)
            nearest_perimeter_distance_squared = std::min(
                nearest_perimeter_distance_squared,
                line.distance_to_squared(path.first_point()));
        CHECK(nearest_perimeter_distance_squared <= anchor_tolerance_squared);
    }
}

TEST_CASE("Supported open courses remain single arcs away from the original foundation",
          "[Fill][ArcOverhang][Anchor][Regression]")
{
    const ExPolygon region(Points{Point::new_scale(0., 0.), Point::new_scale(30., 0.),
                                  Point::new_scale(30., 20.), Point::new_scale(0., 20.)});
    const ExPolygons foundation{ExPolygon(Points{
        Point::new_scale(27., 0.), Point::new_scale(30., 0.),
        Point::new_scale(30., 20.), Point::new_scale(27., 20.)})};
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = false;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.config = &config;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    REQUIRE(paths.front().points.size() >= 3);
    const Points &first = paths.front().points;
    const Vec2d a = first[0].cast<double>();
    const Vec2d b = first[first.size() / 3].cast<double>();
    const Vec2d c = first[2 * first.size() / 3].cast<double>();
    const Vec2d center = Geometry::circle_center(a, b, c, 1e-10);
    const double pitch = scale_(fill->spacing * 0.75);
    std::map<long, size_t> courses;
    size_t supported_open_courses = 0;
    for (const Polyline &path : paths) {
        const double radius = (path.first_point().cast<double>() - center).norm();
        // Between the horizontal edges and the far vertical edge, clipping
        // this circle leaves exactly one connected open course. At either
        // corner transition multiple components are geometrically legitimate.
        if (radius <= scale_(10. + fill->spacing) || radius >= center.x() - scale_(fill->spacing))
            continue;
        if (std::any_of(path.points.begin(), path.points.end(), [&](const Point &point) {
                return std::abs((point.cast<double>() - center).norm() - radius) > scale_(0.01);
            }))
            continue; // Deliberately tightened shallow remnants have another center.
        const long course = std::lround(radius / pitch);
        CAPTURE(course, unscale<double>(path.length()));
        CHECK(++courses[course] == 1);
        if (!path.is_closed() && !foundation.front().contains(path.first_point()) &&
            !foundation.front().contains(path.last_point()))
            ++supported_open_courses;
    }
    // The test must reach courses supported by deposited arcs, not only the
    // first closed rings embedded in the lower-layer foundation.
    CHECK(supported_open_courses > 0);
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
}

TEST_CASE("Primary arc overhang starts at lower-layer support", "[Fill][ArcOverhang][Anchor]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(30., 0.),
        Point::new_scale(30., 20.),
        Point::new_scale(0., 20.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(27., 0.),
            Point::new_scale(30., 0.),
            Point::new_scale(30., 20.),
            Point::new_scale(27., 20.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.arc_anchor_regions = &supported;

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK(paths.front().first_point().x() >= scale_(26.9));
    CHECK(supported.front().contains(paths.front().first_point()));

    const Polylines supported_portions = intersection_pl(
        Polylines{paths.front()}, supported);
    const auto anchored_portion = std::find_if(
        supported_portions.begin(), supported_portions.end(),
        [&paths](const Polyline &portion) {
            return portion.first_point() == paths.front().first_point() ||
                   portion.last_point() == paths.front().first_point();
        });
    REQUIRE(anchored_portion != supported_portions.end());
    // Merely touching support at the first coordinate is not printable. Keep a
    // meaningful part of the initial extrusion over the retained wall.
    CHECK(anchored_portion->length() >= scale_(0.4));
}

TEST_CASE("Primary arc prefers the preceding layer perimeter footprint",
          "[Fill][ArcOverhang][Anchor]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(30., 0.),
        Point::new_scale(30., 20.),
        Point::new_scale(0., 20.)
    });
    const ExPolygons broad_support{expolygon};
    const ExPolygons previous_perimeter{
        ExPolygon(Points{
            Point::new_scale(27., 0.),
            Point::new_scale(30., 0.),
            Point::new_scale(30., 20.),
            Point::new_scale(27., 20.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.arc_anchor_regions = &broad_support;
    params.arc_root_anchor_regions = &previous_perimeter;

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK(paths.front().first_point().x() >= scale_(26.9));
    CHECK(previous_perimeter.front().contains(paths.front().first_point()));

    const Polylines supported_portions =
        intersection_pl(Polylines{paths.front()}, previous_perimeter);
    REQUIRE_FALSE(supported_portions.empty());
    CHECK(std::any_of(
        supported_portions.begin(), supported_portions.end(),
        [](const Polyline &portion) {
            return portion.length() >= scale_(0.4);
        }));
}

TEST_CASE("Arc overhangs stop at retained perimeter paths", "[Fill][ArcOverhang][Collision]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(30., 0.),
        Point::new_scale(30., 20.),
        Point::new_scale(0., 20.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(3., 0.),
            Point::new_scale(3., 20.),
            Point::new_scale(0., 20.)
        })
    };
    const Polylines retained_perimeters{
        Polyline(Points{
            Point::new_scale(12., 2.),
            Point::new_scale(12., 18.)
        })
    };
    const ExPolygons retained_perimeter_cores =
        union_ex(offset(retained_perimeters, float(scale_(0.1))));
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = false;
    FillParams params;
    params.density = 1.f;
    params.resolution           = 0.05f;
    params.config               = &config;
    params.arc_anchor_regions   = &supported;
    params.arc_obstacle_paths   = &retained_perimeters;
    params.arc_obstacle_regions = &retained_perimeter_cores;

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK(std::all_of(paths.begin(), paths.end(), [](const Polyline &path) {
        return path.length() >= scale_(0.75 * 0.45);
    }));
    Lines deposited                              = to_lines(retained_perimeters);
    const double maximum_anchor_distance_squared =
        std::pow(scale_(0.45 + params.resolution), 2);
    for (const Polyline& path : paths) {
        const bool end_on_lower_support  = std::any_of(supported.begin(), supported.end(),
                                                       [&path](const ExPolygon& region) { return region.contains(path.last_point()); });
        const bool end_on_deposited_path = std::any_of(deposited.begin(), deposited.end(),
                                                       [&path, maximum_anchor_distance_squared](const Line& line) {
                                                           return line.distance_to_squared(path.last_point()) <=
                                                                  maximum_anchor_distance_squared;
                                                       });
        const bool end_is_supported      = end_on_lower_support || end_on_deposited_path;
        CHECK(end_is_supported);
        append(deposited, to_lines(path));
    }
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline& path) {
        return std::any_of(path.points.begin(), path.points.end(), [](const Point& point) { return point.x() > scale_(14.5); });
    }));
    CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline &path) {
        const bool begins_at_perimeter =
            path.first_point().x() >= scale_(12.09) &&
            path.first_point().x() <= scale_(12.11);
        return begins_at_perimeter &&
               std::any_of(path.points.begin(), path.points.end(), [](const Point &point) {
                   return point.x() > scale_(12.5);
               });
    }));
    for (const Polyline &path : paths) {
        const Polylines collision =
            intersection_pl(Polylines{path}, retained_perimeter_cores);
        CHECK(std::none_of(
            collision.begin(), collision.end(),
            [](const Polyline &portion) {
                return portion.length() > SCALED_EPSILON;
            }));
    }
    Polylines all_paths = paths;
    append(all_paths, retained_perimeters);
    CHECK_FALSE(arc_paths_have_proper_crossing(all_paths));

    // Retained centerlines are authoritative even if polygon offsetting cannot
    // produce a protected core (for example, for a very short wall fragment).
    // The arc may terminate on the wall, but it must not continue through it.
    const Polylines short_retained_perimeter{
        Polyline(Points{
            Point::new_scale(0.225, 0.),
            Point::new_scale(0.225, 20.)
        }),
        Polyline(Points{
            Point::new_scale(12., 9.9),
            Point::new_scale(12., 10.1)
        })
    };
    params.arc_obstacle_paths = &short_retained_perimeter;
    params.arc_obstacle_regions = nullptr;
    const Polylines centerline_clipped_paths =
        filler->fill_surface(&surface, params);
    REQUIRE_FALSE(centerline_clipped_paths.empty());
    CHECK(std::all_of(
        centerline_clipped_paths.begin(),
        centerline_clipped_paths.end(),
        [](const Polyline &path) {
            return path.length() >= scale_(0.75 * 0.45);
        }));
    std::string crossing_details;
    INFO(crossing_details);
    CHECK_FALSE(arc_paths_cross_obstacles(
        centerline_clipped_paths, short_retained_perimeter,
        &crossing_details));
}

TEST_CASE("Narrow bridge uses multiple small supported arc families", "[Fill][ArcOverhang][Narrow]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(3., 0.),
        Point::new_scale(3., 20.),
        Point::new_scale(0., 20.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(0.6, 0.),
            Point::new_scale(0.6, 20.),
            Point::new_scale(0., 20.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    config.arc_overhang_recursive_fill.value = false;
    const Polylines primary_paths = filler->fill_surface(&surface, params);
    config.arc_overhang_recursive_fill.value = true;
    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(primary_paths.empty());
    REQUIRE(paths.size() >= primary_paths.size());
    for (size_t path_idx = 0; path_idx < primary_paths.size(); ++path_idx)
        CHECK(paths[path_idx].points == primary_paths[path_idx].points);
    if (paths.size() > primary_paths.size()) {
        CHECK(std::any_of(
            paths.begin() + primary_paths.size(), paths.end(),
            [](const Polyline &path) {
                return get_extents(path).size().y() <= scale_(8.);
            }));
    }

    const coord_t spacing = scale_(filler->spacing);
    const auto uncovered_area = [&expolygon, spacing](const Polylines &fill_paths) {
        ExPolygons uncovered = diff_ex(
            ExPolygons{expolygon}, union_ex(offset(fill_paths, float(0.52 * spacing))));
        uncovered = opening_ex(uncovered, float(0.75 * spacing));
        return std::accumulate(
            uncovered.begin(), uncovered.end(), 0.,
            [](double total, const ExPolygon &part) {
                return total + std::abs(part.area());
            });
    };
    CHECK(uncovered_area(primary_paths) < 0.05 * std::abs(expolygon.area()));
    CHECK(uncovered_area(paths) <= uncovered_area(primary_paths));

    Lines printed_bridge;
    for (const Polyline &path : primary_paths) {
        bool anchored = std::any_of(
            supported.begin(), supported.end(),
            [&path](const ExPolygon &region) {
                return region.contains(path.first_point());
            });
        if (!anchored) {
            double nearest_printed_distance_squared =
                std::numeric_limits<double>::max();
            for (const Line &line : printed_bridge)
                nearest_printed_distance_squared = std::min(
                    nearest_printed_distance_squared,
                    line.distance_to_squared(path.first_point()));
            anchored = nearest_printed_distance_squared <=
                       double(spacing) * double(spacing);
        }
        CHECK(anchored);

        if (path.points.size() >= 3) {
            const Line chord(path.first_point(), path.last_point());
            if (chord.length() >= 4. * spacing) {
                double max_sagitta_squared = 0.;
                for (const Point &point : path.points)
                    max_sagitta_squared = std::max(
                        max_sagitta_squared,
                        chord.distance_to_squared(point));
                CHECK(max_sagitta_squared >=
                      double(spacing) * double(spacing));
            }
        }
        append(printed_bridge, to_lines(path));
    }
}

TEST_CASE("Four millimeter bridge uses anchored curved arches instead of shallow chords",
          "[Fill][ArcOverhang][Narrow][Anchor]")
{
    // This is the important scale of the narrow slots seen in real printer
    // test models. It is wider than the old eight-pitch cutoff, but expanding
    // circles clipped to this long rectangle still flatten into bridge lines.
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(4.5, 0.),
        Point::new_scale(4.5, 40.),
        Point::new_scale(0., 40.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(0.6, 0.),
            Point::new_scale(0.6, 40.),
            Point::new_scale(0., 40.)
        })
    };
    const Polylines retained_perimeters{
        Polyline(Points{
            Point::new_scale(0.225, 0.),
            Point::new_scale(0.225, 40.)
        })
    };
    const ExPolygons retained_perimeter_cores =
        union_ex(offset(retained_perimeters, float(scale_(0.1))));
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = false;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;
    params.arc_obstacle_paths = &retained_perimeters;
    params.arc_obstacle_regions = &retained_perimeter_cores;

    const Polylines paths = filler->fill_surface(&surface, params);
    // Exact collision trimming may merge or discard a redundant terminal
    // fragment, so validate deposited coverage rather than requiring the old
    // implementation's exact path count.
    REQUIRE(paths.size() >= 19);

    const coord_t spacing = scale_(filler->spacing);
    Lines printed;
    const Lines perimeter_lines = to_lines(retained_perimeters);
    for (const Polyline &path : paths) {
        double anchor_distance_squared = std::numeric_limits<double>::max();
        for (const Line &line : perimeter_lines)
            anchor_distance_squared = std::min(
                anchor_distance_squared,
                line.distance_to_squared(path.first_point()));
        for (const Line &line : printed)
            anchor_distance_squared = std::min(
                anchor_distance_squared,
                line.distance_to_squared(path.first_point()));
        CHECK(anchor_distance_squared <=
              double(spacing) * double(spacing));

        if (path.points.size() >= 3) {
            const Line chord(path.first_point(), path.last_point());
            const bool fully_laterally_supported =
                std::all_of(
                    path.points.begin(), path.points.end(),
                    [&perimeter_lines, &printed,
                     spacing](const Point &point) {
                        double distance_squared =
                            std::numeric_limits<double>::max();
                        for (const Line &line :
                             perimeter_lines)
                            distance_squared = std::min(
                                distance_squared,
                                line.distance_to_squared(
                                    point));
                        for (const Line &line : printed)
                            distance_squared = std::min(
                                distance_squared,
                                line.distance_to_squared(
                                    point));
                        return distance_squared <=
                               double(spacing) *
                                   double(spacing);
                    });
            if (chord.length() >= 4. * spacing &&
                !fully_laterally_supported) {
                double max_sagitta_squared = 0.;
                for (const Point &point : path.points)
                    max_sagitta_squared = std::max(
                        max_sagitta_squared,
                        chord.distance_to_squared(point));
                CHECK(max_sagitta_squared >=
                      double(spacing) * double(spacing));
            }
        }
        append(printed, to_lines(path));
    }
    ExPolygons covered =
        union_ex(offset(paths, float(0.52 * spacing)));
    append(covered, supported);
    ExPolygons uncovered =
        diff_ex(ExPolygons{expolygon}, union_ex(covered));
    uncovered = opening_ex(uncovered, float(0.75 * spacing));
    const double uncovered_area = std::accumulate(
        uncovered.begin(), uncovered.end(), 0.,
        [](double total, const ExPolygon &part) {
            return total + std::abs(part.area());
        });
    CHECK(uncovered_area < 0.08 * std::abs(expolygon.area()));
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
}

TEST_CASE("Narrow bridge curvature and coverage hold across practical nozzle-scale widths",
          "[Fill][ArcOverhang][Narrow][Coverage]")
{
    const double width = GENERATE(2.4, 3.2, 4.5, 5.8, 6.8);
    const bool recursive_fill = GENERATE(false, true);
    DYNAMIC_SECTION("width " << width << " mm, recursive " << recursive_fill)
    {
        constexpr double length = 40.;
        const ExPolygon expolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(width, 0.),
            Point::new_scale(width, length),
            Point::new_scale(0., length)
        });
        const ExPolygons supported{
            ExPolygon(Points{
                Point::new_scale(0., 0.),
                Point::new_scale(0.6, 0.),
                Point::new_scale(0.6, length),
                Point::new_scale(0., length)
            })
        };
        Surface surface(stBottomBridge, expolygon);
        surface.bridge_angle = 0.;

        std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
        REQUIRE(filler != nullptr);
        filler->spacing = 0.45;
        filler->bounding_box = get_extents(expolygon);

        PrintRegionConfig config;
        config.arc_overhang_recursive_fill.value = recursive_fill;
        FillParams params;
        params.density = 1.f;
        params.resolution = 0.05f;
        params.config = &config;
        params.arc_anchor_regions = &supported;

        const Polylines paths = filler->fill_surface(&surface, params);
        REQUIRE_FALSE(paths.empty());
        const coord_t spacing = scale_(filler->spacing);
        Lines printed;
        for (size_t path_idx = 0; path_idx < paths.size(); ++path_idx) {
            const Polyline &path = paths[path_idx];
            INFO("path index: " << path_idx
                 << ", start: " << unscale<double>(path.first_point().x())
                 << ", " << unscale<double>(path.first_point().y()));
            bool anchored = std::any_of(
                supported.begin(), supported.end(),
                [&path](const ExPolygon &region) {
                    return region.contains(path.first_point());
                });
            if (!anchored) {
                double nearest_distance_squared =
                    std::numeric_limits<double>::max();
                for (const Line &line : printed)
                    nearest_distance_squared = std::min(
                        nearest_distance_squared,
                        line.distance_to_squared(path.first_point()));
                anchored = nearest_distance_squared <=
                           double(spacing) * double(spacing);
            }
            CHECK(anchored);

            const bool fully_supported = std::any_of(
                supported.begin(), supported.end(),
                [&path](const ExPolygon &region) {
                    return region.contains(path);
                });
            if (!fully_supported) {
                CHECK(path.points.size() >= 3);
            }
            if (!fully_supported && path.points.size() >= 3) {
                const Line chord(path.first_point(), path.last_point());
                if (chord.length() >= 2. * spacing) {
                    double max_sagitta_squared = 0.;
                    for (const Point &point : path.points)
                        max_sagitta_squared = std::max(
                            max_sagitta_squared,
                            chord.distance_to_squared(point));
                    const double minimum_sagitta =
                        std::min(double(spacing), 0.10 * chord.length());
                    CHECK(max_sagitta_squared >=
                          minimum_sagitta * minimum_sagitta);
                }
            }
            append(printed, to_lines(path));
        }

        ExPolygons covered =
            union_ex(offset(paths, float(0.52 * spacing)));
        append(covered, supported);
        ExPolygons uncovered =
            diff_ex(ExPolygons{expolygon}, union_ex(covered));
        uncovered = opening_ex(uncovered, float(0.75 * spacing));
        const double uncovered_area = std::accumulate(
            uncovered.begin(), uncovered.end(), 0.,
            [](double total, const ExPolygon &part) {
                return total + std::abs(part.area());
            });
        CHECK(uncovered_area < 0.08 * std::abs(expolygon.area()));
        CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    }
}

TEST_CASE("One-sided overhang fills from already supported arc endpoints",
          "[Fill][ArcOverhang][Narrow][Anchor][Coverage]")
{
    // The wider case exercises the disk-family planner, not only translated
    // narrow arches. Its former final cleanup removed parents that children
    // already depended on, leaving short arcs supported only by future paths.
    const double width = GENERATE(2.4, 3.2, 4.5, 5.8, 6.8, 12.0);
    const bool raised_wall = GENERATE(false, true);
    const double overlap = GENERATE(0., 25.);
    const bool native_foundation = GENERATE(false, true);
    CAPTURE(width);
    CAPTURE(raised_wall);
    CAPTURE(overlap);
    CAPTURE(native_foundation);
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(width, 0.),
        Point::new_scale(width, 20.),
        Point::new_scale(0., 20.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(0.6, 0.),
            Point::new_scale(0.6, 20.),
            Point::new_scale(0., 20.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = overlap;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    if (native_foundation) {
        params.arc_root_anchor_regions = &supported;
        params.resolution = 0.003f;
    }

    // A raised brick wall remains a collision obstacle, not an endpoint
    // foundation at the arc layer's Z. The prefix checks below deliberately
    // never count this projected wall as deposited support.
    const Polylines raised_obstacles{Polyline(Points{
        Point::new_scale(width + 0.05, 0.),
        Point::new_scale(width + 0.05, 20.)})};
    const Polylines level_walls;
    if (raised_wall) {
        params.arc_obstacle_paths = &raised_obstacles;
        params.arc_support_paths = &level_walls;
    }

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    const coord_t spacing = scale_(filler->spacing);
    const coord_t arc_pitch = scale_(
        filler->spacing -
        0.45 * config.arc_overhang_overlap.value / 100.);
    const coord_t retrace_clearance =
        std::max<coord_t>(
            coord_t(std::lround(scale_(0.20 * 0.45))),
            coord_t(std::lround(0.55 * double(arc_pitch))));
    const float support_reach = float(scale_(0.45 + params.resolution -
        (native_foundation ? 0.45 * overlap / 200. : 0.)));
    ExPolygons deposited;
    const auto point_is_supported =
        [&supported, &deposited](const Point &point) {
            if (std::any_of(
                    supported.begin(), supported.end(),
                    [&point](const ExPolygon &region) {
                        return region.contains(point);
                    }))
                return true;
            return std::any_of(
                deposited.begin(), deposited.end(),
                [&point](const ExPolygon &corridor) {
                    return corridor.contains(point);
                });
        };
    const auto lead_is_supported =
        [&point_is_supported](const Polyline &path) {
            // A sub-1.5-bead fragment needs contact along its entire length,
            // not two endpoint contacts surrounding a tiny unsupported middle.
            double remaining = path.length() < scale_(1.5 * 0.45) ?
                path.length() : scale_(0.75 * 0.45);
            const double sample_step = scale_(0.20 * 0.45);
            for (size_t point_idx = 1;
                 point_idx < path.points.size() && remaining > 0.;
                 ++point_idx) {
                const Vec2d start =
                    path.points[point_idx - 1].cast<double>();
                const Vec2d delta =
                    (path.points[point_idx] -
                     path.points[point_idx - 1]).cast<double>();
                const double length = delta.norm();
                if (length <= 0.)
                    continue;
                const double checked = std::min(length, remaining);
                const size_t samples = std::max<size_t>(
                    1, size_t(std::ceil(checked / sample_step)));
                for (size_t sample_idx = 0;
                     sample_idx <= samples; ++sample_idx) {
                    const Vec2d position =
                        start + delta *
                                    (checked * double(sample_idx) /
                                     double(samples) / length);
                    if (!point_is_supported(
                            Point(coord_t(std::lround(position.x())),
                                  coord_t(std::lround(position.y())))))
                        return false;
                }
                remaining -= checked;
            }
            return true;
        };

    for (const Polyline &path : paths) {
        // No sub-bead specks, but retain three-quarter-bead recursive
        // fragments: their deposited width closes visible pockets which a
        // full-bead centerline threshold would leave open.
        CHECK(path.length() >= scale_(0.75 * 0.45));
        INFO("arc " << (&path - paths.data()) << " start " << unscale(path.first_point()).transpose()
             << " end " << unscale(path.last_point()).transpose());
        CHECK(lead_is_supported(path));
        Polyline reversed(path);
        reversed.reverse();
        CHECK(lead_is_supported(reversed));
        // Butt-ended corridors independently check side contact. A disk
        // around a free tip must not become the next arc's foundation.
        append(deposited, union_ex(offset(path, support_reach,
            Slic3r::jtRound, DefaultLineMiterLimit, Slic3r::etOpenButt)));
    }

    std::string retrace_details;
    const bool has_sustained_leading_retrace =
        arc_paths_have_sustained_endpoint_retrace(
            paths, retrace_clearance,
            scale_(0.65 * 0.45), false, &retrace_details);
    INFO(retrace_details);
    CHECK_FALSE(has_sustained_leading_retrace);

    retrace_details.clear();
    const bool has_sustained_trailing_retrace =
        arc_paths_have_sustained_endpoint_retrace(
            paths, retrace_clearance,
            scale_(0.65 * 0.45), true, &retrace_details);
    INFO(retrace_details);
    CHECK_FALSE(has_sustained_trailing_retrace);

    ExPolygons covered =
        union_ex(offset(paths, float(0.52 * spacing)));
    append(covered, supported);
    ExPolygons uncovered =
        diff_ex(ExPolygons{expolygon}, union_ex(covered));
    uncovered = opening_ex(uncovered, float(0.75 * spacing));
    const double uncovered_area = std::accumulate(
        uncovered.begin(), uncovered.end(), 0.,
        [](double total, const ExPolygon &part) {
            return total + std::abs(part.area());
        });
    if (const char *diagnostic = std::getenv("ORCA_ARC_SUPPORT_SVG")) {
        SVG svg(std::string(diagnostic) + std::to_string(width) + (raised_wall ? "-raised.svg" : ".svg"), get_extents(expolygon));
        svg.draw(expolygon, "white");
        svg.draw(supported, "gray");
        svg.draw(paths, "blue", 0.2 * spacing);
        svg.draw(uncovered, "red");
        svg.Close();
    }
    CHECK(uncovered_area < 0.08 * std::abs(expolygon.area()));
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
}

TEST_CASE("Arc anchor rims do not invent a lower-layer foundation", "[Fill][ArcOverhang][Anchor]")
{
    const ExPolygon region(Points{
        Point::new_scale(0., 0.), Point::new_scale(8., 0.),
        Point::new_scale(8., 8.), Point::new_scale(0., 8.)});
    const ExPolygons anchor_rims{region};
    const ExPolygons no_foundation;
    const Polylines no_deposited_walls;
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &anchor_rims;
    params.arc_support_paths = &no_deposited_walls;
    const bool explicit_foundation = GENERATE(false, true);
    if (explicit_foundation)
        params.arc_root_anchor_regions = &no_foundation;
    const Polylines paths = fill->fill_surface(&surface, params);
    // Legacy standalone callers use anchor_regions as their foundation.
    // Native callers explicitly distinguish it from current-wall end caps.
    if (explicit_foundation)
        CHECK(paths.empty());
    else
        CHECK_FALSE(paths.empty());
}

TEST_CASE("Arc anchoring uses the retained wall width", "[Fill][ArcOverhang][Anchor][Regression]")
{
    const ExPolygon region(Points{
        Point::new_scale(0., 0.), Point::new_scale(12., 0.),
        Point::new_scale(12., 12.), Point::new_scale(0., 12.)});
    const ExPolygons foundation{ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(0.6, 0.),
        Point::new_scale(0.6, 12.), Point::new_scale(0., 12.)})};
    const Polylines wall{Polyline(Points{Point::new_scale(-1., 12.3), Point::new_scale(13., 12.3)})};
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    params.arc_obstacle_paths = &wall;
    params.arc_support_paths = &wall;
    const double wall_width = GENERATE(0.1, 0.45, 0.8);
    CAPTURE(wall_width);
    const std::vector<coord_t> widths{coord_t(scale_(wall_width))};
    params.arc_support_widths = &widths;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    ExPolygons deposited = offset_ex(foundation, float(scale_(0.4 * fill->spacing)));
    // Independently use the sum of the two physical half-widths. The thin
    // wall's 0.275 mm contact reach cannot bridge the 0.3 mm gap by itself.
    append(deposited, union_ex(offset(wall, float(scale_(0.5 * (wall_width + fill->spacing) + params.resolution)),
                                     Slic3r::jtRound, DefaultLineMiterLimit, Slic3r::etOpenButt)));
    deposited = union_ex(deposited);
    for (const Polyline &path : paths) {
        for (const Point &end : {path.first_point(), path.last_point()})
            CHECK(std::any_of(deposited.begin(), deposited.end(),
                             [&](const ExPolygon &polygon) { return polygon.contains(end); }));
        append(deposited, union_ex(offset(path, float(scale_(fill->spacing + params.resolution)),
                                        Slic3r::jtRound, DefaultLineMiterLimit, Slic3r::etOpenRound)));
        deposited = union_ex(deposited);
    }
}

TEST_CASE("High-overlap arc families restart beyond the clipped parent bead", "[Fill][ArcOverhang][Recursive][Coverage]")
{
    // The near corner forces a second family to grow from printed beads,
    // not from the narrow strip of lower-layer material along the left.
    const ExPolygon region(Points{
        Point::new_scale(0., 0.), Point::new_scale(9., 0.), Point::new_scale(9., 4.),
        Point::new_scale(28., 4.), Point::new_scale(28., 14.), Point::new_scale(0., 14.)});
    const ExPolygons foundation{ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(0.6, 0.),
        Point::new_scale(0.6, 14.), Point::new_scale(0., 14.)})};
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    constexpr double width = 0.45;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = width;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 50.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));

    // No course may rely on a future bead or exceed the bonded reach.
    const double reach = width * (1. - config.arc_overhang_overlap.value / 200.);
    ExPolygons deposited = offset_ex(foundation, float(scale_(0.4 * width)));
    for (const Polyline &path : paths) {
        CHECK(diff_pl(Polylines{path}, deposited).empty());
        append(deposited, union_ex(offset(path, float(scale_(reach + params.resolution)),
                                          Slic3r::jtRound, scale_(0.0001), Slic3r::etOpenRound)));
        deposited = union_ex(deposited);
    }
    ExPolygons covered = union_ex(offset(paths, float(scale_(0.5 * width))));
    append(covered, foundation);
    CHECK(opening_ex(diff_ex(ExPolygons{region}, union_ex(covered)), float(scale_(0.75 * width))).empty());
}

TEST_CASE("Recursive arc growth preserves coverage and coherent families", "[Fill][ArcOverhang][Recursive][Coverage]")
{
    const bool narrow = GENERATE(false, true);
    const double wide_span = narrow ? 40. : GENERATE(40., 80.);
    const double bridge_angle = narrow ? GENERATE(0., 0.5 * M_PI) : 0.;
    const bool both_ends = narrow ? GENERATE(false, true) : false;
    CAPTURE(narrow);
    CAPTURE(bridge_angle);
    CAPTURE(both_ends);
    CAPTURE(wide_span);
    const ExPolygon region(narrow ? Points{
        Point::new_scale(0., 0.), Point::new_scale(4.5, 0.),
        Point::new_scale(4.5, 40.), Point::new_scale(0., 40.)} : Points{
        Point::new_scale(0., 0.), Point::new_scale(30., 0.),
        Point::new_scale(30., 10.), Point::new_scale(wide_span, 10.),
        Point::new_scale(wide_span, 40.), Point::new_scale(0., 40.)});
    ExPolygons foundation{ExPolygon(narrow ? Points{
        Point::new_scale(0., 0.), Point::new_scale(4.5, 0.),
        Point::new_scale(4.5, 0.6), Point::new_scale(0., 0.6)} : Points{
        Point::new_scale(0., 0.), Point::new_scale(0.6, 0.),
        Point::new_scale(0.6, 40.), Point::new_scale(0., 40.)})};
    if (both_ends)
        foundation.emplace_back(Points{
            Point::new_scale(0., 39.4), Point::new_scale(4.5, 39.4),
            Point::new_scale(4.5, 40.), Point::new_scale(0., 40.)});
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = bridge_angle;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    Polylines starter_wall{Polyline(Points{
        Point::new_scale(0., 0.225), Point::new_scale(4.5, 0.225)})};
    if (both_ends)
        starter_wall.emplace_back(Points{
            Point::new_scale(0., 39.775), Point::new_scale(4.5, 39.775)});
    if (narrow) {
        params.arc_obstacle_paths = &starter_wall;
        params.arc_support_paths = &starter_wall;
    }
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    ExPolygons covered = union_ex(offset(paths, float(scale_(0.5 * fill->spacing))));
    append(covered, foundation);
    const ExPolygons holes = opening_ex(diff_ex(ExPolygons{region}, union_ex(covered)),
                                        float(scale_(0.75 * fill->spacing)));
    const double missing = std::accumulate(holes.begin(), holes.end(), 0.,
        [](double sum, const ExPolygon &hole) { return sum + std::abs(hole.area()); });
    if (const char *diagnostic = std::getenv("ORCA_ARC_REGRESSION_SVG")) {
        SVG svg(diagnostic, get_extents(region));
        svg.draw(region, "white");
        svg.draw(paths, "blue", scale_(0.08));
        svg.draw(holes, "red");
        svg.Close();
    }
    CHECK(missing < 0.005 * std::abs(region.area()));
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));

    // Exclude the large primary family: recursive restarts themselves must
    // predominantly form concentric courses, not a field of one-ring seeds.
    Vec2d primary_center = Vec2d::Zero(), family_center = Vec2d::Zero();
    bool first = true;
    size_t rings = 0;
    double radius = 0., family_length = 0., recursive_length = 0., grouped_length = 0.;
    const auto finish_family = [&] {
        if (!first && (family_center - primary_center).norm() > 0.02) {
            recursive_length += family_length;
            if (rings >= 3) grouped_length += family_length;
        }
    };
    for (const Polyline &path : paths) {
        if (path.points.size() < 3) {
            // Short straight fragments cannot count as concentric courses.
            recursive_length += unscale<double>(path.length());
            continue;
        }
        const Vec2d a = path.points[0].cast<double>() * SCALING_FACTOR;
        const Vec2d b = path.points[path.points.size() / 3].cast<double>() * SCALING_FACTOR;
        const Vec2d c = path.points[2 * path.points.size() / 3].cast<double>() * SCALING_FACTOR;
        const Vec2d center = Geometry::circle_center(a, b, c, 1e-10);
        const double current_radius = (a - center).norm();
        // A narrow bridge also has a coherent family when equal-radius arches
        // translate by one pitch. Do not mistake that uniform backbone for
        // unrelated concentric restarts just because its centers move.
        const double center_step = (center - family_center).norm();
        const bool translated = narrow && !first && std::abs(current_radius - radius) < 0.02 &&
            center_step > 0.25 * fill->spacing && center_step < 1.5 * fill->spacing;
        if (first || (!translated && center_step > 0.02)) {
            finish_family();
            if (first) primary_center = center;
            first = false;
            family_center = center;
            family_length = 0.;
            rings = 1;
        } else if (translated || current_radius > radius + 0.5 * fill->spacing * 0.75) {
            ++rings;
        }
        if (translated) family_center = center;
        radius = current_radius;
        family_length += unscale<double>(path.length());
    }
    finish_family();
    REQUIRE(recursive_length > 0.);
    CAPTURE(grouped_length, recursive_length);
    CHECK(grouped_length > 0.65 * recursive_length);
    if (!narrow) {
        std::string overlap_details;
        const bool overlapping = arc_paths_have_sustained_endpoint_retrace(
            paths, scale_(0.4 * fill->spacing), scale_(0.65 * fill->spacing),
            false, &overlap_details, true, scale_(4. * fill->spacing));
        INFO(overlap_details);
        CHECK_FALSE(overlapping);
    }
}

TEST_CASE("Arc bodies grow from previously deposited material", "[Fill][ArcOverhang][Recursive][Regression]")
{
    const bool narrow = GENERATE(false, true);
    const double rotation = narrow ? GENERATE(0., M_PI / 3.) : 0.;
    CAPTURE(narrow, rotation);
    ExPolygon region(narrow ? Points{
        Point::new_scale(0., 0.), Point::new_scale(8., 0.),
        Point::new_scale(8., 40.), Point::new_scale(0., 40.)} : Points{
        Point::new_scale(0., 0.), Point::new_scale(30., 0.),
        Point::new_scale(30., 10.), Point::new_scale(40., 10.),
        Point::new_scale(40., 40.), Point::new_scale(0., 40.)});
    ExPolygons foundation{ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(0.6, 0.),
        Point::new_scale(0.6, 40.), Point::new_scale(0., 40.)})};
    region.rotate(rotation);
    expolygons_rotate(foundation, rotation);
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = rotation;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    ExPolygons covered = union_ex(offset(paths, float(scale_(0.5 * fill->spacing))));
    append(covered, foundation);
    const ExPolygons holes = opening_ex(diff_ex(ExPolygons{region}, union_ex(covered)),
                                       float(scale_(0.75 * fill->spacing)));
    const double missing_mm2 = std::accumulate(holes.begin(), holes.end(), 0.,
        [](double sum, const ExPolygon &hole) { return sum + std::abs(hole.area()); }) *
        SCALING_FACTOR * SCALING_FACTOR;
    CAPTURE(missing_mm2);
    // Safety clipping can leave residuals in this arc-only fixture. Bound
    // their area as well as validating the deposited prefix; this does not
    // replace model-coverage checks on the complete sliced layer.
    CHECK(missing_mm2 < 0.01 * std::abs(region.area()) * SCALING_FACTOR * SCALING_FACTOR);
    // Lower-layer footprint plus less than half of the new bead's width:
    // the first course must retain overlap, not be wholly inside the support.
    ExPolygons deposited = offset_ex(foundation, float(scale_(0.4 * fill->spacing)),
                                    Slic3r::jtRound, scale_(0.0001));
    double unsupported_length = 0.;
    double longest_unsupported = 0.;
    double short_restart_length = 0.;
    for (const Polyline &path : paths) {
        // A short fully grounded path is harmless, but a free-air restart
        // cannot count the same sub-bead run as both its entry and exit lead.
        if (path.length() + scale_(params.resolution) < scale_(1.5 * fill->spacing)) {
            for (const Polyline &part : diff_pl(Polylines{path}, foundation))
                short_restart_length += unscale<double>(part.length());
        }
        // Check the complete path against the printed prefix, not just its
        // anchored ends. An outer arc cannot borrow support from future inner
        // rings. Allow the configured tessellation tolerance in bead contact.
        for (const Polyline &unsupported : diff_pl(Polylines{path}, deposited)) {
            const double length = unscale<double>(unsupported.length());
            unsupported_length += length;
            longest_unsupported = std::max(longest_unsupported, length);
        }
        // Bead bodies include deposited round caps. Endpoint anchoring is
        // checked separately with butt-ended corridors in the lead tests.
        append(deposited, union_ex(offset(Polylines{path}, float(scale_(fill->spacing + params.resolution)),
                                         Slic3r::jtRound, scale_(0.0001), Slic3r::etOpenRound)));
        deposited = union_ex(deposited);
    }
    // Polygon offsets and sampled support checks differ at tangent contacts.
    // No gap may exceed one support sample; total error is sub-bead as well.
    CHECK(longest_unsupported < 0.05 * fill->spacing);
    CHECK(unsupported_length < 0.1 * fill->spacing);
    CHECK(short_restart_length < params.resolution);
}

TEST_CASE("Short recursive bridge arcs remain attached to the deposited prefix",
          "[Fill][ArcOverhang][Narrow][SagRisk][Regression]")
{
    // A clipped can-cover bridge has small concave pockets between its main
    // arches and retained walls. A rectangle alone does not exercise them.
    const std::string fixture = GENERATE("arc_overhang_narrow_pocket.txt", "arc_overhang_narrow_pocket_2.txt");
    CAPTURE(fixture);
    std::ifstream input(std::string(TEST_DATA_DIR) + "/" + fixture);
    REQUIRE(input.good());
    double width = 0., angle = 0.;
    ExPolygon region;
    ExPolygons foundation;
    Polylines walls;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream fields(line);
        std::string kind;
        fields >> kind;
        if (kind == "begin") {
            fields >> width >> angle;
            continue;
        }
        Points points;
        double x, y;
        while (fields >> x >> y) points.push_back(Point::new_scale(x, y));
        if (kind == "region") region.contour = Polygon(std::move(points));
        else if (kind == "hole") region.holes.emplace_back(std::move(points));
        else if (kind == "root") foundation.emplace_back(std::move(points));
        else if (kind == "root_hole") {
            REQUIRE_FALSE(foundation.empty());
            foundation.back().holes.emplace_back(std::move(points));
        } else if (kind == "support") walls.emplace_back(std::move(points));
    }
    REQUIRE(width > 0.);
    REQUIRE_FALSE(region.empty());
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = angle - 0.5 * M_PI;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = width;
    fill->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.arc_anchor_regions = &foundation;
    params.arc_root_anchor_regions = &foundation;
    params.arc_support_paths = &walls;
    params.arc_obstacle_paths = &walls;
    const Polylines paths = fill->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    // This tests a geometric sag risk, not a thermal prediction: a short
    // restart must not borrow support from a later path or just its endpoints.
    ExPolygons deposited = offset_ex(foundation, float(scale_(0.4 * width)),
                                    Slic3r::jtRound, scale_(0.0001));
    append(deposited, union_ex(offset(walls,
        float(scale_(width * (1. - config.arc_overhang_overlap.value / 200.) + params.resolution)),
        Slic3r::jtRound, scale_(0.0001), Slic3r::etOpenRound)));
    double longest_unsupported = 0.;
    size_t short_paths = 0;
    for (const Polyline &path : paths) {
        if (path.length() < scale_(5. * width)) {
            ++short_paths;
            for (const Polyline &unsupported : diff_pl(Polylines{path}, deposited))
                longest_unsupported = std::max(longest_unsupported, unscale<double>(unsupported.length()));
        }
        append(deposited, union_ex(offset(Polylines{path},
            float(scale_(width * (1. - config.arc_overhang_overlap.value / 200.) + params.resolution)),
            Slic3r::jtRound, scale_(0.0001), Slic3r::etOpenRound)));
        deposited = union_ex(deposited);
    }
    CHECK(short_paths > 0);
    CHECK(longest_unsupported < 0.05 * width);
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    ExPolygons covered = union_ex(offset(paths, float(scale_(0.5 * width))));
    append(covered, union_ex(offset(walls, float(scale_(0.5 * width)))));
    append(covered, foundation);
    const ExPolygons holes = opening_ex(diff_ex(ExPolygons{region}, union_ex(covered)),
                                       float(scale_(0.75 * width)));
    double missing = 0.;
    for (const ExPolygon &hole : holes) missing += std::abs(hole.area());
    CHECK(missing < 0.01 * std::abs(region.area()));
}

TEST_CASE("Opposing bridge crowns do not deposit the middle course twice", "[Fill][ArcOverhang][Narrow][Regression]")
{
    // At 25% overlap the two 0.3375 mm-pitch families would end with
    // only about 0.10 mm between their crowns at this span.
    constexpr double length = 28.04;
    const auto strip = [](double y0, double y1) {
        return ExPolygon(Points{Point::new_scale(0., y0), Point::new_scale(4.5, y0),
                                Point::new_scale(4.5, y1), Point::new_scale(0., y1)});
    };
    const ExPolygons roots{strip(0., 0.6), strip(length - 0.6, length)};
    Surface surface(stBottomBridge, strip(0., length));
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
    fill->spacing = 0.45;
    fill->bounding_box = get_extents(surface.expolygon);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = 25.;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.003f;
    params.config = &config;
    params.extrusion_role = erArcBridge;
    params.arc_anchor_regions = params.arc_root_anchor_regions = &roots;
    const Polylines paths = fill->fill_surface(&surface, params);
    double lower = 0., upper = length;
    for (const Polyline &path : paths) {
        if (std::abs(path.first_point().x() - path.last_point().x()) < scale_(3.8)) continue;
        const BoundingBox bounds = get_extents(path);
        if (path.first_point().y() < scale_(0.5 * length))
            lower = std::max(lower, unscale<double>(bounds.max.y()));
        else
            upper = std::min(upper, unscale<double>(bounds.min.y()));
    }
    CHECK(upper - lower >= 0.5 * fill->spacing - 2. * params.resolution);
    CHECK(upper - lower <= fill->spacing);
}

TEST_CASE("Narrow bridge grows tight arcs from available end foundations", "[Fill][ArcOverhang][Narrow]")
{
    const double length = GENERATE(12., 40.);
    const double overlap = GENERATE(0., 25.);
    const bool both_ends = GENERATE(false, true);
    const bool retained_walls = GENERATE(false, true);
    const bool explicit_roots = GENERATE(false, true);
    CAPTURE(length, overlap, both_ends, retained_walls, explicit_roots);
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(4.5, 0.),
        Point::new_scale(4.5, length),
        Point::new_scale(0., length)
    });
    ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(4.5, 0.),
            Point::new_scale(4.5, 0.6),
            Point::new_scale(0., 0.6)
        }),
        ExPolygon(Points{
            Point::new_scale(0., length - 0.6),
            Point::new_scale(4.5, length - 0.6),
            Point::new_scale(4.5, length),
            Point::new_scale(0., length)
        })
    };
    if (!both_ends)
        supported.pop_back();
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = overlap;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    if (explicit_roots)
        params.arc_root_anchor_regions = &supported;

    Polylines walls{Polyline(Points{Point::new_scale(0., 0.225), Point::new_scale(4.5, 0.225)})};
    if (both_ends)
        walls.emplace_back(Points{Point::new_scale(0., length - 0.225), Point::new_scale(4.5, length - 0.225)});
    if (retained_walls) {
        params.arc_obstacle_paths = &walls;
        params.arc_support_paths = &walls;
    }

    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline &path) {
        return path.first_point().y() <= scale_(0.65);
    }));
    if (both_ends)
        CHECK(std::any_of(paths.begin(), paths.end(), [length](const Polyline &path) {
            return path.first_point().y() >= scale_(length - 0.65);
        }));

    const double spacing = scale_(filler->spacing);
    size_t tight_path_count = 0;
    for (const Polyline &path : paths) {
        if (path.points.size() < 3)
            continue;
        const Line chord(path.first_point(), path.last_point());
        if ((path.last_point() - path.first_point()).cast<double>().norm() < 4. * spacing)
            continue;
        double max_sagitta_squared = 0.;
        for (const Point &point : path.points)
            max_sagitta_squared = std::max(max_sagitta_squared, chord.distance_to_squared(point));
        if (max_sagitta_squared >= std::pow(1.2 * spacing, 2))
            ++tight_path_count;
    }
    // The complete large family is the printable backbone. The later family
    // from the opposite support must still contribute tighter arches instead
    // of leaving every narrow-span path as a shallow chord.
    CHECK(tight_path_count > 0);

    // Independently rounding both supported half-families down used to leave a
    // complete missing arch where they met. The phase-aligned opposite family
    // must reach within one deposited bead of the first family at the bridge
    // midpoint; demanding a rectangular footprint here would incorrectly
    // reject the deliberately curved space inside each arch.
    const double midpoint_y = scale_(0.5 * length);
    double lower_reach = std::numeric_limits<double>::lowest();
    double upper_reach = std::numeric_limits<double>::max();
    for (const Polyline &path : paths) {
        for (const Point &point : path.points) {
            const double y = point.y();
            if (y <= midpoint_y)
                lower_reach = std::max(lower_reach, y);
            if (y >= midpoint_y)
                upper_reach = std::min(upper_reach, y);
        }
    }
    REQUIRE(lower_reach > std::numeric_limits<double>::lowest());
    REQUIRE(upper_reach < std::numeric_limits<double>::max());
    CHECK(upper_reach - lower_reach <= spacing);
    ExPolygons covered = union_ex(offset(paths, float(0.52 * spacing)));
    append(covered, supported);
    const ExPolygons holes = opening_ex(diff_ex(ExPolygons{expolygon}, union_ex(covered)),
                                        float(0.75 * spacing));
    const double missing = std::accumulate(holes.begin(), holes.end(), 0.,
        [](double sum, const ExPolygon &hole) { return sum + std::abs(hole.area()); });
    CHECK(missing < 0.08 * std::abs(expolygon.area()));
}

TEST_CASE("Rotating a narrow bridge preserves its coherent arc layout", "[Fill][ArcOverhang][ArcPocketOrientation]")
{
    const auto generate = [](double angle) {
        ExPolygon region(Points{Point::new_scale(0., 0.), Point::new_scale(4.5, 0.),
            Point::new_scale(4.5, 24.), Point::new_scale(0., 24.)});
        ExPolygons foundation{
            ExPolygon(Points{Point::new_scale(0., 0.), Point::new_scale(4.5, 0.),
                Point::new_scale(4.5, 0.6), Point::new_scale(0., 0.6)}),
            ExPolygon(Points{Point::new_scale(0., 23.4), Point::new_scale(4.5, 23.4),
                Point::new_scale(4.5, 24.), Point::new_scale(0., 24.)})};
        region.rotate(angle);
        expolygons_rotate(foundation, angle);
        Surface surface(stBottomBridge, region);
        surface.bridge_angle = angle;
        std::unique_ptr<Fill> fill(Fill::new_from_type("arc-overhang"));
        fill->spacing = 0.45;
        fill->bounding_box = get_extents(region);
        PrintRegionConfig config;
        config.arc_overhang_recursive_fill.value = true;
        config.arc_overhang_overlap.value = 25.;
        FillParams params;
        params.density = 1.f;
        params.resolution = 0.003f;
        params.config = &config;
        params.arc_anchor_regions = &foundation;
        params.arc_root_anchor_regions = &foundation;
        return fill->fill_surface(&surface, params);
    };
    const double angle = GENERATE(M_PI / 6., M_PI / 3.);
    const Polylines baseline = generate(0.);
    const Polylines rotated = generate(angle);
    REQUIRE_FALSE(baseline.empty());
    REQUIRE_FALSE(rotated.empty());
    CAPTURE(angle, baseline.size(), rotated.size());
    CHECK(rotated.size() <= baseline.size() * 1.15 + 2);
    const auto length = [](const Polylines &paths) {
        return std::accumulate(paths.begin(), paths.end(), 0.,
            [](double sum, const Polyline &path) { return sum + path.length(); });
    };
    CHECK(length(rotated) >= 0.98 * length(baseline));
    CHECK_FALSE(arc_paths_have_proper_crossing(rotated));
}

TEST_CASE("Long narrow arc overhang retains complete primary coverage", "[Fill][ArcOverhang][Coverage][Performance]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(120., 0.),
        Point::new_scale(120., 8.),
        Point::new_scale(0., 8.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(2., 0.),
            Point::new_scale(2., 8.),
            Point::new_scale(0., 8.)
        }),
        ExPolygon(Points{
            Point::new_scale(118., 0.),
            Point::new_scale(120., 0.),
            Point::new_scale(120., 8.),
            Point::new_scale(118., 8.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    const coord_t spacing = scale_(filler->spacing);
    const auto check_coverage = [&](bool recursive_fill) {
        INFO("recursive fill: " << recursive_fill);
        config.arc_overhang_recursive_fill.value = recursive_fill;
        const Polylines paths = filler->fill_surface(&surface, params);
        REQUIRE_FALSE(paths.empty());
        CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline &path) {
            return path.first_point().x() <= scale_(2.05);
        }));
        CHECK(std::any_of(paths.begin(), paths.end(), [](const Polyline &path) {
            return path.first_point().x() >= scale_(117.95);
        }));

        for (size_t path_idx = 0; path_idx < paths.size(); ++path_idx) {
            const Polyline &path = paths[path_idx];
            if (path.points.size() < 3)
                continue;
            const Line chord(path.first_point(), path.last_point());
            if (chord.length() < 4. * spacing)
                continue;
            double max_sagitta_squared = 0.;
            for (const Point &point : path.points)
                max_sagitta_squared = std::max(
                    max_sagitta_squared, chord.distance_to_squared(point));
            // Bounded-radius chained families must remain visibly curved. A
            // long clipped segment with less than one line width of curvature
            // behaves like the sagging straight bridges this pattern replaces.
            INFO("path index: " << path_idx
                 << ", path length: " << unscale<double>(path.length())
                 << ", chord length: " << unscale<double>(chord.length()));
            CHECK(max_sagitta_squared >= double(spacing) * double(spacing));
        }

        ExPolygons covered = union_ex(offset(paths, float(0.52 * spacing)));
        append(covered, supported);
        ExPolygons uncovered = diff_ex(ExPolygons{expolygon}, union_ex(covered));
        uncovered = opening_ex(uncovered, float(0.75 * spacing));
        const double uncovered_area = std::accumulate(
            uncovered.begin(), uncovered.end(), 0.,
            [](double total, const ExPolygon &part) {
                return total + std::abs(part.area());
            });
        CHECK(uncovered_area < 0.02 * std::abs(expolygon.area()));
        CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    };
    check_coverage(false);
    check_coverage(true);
}

TEST_CASE("Arc overlap reduces free-air line pitch", "[Fill][ArcOverhang][Spacing]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(40., 0.),
        Point::new_scale(40., 8.),
        Point::new_scale(0., 8.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(2., 0.),
            Point::new_scale(2., 8.),
            Point::new_scale(0., 8.)
        }),
        ExPolygon(Points{
            Point::new_scale(38., 0.),
            Point::new_scale(40., 0.),
            Point::new_scale(40., 8.),
            Point::new_scale(38., 8.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = false;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    config.arc_overhang_overlap.value = 0.;
    const Polylines touching_paths = filler->fill_surface(&surface, params);
    config.arc_overhang_overlap.value = 20.;
    const Polylines overlapping_paths = filler->fill_surface(&surface, params);

    REQUIRE_FALSE(touching_paths.empty());
    CHECK(overlapping_paths.size() > touching_paths.size());
}

TEST_CASE("Recursive arc refinement follows the complete large family", "[Fill][ArcOverhang][Recursive][Ordering]")
{
    const ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(80., 0.),
        Point::new_scale(80., 8.),
        Point::new_scale(0., 8.)
    });
    const ExPolygons supported{
        ExPolygon(Points{
            Point::new_scale(0., 0.),
            Point::new_scale(0.6, 0.),
            Point::new_scale(0.6, 8.),
            Point::new_scale(0., 8.)
        })
    };
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;
    params.arc_anchor_regions = &supported;

    config.arc_overhang_recursive_fill.value = false;
    const Polylines primary_paths = filler->fill_surface(&surface, params);
    config.arc_overhang_recursive_fill.value = true;
    const Polylines recursive_paths = filler->fill_surface(&surface, params);

    REQUIRE_FALSE(primary_paths.empty());
    REQUIRE(recursive_paths.size() >= primary_paths.size());
    // Recursive output is deliberately append-only: the complete large family
    // remains the prefix, and smaller gap-filling arches follow it.
    for (size_t path_idx = 0; path_idx < primary_paths.size(); ++path_idx)
        CHECK(recursive_paths[path_idx].points == primary_paths[path_idx].points);

    const coord_t spacing = scale_(filler->spacing);
    ExPolygons covered = union_ex(offset(primary_paths, float(0.52 * spacing)));
    append(covered, supported);
    ExPolygons uncovered = diff_ex(ExPolygons{expolygon}, union_ex(covered));
    uncovered = opening_ex(uncovered, float(0.75 * spacing));
    const double uncovered_area = std::accumulate(
        uncovered.begin(), uncovered.end(), 0.,
        [](double total, const ExPolygon &part) {
            return total + std::abs(part.area());
        });
    CHECK(uncovered_area < 0.02 * std::abs(expolygon.area()));
}

TEST_CASE("Arc crossing audit detects crossings after spatial sorting",
          "[Fill][ArcOverhang][Audit][Regression]")
{
    const Polyline rising(Points{Point::new_scale(0., 0.), Point::new_scale(10., 10.)});
    const Polyline falling(Points{Point::new_scale(0., 10.), Point::new_scale(10., 0.)});
    CHECK(arc_paths_have_proper_crossing(Polylines{rising, falling}));
    const Polyline separate(Points{Point::new_scale(20., 0.), Point::new_scale(30., 10.)});
    CHECK_FALSE(arc_paths_have_proper_crossing(Polylines{rising, separate}));
    const Polyline self_crossing(Points{Point::new_scale(10., 10.), Point::new_scale(0., 0.),
                                      Point::new_scale(0., 10.), Point::new_scale(10., 0.)});
    CHECK(arc_paths_have_proper_crossing(Polylines{self_crossing}));
    const Polyline terminal(Points{Point::new_scale(0., 0.), Point::new_scale(1., 0.)});
    const Polyline near_end(Points{Point::new_scale(0.99, -1.), Point::new_scale(0.99, 1.)});
    CHECK(arc_paths_have_proper_crossing(Polylines{terminal, near_end}, nullptr, scale_(0.005)));
    const Polyline endpoint_contact(Points{Point::new_scale(1., -1.), Point::new_scale(1., 1.)});
    CHECK_FALSE(arc_paths_have_proper_crossing(Polylines{terminal, endpoint_contact}, nullptr, scale_(0.005)));
}

TEST_CASE("Infill reports completion beyond its starting percentage",
          "[Fill][Progress][Regression]")
{
    Model model;
    Print print;
    Test::init_print({make_cube(8., 8., 2.)}, print, model, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"top_surface_z_mode", "disabled"}, {"fill_density", "15%"}
    });
    std::atomic<bool> reported_completion{false};
    print.set_status_callback([&](const PrintBase::SlicingStatus &status) {
        if (status.percent > 35 && status.percent < 40 && !status.text.empty())
            reported_completion.store(true);
    });
    print.process();
    CHECK(reported_completion.load());
}

TEST_CASE("Arc progress preserves paths and allows cancellation inside a family",
          "[Fill][ArcOverhang][Progress][Regression]")
{
    Surface surface(stBottomBridge, ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(8., 0.),
        Point::new_scale(8., 6.), Point::new_scale(0., 6.)}));
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(surface.expolygon);
    FillParams params;
    params.density = 1.f;
    const Polylines original = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(original.empty());
    size_t reported = 0;
    bool invalid_count = false;
    const FillProgressCallback progress = [&](FillProgressStage, size_t current, size_t total) {
        ++reported;
        invalid_count |= total == 0 || current > total;
    };
    params.progress = &progress;
    const Polylines observed = filler->fill_surface(&surface, params);
    REQUIRE(observed.size() == original.size());
    for (size_t i = 0; i < original.size(); ++i)
        CHECK(observed[i].points == original[i].points);
    CHECK(reported > 1);
    CHECK_FALSE(invalid_count);
    struct Cancelled {};
    const FillProgressCallback cancel = [](FillProgressStage stage, size_t current, size_t) {
        if (stage == FillProgressStage::GenerateArcs && current > 0)
            throw Cancelled{};
    };
    params.progress = &cancel;
    CHECK_THROWS_AS(filler->fill_surface(&surface, params), Cancelled);
}

TEST_CASE("Arc layer progress forwards ring and candidate checks inside an island",
          "[Fill][ArcOverhang][Progress][LayerGenerationProgress]")
{
    TriangleMesh post = make_cube(10., 20., 1.);
    TriangleMesh roof = make_cube(30., 20., 1.);
    roof.translate(-10., 0., 1.);
    post.merge(roof);
    Print print;
    Test::init_and_process_print({post}, print, {
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"arc_overhang_enabled", "1"}, {"arc_overhang_recursive_fill", "1"},
        {"arc_overhang_bridge_distance", "0"}, {"arc_overhang_min_overhang_distance", "0"},
        {"enable_support", "0"}
    });
    const auto arc_paths = [](const Layer &layer) {
        std::vector<Points3> paths;
        for (const LayerRegion *region : layer.regions())
            for (const ExtrusionPath *path : test_extrusion_paths(region->fills))
                if (is_arc_fill(path->role())) paths.push_back(path->polyline.points);
        return paths;
    };
    auto &layers = print.get_object(size_t(0))->layers();
    const auto found = std::find_if(layers.begin(), layers.end(), [&](const Layer *layer) {
        return !arc_paths(*layer).empty();
    });
    REQUIRE(found != layers.end());
    Layer &layer = **found;
    // Run both variants before the downstream path simplification pass.
    layer.make_fills(nullptr);
    const auto original = arc_paths(layer);
    REQUIRE_FALSE(original.empty());
    size_t rings = 0, checks = 0;
    const FillProgressCallback count = [&](FillProgressStage stage, size_t current, size_t) {
        if (stage == FillProgressStage::GenerateArcs && current > 0) ++rings;
        if (stage == FillProgressStage::ValidateArcs) ++checks;
    };
    layer.make_fills(nullptr, nullptr, &count);
    CHECK(arc_paths(layer) == original);
    CHECK(rings > 1);
    CHECK(checks > 1);

    // A callback flattened to island ordinals would never see ValidateArcs.
    struct Cancelled {};
    const FillProgressCallback cancel = [](FillProgressStage stage, size_t, size_t) {
        if (stage == FillProgressStage::ValidateArcs) throw Cancelled{};
    };
    CHECK_THROWS_AS(layer.make_fills(nullptr, nullptr, &cancel), Cancelled);
}

TEST_CASE("Recursive arc families cover a wide roof without unbounded root growth",
          "[Fill][ArcOverhang][Recursive][BoundedRadius][Regression]")
{
    const ExPolygon region(Points{Point::new_scale(0., 0.), Point::new_scale(50., 0.),
                                  Point::new_scale(50., 30.), Point::new_scale(0., 30.)});
    const ExPolygons support{ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(0.8, 0.),
        Point::new_scale(0.8, 30.), Point::new_scale(0., 30.)})};
    Surface surface(stBottomBridge, region);
    surface.bridge_angle = 0.;
    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(region);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    FillParams params;
    params.config = &config;
    params.density = 1.f;
    params.resolution = 0.01f;
    params.arc_anchor_regions = &support;
    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());
    double maximum_radius = 0.;
    for (const Polyline &path : paths) {
        if (path.points.size() < 3 || path.length() < scale_(4.))
            continue;
        const Vec2d a = (path.points[path.points.size() / 2] - path.first_point()).cast<double>();
        const Vec2d b = (path.last_point() - path.first_point()).cast<double>();
        const double cross = std::abs(a.x() * b.y() - a.y() * b.x());
        maximum_radius = std::max(maximum_radius, cross > 0. ?
            a.norm() * b.norm() * (b - a).norm() / (2. * cross) :
            std::numeric_limits<double>::infinity());
    }
    // Keep the initial seed bounded even when supported children can grow
    // beyond it; extending a child must not change root qualification.
    // Measure curvature, not chord length: a large circle clipped to a short
    // strip can have a small chord while being almost straight.
    CHECK(maximum_radius <= scale_(15.2));
    CHECK_FALSE(arc_paths_have_proper_crossing(paths));
    ExPolygons covered = union_ex(offset(paths, float(scale_(0.45 * 0.52))));
    append(covered, support);
    const ExPolygons missing = opening_ex(diff_ex(ExPolygons{region}, union_ex(covered)),
                                          float(scale_(0.45 * 0.75)));
    double missing_area = 0.;
    for (const ExPolygon &part : missing)
        missing_area += std::abs(part.area());
    CHECK(missing_area < 0.02 * std::abs(region.area()));
}

TEST_CASE("Fitted recursive arcs retain terminal clearance after coordinate rounding",
          "[Fill][ArcOverhang][ArcFitting][Regression]")
{
    const double resolution = GENERATE(0.01, 0.05);
    const double origin = GENERATE(0., 0.0004);
    const double width = GENERATE(4.5, 50.);
    Surface surface(stBottomBridge, ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(width, 0.),
        Point::new_scale(width, 30.), Point::new_scale(0., 30.)}));
    surface.bridge_angle = 0.;
    const ExPolygons support{ExPolygon(Points{
        Point::new_scale(0., 0.), Point::new_scale(width < 10. ? width : 0.8, 0.),
        Point::new_scale(width < 10. ? width : 0.8, width < 10. ? 0.8 : 30.),
        Point::new_scale(0., width < 10. ? 0.8 : 30.)})};
    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(surface.expolygon);
    PrintRegionConfig config;
    config.arc_overhang_recursive_fill.value = true;
    config.arc_overhang_overlap.value = width < 10. ? 25. : 0.;
    FillParams params;
    params.config = &config;
    params.density = 1.f;
    params.resolution = float(resolution);
    params.arc_anchor_regions = &support;
    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());

    // Independently reconstruct XY/IJ rounding, rather than inspecting only
    // the unfitted points. The former audit allowed half a bead at endpoints,
    // masking the micron-scale crossings created by fitting terminal arcs.
    const auto rounded = [](const Vec2d &point) -> Point {
        return Point::new_scale(std::round(point.x() * 1000.) / 1000.,
                                std::round(point.y() * 1000.) / 1000.);
    };
    const Vec2d shift(origin, origin);
    Polylines emitted;
    for (const Polyline &path : paths) {
        Polyline output;
        output.append(rounded(unscale(path.first_point()) + shift));
        for (const PathFittingData &fit : path.fitting_result) {
            if (fit.path_type == EMovePathType::Linear_move) {
                for (size_t i = fit.start_point_index + 1; i <= fit.end_point_index; ++i)
                    output.append(rounded(unscale(path.points[i]) + shift));
                continue;
            }
            const Vec2d start = unscale(output.last_point());
            const Vec2d center = start + unscale(rounded(unscale(Point(fit.arc_data.center - fit.arc_data.start_point))));
            const Point end_point = rounded(unscale(fit.arc_data.end_point) + shift);
            const Vec2d end = unscale(end_point);
            const double radius = (start - center).norm();
            const double start_angle = std::atan2(start.y() - center.y(), start.x() - center.x());
            const double end_angle = std::atan2(end.y() - center.y(), end.x() - center.x());
            const double sign = fit.path_type == EMovePathType::Arc_move_ccw ? 1. : -1.;
            double sweep = sign * (end_angle - start_angle);
            if (sweep <= 0.) sweep += 2. * M_PI;
            const size_t steps = std::max<size_t>(2, size_t(std::ceil(sweep / (2. * std::acos(std::clamp(1. - 0.0005 / radius, -1., 1.))))));
            for (size_t i = 1; i < steps; ++i) {
                const double angle = start_angle + sign * sweep * double(i) / double(steps);
                output.append(Point::new_scale(center.x() + radius * std::cos(angle),
                                               center.y() + radius * std::sin(angle)));
            }
            output.append(end_point);
        }
        if (path.fitting_result.empty())
            for (size_t i = 1; i < path.points.size(); ++i)
                output.append(rounded(unscale(path.points[i]) + shift));
        emitted.emplace_back(std::move(output));
    }
    std::string details;
    const bool crosses = arc_paths_have_proper_crossing(emitted, &details, scale_(0.005));
    CAPTURE(resolution, origin, width);
    INFO(details);
    CHECK_FALSE(crosses);
}

TEST_CASE("Recursive arc fill branches into uncovered space", "[Fill][ArcOverhang][Recursive]")
{
    ExPolygon expolygon(Points{
        Point::new_scale(0., 0.),
        Point::new_scale(30., 0.),
        Point::new_scale(30., 20.),
        Point::new_scale(0., 20.)
    });
    expolygon.holes.emplace_back(Points{
        Point::new_scale(8., 6.),
        Point::new_scale(8., 14.),
        Point::new_scale(12., 14.),
        Point::new_scale(12., 6.)
    });
    Surface surface(stBottomBridge, expolygon);
    surface.bridge_angle = 0.;

    std::unique_ptr<Fill> filler(Fill::new_from_type("arc-overhang"));
    REQUIRE(filler != nullptr);
    filler->spacing = 0.45;
    filler->bounding_box = get_extents(expolygon);

    PrintRegionConfig config;
    FillParams params;
    params.density = 1.f;
    params.resolution = 0.05f;
    params.config = &config;

    config.arc_overhang_recursive_fill.value = false;
    const Polylines root_paths = filler->fill_surface(&surface, params);
    config.arc_overhang_recursive_fill.value = true;
    const Polylines recursive_paths = filler->fill_surface(&surface, params);

    // The complete root family may leave only sub-bead pockets around the
    // hole. Recursive mode must preserve that family, but should not emit
    // unprintable micro-arcs merely to increase the path count.
    REQUIRE(recursive_paths.size() >= root_paths.size());

    const coord_t spacing = scale_(filler->spacing);
    const auto uncovered_regions = [&expolygon, spacing](const Polylines &paths) {
        ExPolygons uncovered = diff_ex(
            ExPolygons{expolygon}, union_ex(offset(paths, float(0.52 * spacing))));
        uncovered = opening_ex(uncovered, float(0.75 * spacing));
        return uncovered;
    };
    const auto uncovered_area = [&uncovered_regions](const Polylines &paths) {
        const ExPolygons uncovered = uncovered_regions(paths);
        return std::accumulate(uncovered.begin(), uncovered.end(), 0.,
            [](double total, const ExPolygon &part) { return total + std::abs(part.area()); });
    };
    const double root_uncovered_area = uncovered_area(root_paths);
    INFO("root paths: " << root_paths.size() << ", recursive paths: " << recursive_paths.size());
    INFO("root uncovered: " << root_uncovered_area << ", recursive uncovered: " << uncovered_area(recursive_paths));
    const ExPolygons recursive_uncovered = uncovered_regions(recursive_paths);
    if (const char *diagnostic = std::getenv("ORCA_ARC_REGRESSION_SVG")) {
        SVG svg(diagnostic, get_extents(expolygon));
        svg.draw(expolygon, "white");
        svg.draw(recursive_paths, "blue", 0.2 * spacing);
        svg.draw(recursive_uncovered, "red");
        svg.Close();
    }
    const auto largest_recursive_region = std::max_element(
        recursive_uncovered.begin(), recursive_uncovered.end(),
        [](const ExPolygon &lhs, const ExPolygon &rhs) {
            return std::abs(lhs.area()) < std::abs(rhs.area());
        });
    const double largest_recursive_area =
        largest_recursive_region == recursive_uncovered.end() ? 0. : std::abs(largest_recursive_region->area());
    INFO("recursive regions: " << recursive_uncovered.size() << ", largest: "
         << largest_recursive_area);
    CHECK(uncovered_area(recursive_paths) <= root_uncovered_area);
    CHECK(largest_recursive_area < 10. * double(spacing) * double(spacing));
    CHECK_FALSE(arc_paths_have_proper_crossing(root_paths));
    CHECK_FALSE(arc_paths_have_proper_crossing(recursive_paths));

    Lines printed_lines = to_lines(root_paths);
    const double maximum_anchor_distance_squared = std::pow(1.1 * spacing, 2);
    for (size_t path_idx = root_paths.size(); path_idx < recursive_paths.size(); ++path_idx) {
        double nearest_printed_distance_squared = std::numeric_limits<double>::max();
        for (const Line &line : printed_lines)
            nearest_printed_distance_squared = std::min(
                nearest_printed_distance_squared,
                line.distance_to_squared(recursive_paths[path_idx].first_point()));
        CHECK(nearest_printed_distance_squared <= maximum_anchor_distance_squared);
        append(printed_lines, to_lines(recursive_paths[path_idx]));
    }
}

TEST_CASE("Arc overhang keeps a distinct G-code feature role", "[Fill][ArcOverhang][GCode]")
{
    CHECK(ExtrusionEntity::role_to_string(erArcOverhang) == "Arc overhang");
    CHECK(ExtrusionEntity::string_to_role("Arc overhang") == erArcOverhang);
    CHECK(ExtrusionEntity::role_to_string(erArcBridge) == "Arc bridge");
    CHECK(ExtrusionEntity::string_to_role("Arc bridge") == erArcBridge);
}

TEST_CASE("Short arc path time limits speed without changing deposited geometry", "[Fill][ArcOverhang][ArcCooling]")
{
    const double minimum_print_speed = GENERATE(2., 20.);
    const double minimum_time = GENERATE(0., 2.);
    const bool automatic = GENERATE(false, true);
    const int fan_off_layers = GENERATE(0, 3);
    const double material_minimum_time = GENERATE(0., 3.);
    const double material_cover_speed = GENERATE(0., 7.);
    const double radius = GENERATE(0.2, 1., 4.);
    const ExtrusionRole role = GENERATE(erArcOverhang, erArcBridge);
    CAPTURE(minimum_time, material_minimum_time, material_cover_speed, radius, role);
    Print print;
    Test::init_and_process_print({make_cube(10., 10., 0.8)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"arc_overhang_speed", 5.}, {"arc_overhang_min_path_time", minimum_time},
        {"filament_arc_min_path_time", material_minimum_time},
        {"filament_arc_auto_cooling", automatic},
        {"close_fan_the_first_x_layers", fan_off_layers},
        {"filament_type", "PLA"}, {"filament_density", 1.24},
        {"nozzle_temperature", 215}, {"chamber_temperature", 0},
        {"arc_overhang_cooling", "100%"}, {"nozzle_diameter", 0.4},
        {"filament_arc_cover_speed", material_cover_speed},
        {"arc_overhang_overhang_speed_layers", 1}, {"arc_overhang_bridge_speed_layers", 1},
        {"outer_wall_speed", 40.}, {"inner_wall_speed", 40.}, {"internal_solid_infill_speed", 40.},
        {"slow_down_min_speed", minimum_print_speed},
        {"slow_down_for_layer_cooling", false}, {"enable_arc_fitting", false},
        {"seam_slope_type", "none"}, {"seam_start_on_inner_wall", false}
    });
    const Layer &layer = *print.objects().front()->layers()[1];
    LayerRegion &region = *layer.regions().front();
    const Vec2d center = unscale(get_extents(layer.lslices).center());
    region.fills.clear();
    // Inject one tessellated semicircle to isolate G-code speed handling from
    // the recursive fill selector. Segments must not each get the time limit.
    const Flow flow = Flow::bridging_flow(0.4f, 0.4f);
    ExtrusionPath path(role, flow.mm3_per_mm(), flow.width(), flow.height());
    for (int i = 0; i <= 20; ++i) {
        const double angle = PI * i / 20.;
        path.polyline.points.emplace_back(scale_(center.x() + radius * std::cos(angle)),
                                         scale_(center.y() + radius * std::sin(angle)), 0.);
    }
    const double length = unscale<double>(path.length());
    auto *collection = new ExtrusionEntityCollection;
    collection->append(path);
    region.fills.entities.push_back(collection);
    ScopedTemporaryFile file(".gcode");
    GCodeProcessorResult preview;
    print.export_gcode(file.string(), &preview, nullptr);
    size_t moves = 0;
    double emitted_length = 0.;
    const auto estimate = estimate_arc_cooling("PLA", 1.24, 215., 0., 100., 0.4);
    REQUIRE(estimate.has_value());
    const auto cover_estimate = estimate_arc_cooling("PLA", 1.24, 215., 0., 100., 0.45);
    REQUIRE(cover_estimate.has_value());
    const double effective_time = std::max(minimum_time, material_minimum_time);
    // With a one-layer recovery window, automatic caps have fully recovered
    // on the covering layer. Only explicit manual caps remain fixed.
    const double effective_cover_speed = material_cover_speed;
    double expected_speed = effective_time > 0. ? std::min(5., length / effective_time) : 5.;
    if (automatic && fan_off_layers <= 1 && material_minimum_time <= 0.) {
        const double floor = radius == 0.2 ? 2.5 : std::max(2.5, std::min(5., minimum_print_speed));
        expected_speed = std::min(expected_speed, std::max(floor, length / estimate->path_time));
    }
    size_t covering_moves = 0;
    size_t recovered_moves = 0;
    size_t automatic_recovered_moves = 0;
    for (size_t i = 1; i < preview.moves.size(); ++i) {
        const auto &move = preview.moves[i];
        if (automatic && material_cover_speed == 0. && move.type == EMoveType::Extrude &&
            std::abs(move.position.z() - 0.6f) < 0.001f && move.feedrate > minimum_print_speed + 0.002)
            ++automatic_recovered_moves;
        if (move.type == EMoveType::Extrude && effective_cover_speed > 0.) {
            if (std::abs(move.position.z() - 0.6f) < 0.001f) {
                ++covering_moves;
                CHECK(move.feedrate <= effective_cover_speed + 0.002);
            }
            if (std::abs(move.position.z() - 0.8f) < 0.001f && move.feedrate > effective_cover_speed + 0.002)
                ++recovered_moves;
        }
        if (move.type != EMoveType::Extrude || move.extrusion_role != role)
            continue;
        ++moves;
        emitted_length += (move.position - preview.moves[i - 1].position).norm();
        CHECK_THAT(move.feedrate, Catch::Matchers::WithinAbs(expected_speed, 0.002));
    }
    REQUIRE(moves > 1);
    if (effective_cover_speed > 0.) {
        CHECK(covering_moves > 0);
        CHECK(recovered_moves > 0);
    }
    if (automatic && material_cover_speed == 0.)
        CHECK(automatic_recovered_moves > 0);
    CHECK_THAT(emitted_length, Catch::Matchers::WithinAbs(length, 0.01));
}

TEST_CASE("Wide unsupported roofs reach the preview as arc overhangs", "[Fill][ArcOverhang][GCode]")
{
    TriangleMesh model = make_cube(10., 20., 5.);
    TriangleMesh roof  = make_cube(30., 20., 2.);
    roof.translate(-10., 0., 5.);
    model.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridge_distance", "0"},
        {"arc_overhang_min_overhang_distance", "0"},
        {"enable_support", "0"}
    });

    CHECK(print_has_arc_overhang(print));

    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    print.export_gcode(gcode_file.string(), &preview, nullptr);
    const auto first_arc = std::find_if(preview.moves.begin(), preview.moves.end(), [](const auto &move) {
        return move.type == EMoveType::Extrude && move.extrusion_role == erArcOverhang;
    });
    REQUIRE(first_arc != preview.moves.end());
    REQUIRE(first_arc != preview.moves.begin());
    CHECK(std::any_of(preview.moves.begin(), first_arc, [](const auto &move) {
        return move.type == EMoveType::Extrude && is_perimeter(move.extrusion_role);
    }));
    CHECK(std::none_of(preview.moves.begin(), preview.moves.end(), [](const auto &move) {
        return move.type == EMoveType::Extrude && move.extrusion_role == erOverhangPerimeter;
    }));

    const Vec2d arc_start = std::prev(first_arc)->position.head<2>().cast<double>();
    double minimum_bead_clearance = std::numeric_limits<double>::max();
    double previous_layer_z = std::numeric_limits<double>::lowest();
    for (auto move = preview.moves.begin(); move != first_arc; ++move)
        if (move->type == EMoveType::Extrude &&
            move->position.z() < first_arc->position.z() - 0.001)
            previous_layer_z =
                std::max(previous_layer_z, double(move->position.z()));
    REQUIRE(previous_layer_z > std::numeric_limits<double>::lowest());
    for (auto move = std::next(preview.moves.begin()); move != first_arc; ++move) {
        if (move->type != EMoveType::Extrude ||
            !is_perimeter(move->extrusion_role) ||
            std::abs(move->position.z() - previous_layer_z) > 0.001)
            continue;
        const Vec2d line_start = std::prev(move)->position.head<2>().cast<double>();
        const Vec2d line_delta =
            move->position.head<2>().cast<double>() - line_start;
        const double length_squared = line_delta.squaredNorm();
        if (length_squared == 0.)
            continue;
        const double position = std::clamp(
            (arc_start - line_start).dot(line_delta) / length_squared, 0., 1.);
        const double centerline_distance =
            (arc_start - line_start - position * line_delta).norm();
        minimum_bead_clearance = std::min(
            minimum_bead_clearance,
            centerline_distance - 0.5 * (move->width + first_arc->width));
    }
    // The first arc bead must overlap the actual perimeter emitted immediately
    // below it. A same-layer wall or broad lower-layer slice is not sufficient
    // to establish the intended shape before the path enters free air.
    INFO("first arc start: " << arc_start.x() << "," << arc_start.y()
         << ", width: " << first_arc->width
         << ", previous-layer bead clearance: "
         << minimum_bead_clearance);
    CHECK(minimum_bead_clearance <= 0.);
}

TEST_CASE("Bridge and overhang ordering can precede walls on only the affected layer", "[Fill][ArcOverhang][GCode][Ordering]")
{
    const bool use_arc_overhangs = GENERATE(false, true);
    CAPTURE(use_arc_overhangs);
    TriangleMesh model = make_cube(10., 20., 5.);
    TriangleMesh roof  = make_cube(30., 20., 2.);
    roof.translate(-10., 0., 5.);
    model.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"arc_overhang_enabled", use_arc_overhangs ? "1" : "0"},
        {"arc_overhang_bridge_distance", "0"},
        {"arc_overhang_min_overhang_distance", "0"},
        {"bridge_overhang_before_walls", "1"},
        {"enable_support", "0"}
    });

    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    print.export_gcode(gcode_file.string(), &preview, nullptr);
    const auto first_supporting_fill = std::find_if(preview.moves.begin(), preview.moves.end(), [](const auto &move) {
        return move.type == EMoveType::Extrude && is_bridge_or_arc_fill(move.extrusion_role);
    });
    REQUIRE(first_supporting_fill != preview.moves.end());
    if (use_arc_overhangs)
        CHECK(is_arc_fill(first_supporting_fill->extrusion_role));
    else
        CHECK((first_supporting_fill->extrusion_role == erBridgeInfill ||
               first_supporting_fill->extrusion_role == erInternalBridgeInfill));
    const float affected_z = first_supporting_fill->position.z();

    // Arc paths may require local wall anchors even with fill-before-walls.
    // Ordinary bridge ordering retains its existing behavior.
    if (!use_arc_overhangs)
        CHECK(std::none_of(preview.moves.begin(), first_supporting_fill, [affected_z](const auto &move) {
            return move.type == EMoveType::Extrude && is_perimeter(move.extrusion_role) &&
                   std::abs(move.position.z() - affected_z) < 0.001f;
        }));
    CHECK(std::any_of(std::next(first_supporting_fill), preview.moves.end(), [affected_z](const auto &move) {
        return move.type == EMoveType::Extrude && is_perimeter(move.extrusion_role) &&
               std::abs(move.position.z() - affected_z) < 0.001f;
    }));
}

TEST_CASE("Arc anchors precede arcs and remaining walls follow the configured infill order exactly once", "[Fill][ArcOverhang][Ordering]")
{
    const bool infill_first = GENERATE(false, true);
    const bool bridge_first = GENERATE(false, true);
    const auto role = GENERATE(erArcOverhang, erArcBridge);
    CAPTURE(infill_first, bridge_first, role);
    Print print;
    Test::init_and_process_print({make_cube(10., 10., 0.6)}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"wall_loops", 2}, {"is_infill_first", infill_first},
        {"bridge_overhang_before_walls", bridge_first},
        {"enable_arc_fitting", false}, {"seam_slope_type", "none"},
        {"seam_start_on_inner_wall", false}
    });
    const Layer &layer = *print.objects().front()->layers()[1];
    LayerRegion &region = *layer.regions().front();
    const Vec2d center = unscale(get_extents(layer.lslices).center());
    region.perimeters.clear();
    region.fills.clear();
    const auto make_path = [&](ExtrusionRole path_role, double x0, double x1, double y) {
        ExtrusionPath path(path_role, 0.08, 0.4, 0.2);
        path.polyline.points = {Point3(scale_(center.x() + x0), scale_(center.y() + y), 0.),
                                Point3(scale_(center.x() + x1), scale_(center.y() + y), 0.)};
        return path;
    };
    // The middle of this wall supports the arc; its distant ends do not.
    auto *walls = new ExtrusionEntityCollection;
    walls->append(make_path(erExternalPerimeter, -4., 4., 0.));
    region.perimeters.entities.push_back(walls);
    auto *arcs = new ExtrusionEntityCollection;
    arcs->no_sort = true;
    auto arc = make_path(role, -1., 1., 0.35);
    // The crown passes beside a separate wall, but only endpoints anchor it.
    arc.polyline.points.insert(arc.polyline.points.begin() + 1,
        Point3(scale_(center.x()), scale_(center.y() + 3.), 0.));
    const double expected_arc_length = unscale<double>(arc.length());
    arcs->append(arc);
    walls->append(make_path(erExternalPerimeter, -0.5, 0.5, 3.35));
    // A fin seat on the far side of the same island must not disappear.
    // The second wall crosses the arc twice; only the intersections belong
    // to the arc. The third wall is fully covered and must not print twice.
    walls->append(make_path(erOverhangPerimeter, -4., 4., -3.));
    walls->append(make_path(erOverhangPerimeter, -4., 4., 1.675));
    auto covered = arc;
    covered.set_extrusion_role(erOverhangPerimeter);
    walls->append(covered);
    region.fills.entities.push_back(arcs);
    auto *ordinary = new ExtrusionEntityCollection;
    ordinary->append(make_path(erSolidInfill, -3., 3., 3.));
    region.fills.entities.push_back(ordinary);
    ScopedTemporaryFile file(".gcode");
    GCodeProcessorResult preview;
    print.export_gcode(file.string(), &preview, nullptr);
    bool saw_arc = false, saw_fill = false;
    double early_wall = 0., late_wall = 0., arc_length = 0., fill_length = 0.;
    double remote_wall = 0., crossing_wall = 0.;
    for (size_t i = 1; i < preview.moves.size(); ++i) {
        const auto &move = preview.moves[i];
        if (move.type != EMoveType::Extrude || std::abs(move.position.z() - 0.4f) > 0.001f)
            continue;
        const double length = (move.position - preview.moves[i - 1].position).norm();
        if (is_arc_fill(move.extrusion_role)) {
            CHECK(early_wall > 0.);
            CHECK_FALSE(saw_fill);
            saw_arc = true;
            arc_length += length;
        } else if (move.extrusion_role == erSolidInfill) {
            CHECK(saw_arc);
            if (!infill_first) CHECK(late_wall > 0.);
            saw_fill = true;
            fill_length += length;
        } else if (move.extrusion_role == erOverhangPerimeter) {
            CHECK(saw_arc);
            CHECK(saw_fill == infill_first);
            const auto &start = preview.moves[i - 1].position;
            CHECK_THAT(start.y(), Catch::Matchers::WithinAbs(move.position.y(), 0.001));
            if (move.position.y() < center.y()) {
                remote_wall += length;
            } else {
                crossing_wall += length;
                for (const double x : {-0.5, 0.5})
                    CHECK((start.x() - center.x() - x) * (move.position.x() - center.x() - x) > 0.);
            }
        } else if (move.extrusion_role == erExternalPerimeter) {
            if (saw_arc) {
                CHECK(saw_fill == infill_first);
                late_wall += length;
            } else {
                CHECK(move.position.y() < center.y() + 2.);
                early_wall += length;
            }
        }
    }
    CHECK(early_wall > 0.);
    CHECK(late_wall > 0.);
    CHECK(saw_fill);
    CHECK_THAT(early_wall + late_wall, Catch::Matchers::WithinAbs(9., 0.005));
    CHECK_THAT(remote_wall, Catch::Matchers::WithinAbs(8., 0.005));
    CHECK(crossing_wall > 6.);
    CHECK(crossing_wall < 8.);
    CHECK_THAT(arc_length, Catch::Matchers::WithinAbs(expected_arc_length, 0.005));
    CHECK_THAT(fill_length, Catch::Matchers::WithinAbs(6., 0.005));
}

TEST_CASE("Arc islands precede isolated perimeter islands", "[Fill][ArcOverhang][Ordering]")
{
    const std::string order = GENERATE("default", "as_obj_list", "best_of", "snake");
    CAPTURE(order);
    TriangleMesh mesh = make_cube(10., 10., 0.6);
    TriangleMesh pillar = make_cube(2., 2., 0.6);
    pillar.translate(15., 0., 0.);
    mesh.merge(pillar);
    Print print;
    Test::init_and_process_print({mesh}, print, {
        {"layer_height", 0.2}, {"initial_layer_print_height", 0.2},
        {"wall_loops", 2}, {"enable_arc_fitting", false}, {"print_order", order},
        {"seam_start_on_inner_wall", false}, {"seam_slope_type", "none"}
    });
    const Layer &layer = *print.objects().front()->layers()[1];
    REQUIRE(layer.lslices.size() == 2);
    const auto large = std::max_element(layer.lslices.begin(), layer.lslices.end(),
        [](const ExPolygon &a, const ExPolygon &b) { return a.area() < b.area(); });
    const Vec2d center = unscale(get_extents(*large).center());
    LayerRegion &region = *layer.regions().front();
    auto *arcs = new ExtrusionEntityCollection;
    arcs->no_sort = true;
    ExtrusionPath arc(erArcBridge, 0.08, 0.4, 0.2);
    arc.polyline.points = {
        Point3(scale_(center.x() - 4.), scale_(center.y()), 0.),
        Point3(scale_(center.x()), scale_(center.y() + 3.), 0.),
        Point3(scale_(center.x() + 4.), scale_(center.y()), 0.)};
    arcs->append(arc);
    region.fills.clear();
    region.fills.entities.push_back(arcs);
    ScopedTemporaryFile file(".gcode");
    GCodeProcessorResult preview;
    print.export_gcode(file.string(), &preview, nullptr);
    bool saw_arc = false, saw_isolated_wall = false;
    for (const auto &move : preview.moves) {
        if (move.type != EMoveType::Extrude || std::abs(move.position.z() - 0.4f) > 0.001f)
            continue;
        if (is_arc_fill(move.extrusion_role)) saw_arc = true;
        if (is_perimeter(move.extrusion_role) && move.position.x() > center.x() + 7.) {
            CHECK(saw_arc);
            saw_isolated_wall = true;
        }
    }
    CHECK(saw_arc);
    CHECK(saw_isolated_wall);
}

TEST_CASE("Narrow bridge G-code keeps every arc path anchored and curved",
          "[Fill][ArcOverhang][GCode][Narrow]")
{
    const double width = GENERATE(3.2, 4.5, 6.8);
    const bool recursive_fill = GENERATE(false, true);
    DYNAMIC_SECTION("width " << width << " mm, recursive " << recursive_fill)
    {
        Print print;
        Slic3r::Test::init_and_process_print(
            {make_arc_bridge_validation_model(width, 30.)}, print, {
                {"layer_height", "0.2"},
                {"initial_layer_print_height", "0.2"},
                {"wall_loops", "2"},
                {"arc_overhang_enabled", "1"},
                {"arc_overhang_bridge_distance", "0"},
                {"arc_overhang_min_overhang_distance", "0"},
                {"arc_overhang_recursive_fill", recursive_fill ? "1" : "0"},
                {"enable_arc_fitting", "1"},
                {"enable_support", "0"}
            });
        REQUIRE(print_has_arc_overhang(print));
        for (const PrintObject *object : print.objects()) {
            for (const Layer *layer : object->layers()) {
                Polylines raw_arc_paths;
                for (const LayerRegion *region : layer->regions()) {
                    for (const ExtrusionEntity *entity :
                         region->fills.flatten().entities) {
                        if (const auto *path =
                                dynamic_cast<const ExtrusionPath *>(entity);
                            path != nullptr &&
                            is_arc_fill(path->role())) {
                            raw_arc_paths.emplace_back();
                            for (const Point3 &point :
                                 path->polyline.points)
                                raw_arc_paths.back().append(
                                    point.to_point());
                        }
                    }
                }
                if (!raw_arc_paths.empty()) {
                    std::string crossing_details;
                    const bool has_crossing =
                        arc_paths_have_proper_crossing(
                            raw_arc_paths, &crossing_details);
                    INFO("raw arc-overhang layer " << layer->id());
                    INFO(crossing_details);
                    CHECK_FALSE(has_crossing);
                }
            }
        }

        ScopedTemporaryFile gcode_file(".gcode");
        GCodeProcessorResult preview;
        print.export_gcode(gcode_file.string(), &preview, nullptr);

        std::ifstream stream(gcode_file.string());
        REQUIRE(stream.good());
        const std::string gcode(
            (std::istreambuf_iterator<char>(stream)),
            std::istreambuf_iterator<char>());
        CHECK(gcode.find(";TYPE:Arc bridge") != std::string::npos);
        CHECK(gcode.find(";TYPE:Arc overhang") == std::string::npos);

        struct PrintedSegment {
            Vec2d a;
            Vec2d b;
            double width;
            unsigned int layer_id;
            ExtrusionRole role;
            double print_z;
        };
        std::vector<PrintedSegment> printed_segments;
        size_t arc_path_count = 0;
        size_t arc_segment_count = 0;
        std::map<unsigned int, Polylines> exported_arc_paths;
        std::map<unsigned int, Polylines> exported_perimeter_paths;

        for (size_t move_idx = 1; move_idx < preview.moves.size(); ++move_idx) {
            const auto &previous = preview.moves[move_idx - 1];
            const auto &move = preview.moves[move_idx];
            const bool is_arc =
                move.type == EMoveType::Extrude &&
                is_arc_fill(move.extrusion_role);
            const bool previous_is_arc =
                previous.type == EMoveType::Extrude &&
                is_arc_fill(previous.extrusion_role) &&
                previous.layer_id == move.layer_id;
            const bool is_wall =
                move.type == EMoveType::Extrude &&
                is_perimeter(move.extrusion_role);
            const bool previous_is_wall =
                previous.type == EMoveType::Extrude &&
                is_perimeter(previous.extrusion_role) &&
                previous.layer_id == move.layer_id;

            if (is_arc) {
                ++arc_segment_count;
                if (!previous_is_arc) {
                    ++arc_path_count;
                    const Vec2d start =
                        previous.position.head<2>().cast<double>();
                    exported_arc_paths[move.layer_id].emplace_back();
                    exported_arc_paths[move.layer_id].back().append(
                        Point::new_scale(start.x(), start.y()));
                    double bead_clearance =
                        std::numeric_limits<double>::max();
                    double any_previous_clearance =
                        std::numeric_limits<double>::max();
                    double previous_layer_z =
                        std::numeric_limits<double>::lowest();
                    const double current_z = move.position.z();
                    for (const PrintedSegment &anchor : printed_segments)
                        if (anchor.print_z < current_z - 0.001)
                            previous_layer_z =
                                std::max(previous_layer_z, anchor.print_z);
                    for (const PrintedSegment &anchor : printed_segments) {
                        const Vec2d delta = anchor.b - anchor.a;
                        const double length_squared = delta.squaredNorm();
                        const double position = length_squared == 0. ? 0. :
                            std::clamp((start - anchor.a).dot(delta) /
                                           length_squared,
                                       0., 1.);
                        const double centerline_distance =
                            (start - anchor.a - position * delta).norm();
                        any_previous_clearance = std::min(
                            any_previous_clearance,
                            centerline_distance -
                                0.5 * (move.width + anchor.width));
                        const bool same_layer_anchor =
                            std::abs(anchor.print_z - current_z) <= 0.001 &&
                            (is_perimeter(anchor.role) ||
                             is_arc_fill(anchor.role));
                        const bool lower_layer_anchor =
                            std::abs(anchor.print_z - previous_layer_z) <= 0.001;
                        if (!same_layer_anchor && !lower_layer_anchor)
                            continue;
                        bead_clearance = std::min(
                            bead_clearance,
                            centerline_distance -
                                0.5 * (move.width + anchor.width));
                    }
                    INFO("arc start " << start.x() << "," << start.y()
                                      << " layer " << move.layer_id
                                      << " width " << move.width
                                      << " clearance " << bead_clearance
                                      << " any " << any_previous_clearance);
                    CHECK(bead_clearance <= 0.051);
                }
                const Vec2d end = move.position.head<2>().cast<double>();
                exported_arc_paths[move.layer_id].back().append(
                    Point::new_scale(end.x(), end.y()));
            }

            if (is_wall) {
                if (!previous_is_wall) {
                    const Vec2d start =
                        previous.position.head<2>().cast<double>();
                    exported_perimeter_paths[move.layer_id].emplace_back();
                    exported_perimeter_paths[move.layer_id].back().append(
                        Point::new_scale(start.x(), start.y()));
                }
                const Vec2d end =
                    move.position.head<2>().cast<double>();
                exported_perimeter_paths[move.layer_id].back().append(
                    Point::new_scale(end.x(), end.y()));
            }

            if (move.type == EMoveType::Extrude) {
                printed_segments.push_back({
                    previous.position.head<2>().cast<double>(),
                    move.position.head<2>().cast<double>(),
                    move.width,
                    move.layer_id,
                    move.extrusion_role,
                    move.position.z()
                });
            }
        }
        for (const auto &[layer_id, paths] : exported_arc_paths) {
            INFO("exported arc-overhang layer " << layer_id);
            std::string crossing_details;
            const bool has_crossing =
                arc_paths_have_proper_crossing(paths, &crossing_details);
            INFO(crossing_details);
            CHECK_FALSE(has_crossing);
            const auto walls = exported_perimeter_paths.find(layer_id);
            if (walls != exported_perimeter_paths.end()) {
                crossing_details.clear();
                const bool crosses_wall = arc_paths_cross_obstacles(
                    paths, walls->second, &crossing_details);
                INFO(crossing_details);
                CHECK_FALSE(crosses_wall);
                crossing_details.clear();
                const bool tracks_wall = arc_paths_track_obstacles(
                    paths, walls->second, scale_(0.25), scale_(0.45),
                    &crossing_details);
                INFO(crossing_details);
                CHECK_FALSE(tracks_wall);
            }
            // This validation model requests two walls. The inner one is
            // replaced on the arc layer, exposing the previous layer as the
            // supported runway while the external dimensional shell remains.
            const unsigned int current_layer_id = layer_id;
            CHECK_FALSE(std::any_of(
                preview.moves.begin(), preview.moves.end(),
                [current_layer_id](const auto &move) {
                    return move.layer_id == current_layer_id &&
                           move.type == EMoveType::Extrude &&
                           move.extrusion_role == erPerimeter;
                }));
        }

        bool arc_fill_role = false;
        double x = 0.;
        double y = 0.;
        size_t arc_command_count = 0;
        std::istringstream lines(gcode);
        std::string line;
        while (std::getline(lines, line)) {
            if (line.rfind(";TYPE:", 0) == 0) {
                arc_fill_role = line == ";TYPE:Arc bridge";
                continue;
            }
            std::istringstream words(line);
            std::string command;
            words >> command;
            const bool is_motion =
                command == "G0" || command == "G1" ||
                command == "G2" || command == "G3";
            if (!is_motion)
                continue;

            double next_x = x;
            double next_y = y;
            double i = 0.;
            double j = 0.;
            bool has_i = false;
            bool has_j = false;
            std::string word;
            while (words >> word) {
                if (word.size() < 2)
                    continue;
                try {
                    const double value = std::stod(word.substr(1));
                    switch (word.front()) {
                    case 'X': next_x = value; break;
                    case 'Y': next_y = value; break;
                    case 'I': i = value; has_i = true; break;
                    case 'J': j = value; has_j = true; break;
                    default: break;
                    }
                } catch (const std::exception &) {
                    // The remainder may be a comment rather than a G-code word.
                    break;
                }
            }

            if (arc_fill_role &&
                (command == "G2" || command == "G3") &&
                (has_i || has_j)) {
                ++arc_command_count;
            }
            x = next_x;
            y = next_y;
        }
        CHECK(arc_path_count >= 4);
        CHECK(arc_segment_count > arc_path_count);
        // Arc-overhang geometry is fitted only after its paths have passed the
        // generator's anchoring and collision checks. The parsed preview checks
        // above exercise the emitted curves rather than just their source
        // polylines, so fitted G2/G3 moves must retain those guarantees.
        CHECK(arc_command_count > 0);
    }
}

TEST_CASE("Arc overhang fitting follows the global arc fitting setting",
          "[Fill][ArcOverhang][GCode][ArcFitting]")
{
    const bool enable_arc_fitting = GENERATE(false, true);
    DYNAMIC_SECTION("arc fitting " << enable_arc_fitting)
    {
        Print print;
        Slic3r::Test::init_and_process_print(
            {make_arc_bridge_validation_model(4.5, 30.)}, print, {
                {"layer_height", "0.2"},
                {"initial_layer_print_height", "0.2"},
                {"wall_loops", "2"},
                {"arc_overhang_enabled", "1"},
                {"arc_overhang_bridge_distance", "0"},
                {"arc_overhang_min_overhang_distance", "0"},
                {"arc_overhang_recursive_fill", "1"},
                {"enable_arc_fitting", enable_arc_fitting ? "1" : "0"},
                {"enable_overhang_speed", "1"},
                {"enable_overhang_bridge_fan", "1"},
                {"resolution", "0"},
                {"enable_support", "0"}
            });
        REQUIRE(print_has_arc_overhang(print));

        ScopedTemporaryFile gcode_file(".gcode");
        GCodeProcessorResult preview;
        print.export_gcode(gcode_file.string(), &preview, nullptr);

        std::ifstream stream(gcode_file.string());
        REQUIRE(stream.good());
        bool arc_fill_role = false;
        size_t arc_command_count = 0;
        for (std::string line; std::getline(stream, line);) {
            if (line.rfind(";TYPE:", 0) == 0) {
                arc_fill_role = line == ";TYPE:Arc bridge";
                continue;
            }
            if (!arc_fill_role)
                continue;
            std::istringstream words(line);
            std::string command;
            words >> command;
            if (command == "G2" || command == "G3")
                ++arc_command_count;
        }
        if (enable_arc_fitting)
            CHECK(arc_command_count > 0);
        else
            CHECK(arc_command_count == 0);
    }
}

TEST_CASE("Arc overhang keeps perimeter width while scaling volume", "[Fill][ArcOverhang][Flow]")
{
    TriangleMesh model = make_cube(10., 20., 5.);
    TriangleMesh roof  = make_cube(30., 20., 2.);
    roof.translate(-10., 0., 5.);
    model.merge(roof);

    constexpr double layer_height = 0.2;
    constexpr double perimeter_width = 0.45;
    constexpr double arc_flow_ratio = 0.8;
    const bool thick_bridges = GENERATE(false, true);
    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"layer_height", std::to_string(layer_height)},
        {"inner_wall_line_width", std::to_string(perimeter_width)},
        {"bridge_flow", "1"},
        {"thick_bridges", thick_bridges ? "1" : "0"},
        {"arc_overhang_flow_ratio", std::to_string(arc_flow_ratio * 100.) + "%"},
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridge_distance", "0"},
        {"arc_overhang_min_overhang_distance", "0"},
        {"enable_support", "0"}
    });

    const std::optional<ExtrusionPath> path = first_arc_overhang_path(print);
    REQUIRE(path.has_value());
    const double expected_area =
        PI * perimeter_width * perimeter_width * 0.25 * arc_flow_ratio;
    CHECK_THAT(path->mm3_per_mm, Catch::Matchers::WithinRel(expected_area, 1e-5));
    CHECK_THAT(path->width, Catch::Matchers::WithinRel(perimeter_width, 1e-5));
    CHECK(path->width >= path->height);
    CHECK_THAT(path->height, Catch::Matchers::WithinRel(perimeter_width, 1e-5));
    CHECK(path->height > layer_height);
}

TEST_CASE("Extra overhang perimeters do not consume arc overhang roofs", "[Fill][ArcOverhang][Regression]")
{
    TriangleMesh model = make_cube(10., 20., 5.);
    TriangleMesh roof  = make_cube(30., 20., 2.);
    roof.translate(-10., 0., 5.);
    model.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridge_distance", "5"},
        {"extra_perimeters_on_overhangs", "1"},
        {"wall_loops", "3"},
        {"enable_support", "0"}
    });

    CHECK(print_has_arc_overhang(print));
}

TEST_CASE("Arc bridge and overhang selectors can be disabled independently", "[Fill][ArcOverhang][Config]")
{
    TriangleMesh model = make_cube(5., 20., 5.);
    TriangleMesh right_support = make_cube(5., 20., 5.);
    right_support.translate(25., 0., 0.);
    model.merge(right_support);
    TriangleMesh roof  = make_cube(30., 20., 2.);
    roof.translate(0., 0., 5.);
    model.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({model}, print, {
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridges", "0"},
        {"arc_overhang_overhangs", "1"},
        {"arc_overhang_bridge_distance", "0"},
        {"enable_support", "0"}
    });

    CHECK_FALSE(print_has_arc_overhang(print));
}

TEST_CASE("Generated support contact keeps supported bottom surfaces out of arc overhang fill",
          "[Fill][ArcOverhang][Support][Regression]")
{
    TriangleMesh post = make_cube(5., 20., 5.);
    TriangleMesh roof = make_cube(30., 20., 2.);
    roof.translate(-12.5, 0., 5.);
    post.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({post}, print, {
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridge_distance", "0"},
        {"arc_overhang_min_overhang_distance", "0"},
        {"enable_support", "1"},
        {"support_type", "normal(auto)"},
        {"support_threshold_angle", "30"},
        {"support_top_z_distance", "0"}
    });

    CHECK_FALSE(print_has_arc_overhang(print));
}

TEST_CASE("A middle support applies the arc threshold to each unsupported bridge span",
          "[Fill][ArcOverhang][Support][Regression]")
{
    TriangleMesh left_post = make_cube(5., 20., 5.);
    TriangleMesh middle_post = make_cube(5., 20., 5.);
    middle_post.translate(22.5, 0., 0.);
    left_post.merge(middle_post);
    TriangleMesh right_post = make_cube(5., 20., 5.);
    right_post.translate(45., 0., 0.);
    left_post.merge(right_post);
    TriangleMesh roof = make_cube(50., 20., 2.);
    roof.translate(0., 0., 5.);
    left_post.merge(roof);

    Print print;
    Slic3r::Test::init_and_process_print({left_post}, print, {
        {"arc_overhang_enabled", "1"},
        {"arc_overhang_bridge_distance", "25"},
        {"enable_support", "0"}
    });

    CHECK_FALSE(print_has_arc_overhang(print));
}

TEST_CASE("Narrow rotated bridge gaps stay below the arc distance threshold", "[Fill][ArcOverhang][Regression]")
{
    const double angle = GENERATE(0., PI / 4.);
    TriangleMesh model = make_cube(5., 30., 1.);
    TriangleMesh right = make_cube(5., 30., 1.);
    right.translate(6., 0., 0.);
    model.merge(right);
    TriangleMesh roof = make_cube(11., 30., 0.4);
    roof.translate(0., 0., 1.);
    model.merge(roof);
    model.rotate_z(angle);
    Print print;
    Test::init_and_process_print({model}, print, {
        {"layer_height", "0.2"}, {"wall_loops", "1"},
        {"arc_overhang_enabled", "1"}, {"arc_overhang_bridges", "1"},
        {"arc_overhang_overhangs", "1"}, {"arc_overhang_bridge_distance", "15"},
        {"arc_overhang_min_overhang_distance", "1"}, {"enable_support", "0"},
        {"automatic_warp_mitigation", "0"}
    });
    CAPTURE(angle);
    CHECK_FALSE(print_has_arc_overhang(print));
}

TEST_CASE("A narrow moat around supported material stays on ordinary bridging",
          "[Fill][ArcOverhang][Regression]")
{
    // The unsupported ring is 1 mm wide but its connected bounds span 36 mm.
    // Support exists on both sides everywhere, including around the corners.
    constexpr double height = 0.4;
    TriangleMesh model = make_cube(40., 2., height);
    TriangleMesh top = make_cube(40., 2., height);
    top.translate(0., 38., 0.);
    model.merge(top);
    for (double x : {0., 38.}) {
        TriangleMesh side = make_cube(2., 36., height);
        side.translate(x, 2., 0.);
        model.merge(side);
    }
    TriangleMesh center = make_cube(34., 34., height);
    center.translate(3., 3., 0.);
    model.merge(center);
    TriangleMesh roof = make_cube(40., 40., height);
    roof.translate(0., 0., height);
    model.merge(roof);
    Print print;
    Test::init_and_process_print({model}, print, {
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"}, {"wall_loops", "1"},
        {"arc_overhang_enabled", "1"}, {"arc_overhang_bridges", "1"},
        {"arc_overhang_overhangs", "1"}, {"arc_overhang_bridge_distance", "15"},
        {"arc_overhang_min_overhang_distance", "1"}, {"enable_support", "0"},
        {"automatic_warp_mitigation", "0"}
    });
    CHECK_FALSE(print_has_arc_overhang(print));
}

#if 0
TEST_CASE("Adjusted solid distance", "[Fill]") {
    int surface_width = 250;
    int distance = Slic3r::Flow::solid_spacing(surface_width, 47);
    REQUIRE(distance == Catch::Approx(50));
    REQUIRE(surface_width % distance == 0);
}
#endif

TEST_CASE("Pattern path length", "[Fill]") {
    std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("rectilinear"));
    filler->angle = float(-(PI)/2.0);
	FillParams fill_params;
	filler->spacing = 5;
	fill_params.dont_adjust = true;
	//fill_params.endpoints_overlap = false;
	fill_params.density = float(filler->spacing / 50.0);

    auto test = [&filler, &fill_params] (const ExPolygon& poly) -> Slic3r::Polylines {
        Slic3r::Surface surface(stTop, poly);
        return filler->fill_surface(&surface, fill_params);
    };

    SECTION("Square") {
        Slic3r::Points test_set;
        test_set.reserve(4);
        std::vector<Vec2d> points {Vec2d(0,0), Vec2d(100,0), Vec2d(100,100), Vec2d(0,100)};
        for (size_t i = 0; i < 4; ++i) {
            std::transform(points.cbegin()+i, points.cend(),   std::back_inserter(test_set), [] (const Vec2d& a) -> Point { return Point::new_scale(a.x(), a.y()); } ); 
            std::transform(points.cbegin(), points.cbegin()+i, std::back_inserter(test_set), [] (const Vec2d& a) -> Point { return Point::new_scale(a.x(), a.y()); } );
            Slic3r::Polylines paths = test(Slic3r::ExPolygon(test_set));
            REQUIRE(paths.size() == 1); // one continuous path

            // TODO: determine what the "Expected length" should be for rectilinear fill of a 100x100 polygon. 
            // This check only checks that it's above scale(3*100 + 2*50) + scaled_epsilon.
            // ok abs($paths->[0]->length - scale(3*100 + 2*50)) - scaled_epsilon, 'path has expected length';
            REQUIRE(std::abs(paths[0].length() - static_cast<double>(scale_(3*100 + 2*50))) - SCALED_EPSILON > 0); // path has expected length

            test_set.clear();
        }
    }
    SECTION("Diamond with endpoints on grid") {
        std::vector<Vec2d> points {Vec2d(0,0), Vec2d(100,0), Vec2d(150,50), Vec2d(100,100), Vec2d(0,100), Vec2d(-50,50)};
        Slic3r::Points test_set;
        test_set.reserve(6);
        std::transform(points.cbegin(), points.cend(),   std::back_inserter(test_set), [] (const Vec2d& a) -> Point { return Point::new_scale(a.x(), a.y()); } );
        Slic3r::Polylines paths = test(Slic3r::ExPolygon(test_set));
        REQUIRE(paths.size() == 1); // one continuous path
    }

    SECTION("Square with hole") {
        std::vector<Vec2d> square {Vec2d(0,0), Vec2d(100,0), Vec2d(100,100), Vec2d(0,100)};
        std::vector<Vec2d> hole {Vec2d(25,25), Vec2d(75,25), Vec2d(75,75), Vec2d(25,75) };
        std::reverse(hole.begin(), hole.end());

        Slic3r::Points test_hole;
        Slic3r::Points test_square;

        std::transform(square.cbegin(), square.cend(), std::back_inserter(test_square), [] (const Vec2d& a) -> Point { return Point::new_scale(a.x(), a.y()); } );
        std::transform(hole.cbegin(), hole.cend(), std::back_inserter(test_hole), [] (const Vec2d& a) -> Point { return Point::new_scale(a.x(), a.y()); } );

        for (double angle : {-(PI/2.0), -(PI/4.0), -(PI), PI/2.0, PI}) {
            for (double spacing : {25.0, 5.0, 7.5, 8.5}) {
				fill_params.density = float(filler->spacing / spacing);
                filler->angle = float(angle);
                ExPolygon e(test_square, test_hole);
                Slic3r::Polylines paths = test(e);
#if 0
				{
					BoundingBox bbox = get_extents(e);
					SVG svg("c:\\data\\temp\\square_with_holes.svg", bbox);
					svg.draw(e);
					svg.draw(paths);
					svg.Close();
				}
#endif
                REQUIRE((paths.size() >= 1 && paths.size() <= 3));
                // paths don't cross hole
                REQUIRE(diff_pl(paths, offset(e, float(SCALED_EPSILON*10))).size() == 0);
            }
        }
    }
    SECTION("Regression: Missing infill segments in some rare circumstances") {
        filler->angle = float(PI/4.0);
		fill_params.dont_adjust = false;
        filler->spacing = 0.654498;
        //filler->endpoints_overlap = unscale(359974);
		fill_params.density = 1;
        filler->layer_id = 66;
        filler->z = 20.15;

        Slic3r::Points points {Point(25771516,14142125),Point(14142138,25771515),Point(2512749,14142131),Point(14142125,2512749)};
        Slic3r::Polylines paths = test(Slic3r::ExPolygon(points));
        REQUIRE(paths.size() == 1); // one continuous path

        // TODO: determine what the "Expected length" should be for rectilinear fill of a 100x100 polygon. 
        // This check only checks that it's above scale(3*100 + 2*50) + scaled_epsilon.
        // ok abs($paths->[0]->length - scale(3*100 + 2*50)) - scaled_epsilon, 'path has expected length';
        REQUIRE(std::abs(paths[0].length() - static_cast<double>(scale_(3*100 + 2*50))) - SCALED_EPSILON > 0); // path has expected length
    }

    SECTION("Rotated Square") {
        Slic3r::Points square { Point::new_scale(0,0), Point::new_scale(50,0), Point::new_scale(50,50), Point::new_scale(0,50)};
        Slic3r::ExPolygon expolygon(square);
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("rectilinear"));
		filler->bounding_box = get_extents(expolygon.contour);
        filler->angle = 0;
        
        Surface surface(stTop, expolygon);
        auto flow = Slic3r::Flow(0.69f, 0.4f, 0.50f);

		FillParams fill_params;
		fill_params.density = 1.0;
		filler->spacing = flow.spacing();

        for (auto angle : { 0.0, 45.0}) {
            surface.expolygon.rotate(angle, Point(0,0));
            Polylines paths = filler->fill_surface(&surface, fill_params);
            REQUIRE(paths.size() == 1);
        }
    }

    #if 0   // Disabled temporarily due to precision issues on the Mac VM
    SECTION("Solid surface fill") {
        Slic3r::Points points {
            Point::new_scale(6883102, 9598327.01296997),
            Point::new_scale(6883102, 20327272.01297),
            Point::new_scale(3116896, 20327272.01297),
            Point::new_scale(3116896, 9598327.01296997) 
        };
        Slic3r::ExPolygon expolygon(points);
         
        REQUIRE(test_if_solid_surface_filled(expolygon, 0.55) == true);
        for (size_t i = 0; i <= 20; ++i)
        {
            expolygon.scale(1.05);
            REQUIRE(test_if_solid_surface_filled(expolygon, 0.55) == true);
        }
    }
    #endif

    SECTION("Solid surface fill") {
        Slic3r::Points points {
                Slic3r::Point(59515297,5422499),Slic3r::Point(59531249,5578697),Slic3r::Point(59695801,6123186),
                Slic3r::Point(59965713,6630228),Slic3r::Point(60328214,7070685),Slic3r::Point(60773285,7434379),
                Slic3r::Point(61274561,7702115),Slic3r::Point(61819378,7866770),Slic3r::Point(62390306,7924789),
                Slic3r::Point(62958700,7866744),Slic3r::Point(63503012,7702244),Slic3r::Point(64007365,7434357),
                Slic3r::Point(64449960,7070398),Slic3r::Point(64809327,6634999),Slic3r::Point(65082143,6123325),
                Slic3r::Point(65245005,5584454),Slic3r::Point(65266967,5422499),Slic3r::Point(66267307,5422499),
                Slic3r::Point(66269190,8310081),Slic3r::Point(66275379,17810072),Slic3r::Point(66277259,20697500),
                Slic3r::Point(65267237,20697500),Slic3r::Point(65245004,20533538),Slic3r::Point(65082082,19994444),
                Slic3r::Point(64811462,19488579),Slic3r::Point(64450624,19048208),Slic3r::Point(64012101,18686514),
                Slic3r::Point(63503122,18415781),Slic3r::Point(62959151,18251378),Slic3r::Point(62453416,18198442),
                Slic3r::Point(62390147,18197355),Slic3r::Point(62200087,18200576),Slic3r::Point(61813519,18252990),
                Slic3r::Point(61274433,18415918),Slic3r::Point(60768598,18686517),Slic3r::Point(60327567,19047892),
                Slic3r::Point(59963609,19493297),Slic3r::Point(59695865,19994587),Slic3r::Point(59531222,20539379),
                Slic3r::Point(59515153,20697500),Slic3r::Point(58502480,20697500),Slic3r::Point(58502480,5422499)
        };
        Slic3r::ExPolygon expolygon(points);
         
        REQUIRE(test_if_solid_surface_filled(expolygon, 0.55) == true);
        REQUIRE(test_if_solid_surface_filled(expolygon, 0.55, PI/2.0) == true);
    }
    SECTION("Solid surface fill") {
        Slic3r::Points points {
            Point::new_scale(0,0),Point::new_scale(98,0),Point::new_scale(98,10), Point::new_scale(0,10)
        };
        Slic3r::ExPolygon expolygon(points);
         
        REQUIRE(test_if_solid_surface_filled(expolygon, 0.5, 45.0, 0.99) == true);
    }
}

/*
{
    my $collection = Slic3r::Polyline::Collection->new(
            Slic3r::Polyline->new([0,15], [0,18], [0,20]),
            Slic3r::Polyline->new([0,10], [0,8], [0,5]),
            );
    is_deeply
        [ map $_->[Y], map @$_, @{$collection->chained_path_from(Slic3r::Point->new(0,30), 0)} ],
        [20, 18, 15, 10, 8, 5],
        'chained path';
}

{
    my $collection = Slic3r::Polyline::Collection->new(
            Slic3r::Polyline->new([4,0], [10,0], [15,0]),
            Slic3r::Polyline->new([10,5], [15,5], [20,5]),
            );
    is_deeply
        [ map $_->[X], map @$_, @{$collection->chained_path_from(Slic3r::Point->new(30,0), 0)} ],
        [reverse 4, 10, 15, 10, 15, 20],
        'chained path';
}

{
    my $collection = Slic3r::ExtrusionPath::Collection->new(
            map Slic3r::ExtrusionPath->new(polyline => $_, role => 0, mm3_per_mm => 1),
            Slic3r::Polyline->new([0,15], [0,18], [0,20]),
            Slic3r::Polyline->new([0,10], [0,8], [0,5]),
            );
    is_deeply
        [ map $_->[Y], map @{$_->polyline}, @{$collection->chained_path_from(Slic3r::Point->new(0,30), 0)} ],
        [20, 18, 15, 10, 8, 5],
        'chained path';
}

{
    my $collection = Slic3r::ExtrusionPath::Collection->new(
            map Slic3r::ExtrusionPath->new(polyline => $_, role => 0, mm3_per_mm => 1),
            Slic3r::Polyline->new([15,0], [10,0], [4,0]),
            Slic3r::Polyline->new([10,5], [15,5], [20,5]),
            );
    is_deeply
        [ map $_->[X], map @{$_->polyline}, @{$collection->chained_path_from(Slic3r::Point->new(30,0), 0)} ],
        [reverse 4, 10, 15, 10, 15, 20],
        'chained path';
}

for my $pattern (qw(rectilinear honeycomb hilbertcurve concentric)) {
    my $config = Slic3r::Config->new_from_defaults;
    $config->set('fill_pattern', $pattern);
    $config->set('external_fill_pattern', $pattern);
    $config->set('perimeters', 1);
    $config->set('skirts', 0);
    $config->set('fill_density', 20);
    $config->set('layer_height', 0.05);
    $config->set('perimeter_extruder', 1);
    $config->set('infill_extruder', 2);
    my $print = Slic3r::Test::init_print('20mm_cube', config => $config, scale => 2);
    ok my $gcode = Slic3r::Test::gcode($print), "successful $pattern infill generation";
    my $tool = undef;
    my @perimeter_points = my @infill_points = ();
    Slic3r::GCode::Reader->new->parse($gcode, sub {
            my ($self, $cmd, $args, $info) = @_;

            if ($cmd =~ /^T(\d+)/) {
            $tool = $1;
            } elsif ($cmd eq 'G1' && $info->{extruding} && $info->{dist_XY} > 0) {
            if ($tool == $config->perimeter_extruder-1) {
            push @perimeter_points, Slic3r::Point->new_scale($args->{X}, $args->{Y});
            } elsif ($tool == $config->infill_extruder-1) {
            push @infill_points, Slic3r::Point->new_scale($args->{X}, $args->{Y});
            }
            }
            });
    my $convex_hull = convex_hull(\@perimeter_points);
    ok !(defined first { !$convex_hull->contains_point($_) } @infill_points), "infill does not exceed perimeters ($pattern)";
}

{
    my $config = Slic3r::Config->new_from_defaults;
    $config->set('infill_only_where_needed', 1);
    $config->set('bottom_solid_layers', 0);
    $config->set('infill_extruder', 2);
    $config->set('infill_extrusion_width', 0.5);
    $config->set('fill_density', 40);
    $config->set('cooling', 0);                 # for preventing speeds from being altered
        $config->set('first_layer_speed', '100%');  # for preventing speeds from being altered

        my $test = sub {
            my $print = Slic3r::Test::init_print('pyramid', config => $config);

            my $tool = undef;
            my @infill_extrusions = ();  # array of polylines
                Slic3r::GCode::Reader->new->parse(Slic3r::Test::gcode($print), sub {
                        my ($self, $cmd, $args, $info) = @_;

                        if ($cmd =~ /^T(\d+)/) {
                        $tool = $1;
                        } elsif ($cmd eq 'G1' && $info->{extruding} && $info->{dist_XY} > 0) {
                        if ($tool == $config->infill_extruder-1) {
                        push @infill_extrusions, Slic3r::Line->new_scale(
                                [ $self->X, $self->Y ],
                                [ $info->{new_X}, $info->{new_Y} ],
                                );
                        }
                        }
                        });
            return 0 if !@infill_extrusions;  # prevent calling convex_hull() with no points

                my $convex_hull = convex_hull([ map $_->pp, map @$_, @infill_extrusions ]);
            return unscale unscale sum(map $_->area, @{offset([$convex_hull], scale(+$config->infill_extrusion_width/2))});
        };

    my $tolerance = 5;  # mm^2

        $config->set('solid_infill_below_area', 0);
    ok $test->() < $tolerance,
       'no infill is generated when using infill_only_where_needed on a pyramid';

    $config->set('solid_infill_below_area', 70);
    ok abs($test->() - $config->solid_infill_below_area) < $tolerance,
       'infill is only generated under the forced solid shells';
}

{
    my $config = Slic3r::Config->new_from_defaults;
    $config->set('skirts', 0);
    $config->set('perimeters', 1);
    $config->set('fill_density', 0);
    $config->set('top_solid_layers', 0);
    $config->set('bottom_solid_layers', 0);
    $config->set('solid_infill_below_area', 20000000);
    $config->set('solid_infill_every_layers', 2);
    $config->set('perimeter_speed', 99);
    $config->set('external_perimeter_speed', 99);
    $config->set('cooling', 0);
    $config->set('first_layer_speed', '100%');

    my $print = Slic3r::Test::init_print('20mm_cube', config => $config);
    my %layers_with_extrusion = ();
    Slic3r::GCode::Reader->new->parse(Slic3r::Test::gcode($print), sub {
            my ($self, $cmd, $args, $info) = @_;

            if ($cmd eq 'G1' && $info->{dist_XY} > 0 && $info->{extruding}) {
            if (($args->{F} // $self->F) != $config->perimeter_speed*60) {
            $layers_with_extrusion{$self->Z} = ($args->{F} // $self->F);
            }
            }
            });

    ok !%layers_with_extrusion,
       "solid_infill_below_area and solid_infill_every_layers are ignored when fill_density is 0";
}

{
    my $config = Slic3r::Config->new_from_defaults;
    $config->set('skirts', 0);
    $config->set('perimeters', 3);
    $config->set('fill_density', 0);
    $config->set('layer_height', 0.2);
    $config->set('first_layer_height', 0.2);
    $config->set('nozzle_diameter', [0.35]);
    $config->set('infill_extruder', 2);
    $config->set('solid_infill_extruder', 2);
    $config->set('infill_extrusion_width', 0.52);
    $config->set('solid_infill_extrusion_width', 0.52);
    $config->set('first_layer_extrusion_width', 0);

    my $print = Slic3r::Test::init_print('A', config => $config);
    my %infill = ();  # Z => [ Line, Line ... ]
        my $tool = undef;
    Slic3r::GCode::Reader->new->parse(Slic3r::Test::gcode($print), sub {
            my ($self, $cmd, $args, $info) = @_;

            if ($cmd =~ /^T(\d+)/) {
            $tool = $1;
            } elsif ($cmd eq 'G1' && $info->{extruding} && $info->{dist_XY} > 0) {
            if ($tool == $config->infill_extruder-1) {
            my $z = 1 * $self->Z;
            $infill{$z} ||= [];
            push @{$infill{$z}}, Slic3r::Line->new_scale(
                    [ $self->X, $self->Y ],
                    [ $info->{new_X}, $info->{new_Y} ],
                    );
            }
            }
            });
    my $grow_d = scale($config->infill_extrusion_width)/2;
    my $layer0_infill = union([ map @{$_->grow($grow_d)}, @{ $infill{0.2} } ]);
    my $layer1_infill = union([ map @{$_->grow($grow_d)}, @{ $infill{0.4} } ]);
    my $diff = diff($layer0_infill, $layer1_infill);
    $diff = offset2_ex($diff, -$grow_d, +$grow_d);
    $diff = [ grep { $_->area > 2*(($grow_d*2)**2) } @$diff ];
    is scalar(@$diff), 0, 'no missing parts in solid shell when fill_density is 0';
}

{
    # GH: #2697
    my $config = Slic3r::Config->new_from_defaults;
    $config->set('perimeter_extrusion_width', 0.72);
    $config->set('top_infill_extrusion_width', 0.1);
    $config->set('infill_extruder', 2);         # in order to distinguish infill
        $config->set('solid_infill_extruder', 2);   # in order to distinguish infill

        my $print = Slic3r::Test::init_print('20mm_cube', config => $config);
    my %infill = ();  # Z => [ Line, Line ... ]
        my %other  = ();  # Z => [ Line, Line ... ]
        my $tool = undef;
    Slic3r::GCode::Reader->new->parse(Slic3r::Test::gcode($print), sub {
            my ($self, $cmd, $args, $info) = @_;

            if ($cmd =~ /^T(\d+)/) {
            $tool = $1;
            } elsif ($cmd eq 'G1' && $info->{extruding} && $info->{dist_XY} > 0) {
            my $z = 1 * $self->Z;
            my $line = Slic3r::Line->new_scale(
                    [ $self->X, $self->Y ],
                    [ $info->{new_X}, $info->{new_Y} ],
                    );
            if ($tool == $config->infill_extruder-1) {
            $infill{$z} //= [];
            push @{$infill{$z}}, $line;
            } else {
            $other{$z} //= [];
            push @{$other{$z}}, $line;
            }
            }
            });
    my $top_z = max(keys %infill);
    my $top_infill_grow_d = scale($config->top_infill_extrusion_width)/2;
    my $top_infill = union([ map @{$_->grow($top_infill_grow_d)}, @{ $infill{$top_z} } ]);
    my $perimeters_grow_d = scale($config->perimeter_extrusion_width)/2;
    my $perimeters = union([ map @{$_->grow($perimeters_grow_d)}, @{ $other{$top_z} } ]);
    my $covered = union_ex([ @$top_infill, @$perimeters ]);
    my @holes = map @{$_->holes}, @$covered;
    ok sum(map unscale unscale $_->area*-1, @holes) < 1, 'no gaps between top solid infill and perimeters';
}
*/

bool test_if_solid_surface_filled(const ExPolygon& expolygon, double flow_spacing, double angle, double density)
{
    std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("rectilinear"));
	filler->bounding_box = get_extents(expolygon.contour);
    filler->angle = float(angle);

	Flow flow(float(flow_spacing), 0.4f, float(flow_spacing));
	filler->spacing = flow.spacing();

	FillParams fill_params;
	fill_params.density = float(density);
	fill_params.dont_adjust = false;

	Surface surface(stBottom, expolygon);
	Slic3r::Polylines paths = filler->fill_surface(&surface, fill_params);

    // check whether any part was left uncovered
    Polygons grown_paths;
    grown_paths.reserve(paths.size());

    // figure out what is actually going on here re: data types
    float line_offset = float(scale_(filler->spacing / 2.0 + EPSILON));
    std::for_each(paths.begin(), paths.end(), [line_offset, &grown_paths] (const Slic3r::Polyline& p) {
        polygons_append(grown_paths, offset(p, line_offset));
    });

	// Shrink the initial expolygon a bit, this simulates the infill / perimeter overlap that we usually apply.
    ExPolygons uncovered = diff_ex(offset(expolygon, - float(0.2 * scale_(flow_spacing))), grown_paths, ApplySafetyOffset::Yes);

    // ignore very small dots
    const double scaled_flow_spacing = std::pow(scale_(flow_spacing), 2);
    uncovered.erase(std::remove_if(uncovered.begin(), uncovered.end(), [scaled_flow_spacing](const ExPolygon& poly) { return poly.area() < scaled_flow_spacing; }), uncovered.end());

#if 0
	if (! uncovered.empty()) {
		BoundingBox bbox = get_extents(expolygon.contour);
		bbox.merge(get_extents(uncovered));
		bbox.merge(get_extents(grown_paths));
		SVG svg("c:\\data\\temp\\test_if_solid_surface_filled.svg", bbox);
		svg.draw(expolygon);
		svg.draw(uncovered, "red");
		svg.Close();
	}
#endif

    return uncovered.empty(); // solid surface is fully filled
}

// Length-weighted dominant direction of the layer's role_wanted extrusions, whole degrees
// [0, 180), or -1 if it has none. Needs a line pattern such as monotonic or rectilinear.
template<typename RolePred> static int dominant_fill_angle(const Layer &layer, RolePred role_wanted)
{
    std::map<int, double> weight_per_degree;

    auto account = [&weight_per_degree, &role_wanted](const ExtrusionPath &path) {
        if (!role_wanted(path.role()))
            return;
        const Points3 &pts = path.polyline.points;
        for (size_t i = 1; i < pts.size(); ++i) {
            const double dx = double(pts[i].x() - pts[i - 1].x());
            const double dy = double(pts[i].y() - pts[i - 1].y());
            const double len = std::hypot(dx, dy);
            if (len <= 0.)
                continue;
            int deg = int(std::lround(Geometry::rad2deg(std::atan2(dy, dx)))) % 180;
            if (deg < 0)
                deg += 180;
            weight_per_degree[deg] += len;
        }
    };

    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->fills.flatten().entities) {
            if (auto *path = dynamic_cast<const ExtrusionPath *>(entity))
                account(*path);
            else if (auto *multi = dynamic_cast<const ExtrusionMultiPath *>(entity))
                for (const ExtrusionPath &p : multi->paths)
                    account(p);
            else if (auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                for (const ExtrusionPath &p : loop->paths)
                    account(p);
        }

    if (weight_per_degree.empty())
        return -1;
    return std::max_element(weight_per_degree.begin(), weight_per_degree.end(),
                            [](const auto &a, const auto &b) { return a.second < b.second; })->first;
}

template<typename RolePred> static std::vector<int> angles_per_layer(const Print &print, RolePred role_wanted)
{
    std::vector<int> angles;
    for (const Layer *layer : print.objects().front()->layers())
        angles.push_back(dominant_fill_angle(*layer, role_wanted));
    return angles;
}

static bool solid_role(ExtrusionRole role) { return is_solid_infill(role) && role != erIroning; }
static bool sparse_role(ExtrusionRole role) { return role == erInternalInfill; }
static bool ironing_role(ExtrusionRole role) { return role == erIroning; }

// The angle from line direction `from` to `to`, in whole degrees [0, 180).
static int line_angle_delta(int from, int to) { return ((to - from) % 180 + 180) % 180; }

static Polylines layer_paths(const Layer &layer, ExtrusionRole role)
{
    Polylines polylines;
    for (const LayerRegion *region : layer.regions())
        for (const ExtrusionEntity *entity : region->fills.flatten().entities)
            if (entity->role() == role)
                entity->collect_polylines(polylines);
    return polylines;
}

TEST_CASE("Infill rotation template is unaffected by a raft", "[Fill][Regression]")
{
    // More angles than raft layers, so a raft cannot alias back to the same angle.
    const std::string template_string = GENERATE("+45", "0,25,50,75,100,125,150");
    const int raft_layers = GENERATE(1, 3);
    CAPTURE(template_string, raft_layers);

    auto angles_for = [&template_string](int rafts) {
        Print print;
        // 100% density makes every layer solid, so the template shows on all 100, not just shells.
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"solid_infill_rotate_template", template_string},
                                             {"sparse_infill_density", "100%"},
                                             {"internal_solid_infill_pattern", "monotonic"},
                                             {"layer_height", 0.2},
                                             {"raft_layers", rafts}});
        return angles_per_layer(print, solid_role);
    };

    const std::vector<int> without_raft = angles_for(0);
    const std::vector<int> with_raft    = angles_for(raft_layers);

    REQUIRE(without_raft.size() == 100);
    REQUIRE(with_raft.size() == without_raft.size());
    REQUIRE(std::count(without_raft.begin(), without_raft.end(), -1) == 0);
    CHECK(with_raft == without_raft);
}

TEST_CASE("Sparse infill rotation template turns the infill layer by layer", "[Fill]")
{
    const std::vector<int> expected_cycle = {0, 25, 50, 75, 100, 125, 150};

    Print print;
    // No shells, so every layer is sparse infill rather than solid.
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                        {{"sparse_infill_rotate_template", "0,25,50,75,100,125,150"},
                                         {"sparse_infill_density", "40%"},
                                         {"sparse_infill_pattern", "rectilinear"},
                                         {"top_shell_layers", 0},
                                         {"bottom_shell_layers", 0},
                                         {"layer_height", 0.2}});

    const std::vector<int> angles = angles_per_layer(print, sparse_role);
    REQUIRE(angles.size() == 50);
    REQUIRE(std::count(angles.begin(), angles.end(), -1) == 0);

    std::vector<int> expected;
    for (size_t i = 0; i < angles.size(); ++i)
        expected.push_back(expected_cycle[i % expected_cycle.size()]);
    CHECK(angles == expected);
}

TEST_CASE("Non-planar infill is a bounded wall-anchored Z wave", "[Fill][NonplanarInfill]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {Slic3r::Test::cube(10)}, print,
        {{"nonplanar_infill", 1},
         {"nonplanar_infill_amplitude", 0.08},
         {"nonplanar_infill_wavelength", 6.0},
         {"nonplanar_infill_resolution", 0.5},
         {"sparse_infill_density", "40%"},
         {"sparse_infill_pattern", "rectilinear"},
         {"top_shell_layers", 0},
         {"bottom_shell_layers", 0},
         {"layer_height", 0.2}});

    size_t waved_paths = 0;
    bool has_nonzero_z = false;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                    path != nullptr && path->nonplanar_infill) {
                    ++waved_paths;
                    REQUIRE(path->z_contoured);
                    REQUIRE(path->polyline.points.size() >= 3);
                    CHECK(path->polyline.points.front().z() == 0);
                    CHECK(path->polyline.points.back().z() == 0);
                    for (const Point3 &point : path->polyline.points) {
                        CHECK(std::abs(unscale_(point.z())) <= 0.08 + EPSILON);
                        has_nonzero_z |= point.z() != 0;
                    }
                }
    CHECK(waved_paths > 0);
    CHECK(has_nonzero_z);
    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    REQUIRE_NOTHROW(print.export_gcode(gcode_file.string(), &preview, nullptr));
    std::ifstream stream(gcode_file.string());
    REQUIRE(stream.good());
    const std::string gcode((std::istreambuf_iterator<char>(stream)),
                            std::istreambuf_iterator<char>());
    CHECK(gcode.find(";TYPE:Non-planar interlocking infill") != std::string::npos);
    CHECK(std::any_of(preview.moves.begin(), preview.moves.end(),
        [](const GCodeProcessorResult::MoveVertex &move) {
            return move.type == EMoveType::Extrude &&
                   move.extrusion_role == erNonplanarInfill;
        }));
}

TEST_CASE("Fuzzy skin can texture top fill without losing line anchors", "[Fill][FuzzySkin]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {Slic3r::Test::cube(10)}, print,
        {{"fuzzy_skin", "all"},
         {"fuzzy_skin_top_surface", 1},
         {"fuzzy_skin_thickness", 0.1},
         {"fuzzy_skin_point_distance", 0.3},
         {"top_surface_pattern", "rectilinear"},
         {"layer_height", 0.2}});

    size_t textured_paths = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                    path != nullptr && path->role() == erTopSolidInfill &&
                    path->polyline.points.size() > 3) {
                    ++textured_paths;
                    CHECK(path->polyline.points.front().z() == 0);
                    CHECK(path->polyline.points.back().z() == 0);
                }
    CHECK(textured_paths > 0);
}

TEST_CASE("Random infill rotation joints give the same angles on every slice", "[Fill]")
{
    // Every 10 layers "+90~10" turns the infill to random angles within the next 90 degrees, and "+90^10" scatters
    // them around a steady turn by 90 degrees.
    const std::string template_string = GENERATE("+90~10", "+90^10");
    CAPTURE(template_string);

    auto slice_angles = [&template_string]() {
        Print print;
        // No shells, so every layer is sparse infill rather than solid.
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                            {{"sparse_infill_rotate_template", template_string},
                                             {"sparse_infill_density", "40%"},
                                             {"sparse_infill_pattern", "rectilinear"},
                                             {"top_shell_layers", 0},
                                             {"bottom_shell_layers", 0},
                                             {"layer_height", 0.2}});
        return angles_per_layer(print, sparse_role);
    };

    const std::vector<int> angles = slice_angles();
    // A 10mm cube at 0.2mm layers.
    REQUIRE(angles.size() == 50);
    REQUIRE(std::count(angles.begin(), angles.end(), -1) == 0);
    // Still random rather than one angle for all layers.
    CHECK(size_t(std::count(angles.begin(), angles.end(), angles.front())) < angles.size());
    CHECK(slice_angles() == angles);
}

TEST_CASE("Infill rotation template layer count modifier holds each angle for N layers", "[Fill]")
{
    Print print;
    // "+45#2" turns 45 degrees every 2 layers, so equal angles come in pairs.
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                        {{"solid_infill_rotate_template", "+45#2"},
                                         {"sparse_infill_density", "100%"},
                                         {"internal_solid_infill_pattern", "monotonic"},
                                         {"layer_height", 0.2}});

    const std::vector<int> angles = angles_per_layer(print, solid_role);
    REQUIRE(angles.size() == 50);
    REQUIRE(std::count(angles.begin(), angles.end(), -1) == 0);

    std::vector<int> run_lengths;
    for (size_t i = 0; i < angles.size();) {
        size_t j = i;
        while (j < angles.size() && angles[j] == angles[i])
            ++j;
        run_lengths.push_back(int(j - i));
        i = j;
    }
    // The first and last runs can be clipped by the start and end of the object.
    REQUIRE(run_lengths.size() > 3);
    const std::vector<int> interior(run_lengths.begin() + 1, run_lengths.end() - 1);
    CHECK(std::count(interior.begin(), interior.end(), 2) == int(interior.size()));
}

TEST_CASE("Z anti-aliasing keeps the infill rotation template's step", "[Fill]")
{
    Print print;
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                        {{"solid_infill_rotate_template", "+45"},
                                         {"sparse_infill_density", "100%"},
                                         {"internal_solid_infill_pattern", "monotonic"},
                                         {"zaa_enabled", 1},
                                         {"zaa_min_z", 0.05},
                                         {"layer_height", 0.2}});

    // Z contouring varies the layer heights, so the layer count is not 10mm / 0.2mm here.
    const std::vector<int> angles = angles_per_layer(print, solid_role);
    REQUIRE(angles.size() > 10);
    REQUIRE(std::count(angles.begin(), angles.end(), -1) == 0);

    // Z contouring may change when the template advances, but each step must still be 45 degrees.
    int steps = 0;
    for (size_t i = 1; i < angles.size(); ++i) {
        const int delta = line_angle_delta(angles[i - 1], angles[i]);
        CAPTURE(i, angles[i - 1], angles[i]);
        // Split rather than "delta == 0 || delta == 45" so Catch2 can show the operands.
        REQUIRE(delta % 45 == 0);
        REQUIRE(delta <= 45);
        steps += delta == 45;
    }
    CHECK(steps > 0);
}

TEST_CASE("True non-planar top surfaces work without Z contouring", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"nonplanar_top_surface_resolution", 0.2},
         {"nonplanar_top_surface_min_height", 0.08},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});

    const std::vector<ExtrusionPath> paths = nonplanar_top_paths(print);
    if (paths.empty()) {
        REQUIRE(check_rejected_nonplanar_fallback(print));
        return;
    }
    REQUIRE_FALSE(paths.empty());
    const std::vector<ExtrusionPath> boundary_paths = nonplanar_perimeter_paths(print);
    // The complete configured wall stack is draped with the skin. Leaving a
    // nominal-Z inner wall at this boundary reintroduces stair steps and can
    // collide with the top raster. The outer wall retains dimensional
    // accuracy while Arachne closes variable-width wall-to-fill gaps.
    CHECK_FALSE(boundary_paths.empty());
    CHECK(has_connected_nonplanar_wall_loop(print));
    // A completely selected wall has no in-layer planar/non-planar boundary.
    // It therefore remains one closed, continuously contoured loop; forcing
    // its seam down to the nominal owner Z would introduce a notch on every
    // transition course. Attachment is supplied by the aligned flat
    // foundation and the preceding wall course, which are validated below.
    CHECK(std::any_of(boundary_paths.begin(), boundary_paths.end(),
        [](const ExtrusionPath &path) {
            if (path.polyline.points.size() < 3 ||
                path.polyline.points.front().head<2>() !=
                    path.polyline.points.back().head<2>() ||
                path.polyline.points.front().z() !=
                    path.polyline.points.back().z())
                return false;
            const auto [minimum, maximum] = std::minmax_element(
                path.polyline.points.begin(), path.polyline.points.end(),
                [](const Point3 &left, const Point3 &right) {
                    return left.z() < right.z();
                });
            return maximum->z() > minimum->z();
        }));

    // The fill domain is already inset from the generated wall stack. Row
    // phase must not add another half-spacing at either edge, otherwise the
    // skin leaves a visible wedge beside an otherwise valid draped wall.
    // Inspect the interior of the outer non-planar wall and require the
    // deposited wall/skin envelopes to form one closed surface. A 0.05 mm
    // opening removes only polygon rounding noise, not a printable gap.
    Points outer_wall_points;
    Polygons deposited_surface;
    for (const ExtrusionPath &path : boundary_paths) {
        if (path.inset_idx == 0)
            for (const Point3 &point : path.polyline.points)
                outer_wall_points.emplace_back(point.to_point());
        path.polygons_covered_by_width(deposited_surface, 0.f);
    }
    for (const ExtrusionPath &path : paths)
        path.polygons_covered_by_width(deposited_surface, 0.f);
    REQUIRE(outer_wall_points.size() >= 3);
    ExPolygons expected_surface{ExPolygon(
        Geometry::convex_hull(std::move(outer_wall_points)))};
    expected_surface = offset_ex(expected_surface, -scale_(0.05));
    ExPolygons uncovered_surface = diff_ex(
        expected_surface, union_ex(deposited_surface), ApplySafetyOffset::No);
    uncovered_surface = opening_ex(uncovered_surface, scale_(0.05));
    const double uncovered_surface_area = std::accumulate(
        uncovered_surface.begin(), uncovered_surface.end(), 0.,
        [](double total, const ExPolygon &polygon) {
            return total + std::abs(polygon.area()) *
                SCALING_FACTOR * SCALING_FACTOR;
        });
    CAPTURE(uncovered_surface_area);
    CHECK(uncovered_surface_area < 0.05);
    // The exposed raster remains top surface, while its ordinary top-shell
    // support courses are explicitly internal solid infill. Treating every
    // generated course as top surface was the excessive-material regression;
    // omitting these normal support courses leaves the finishing skin floating.
    CHECK(has_nonplanar_path_with_role(print, erSolidInfill));
    bool has_continuous_z_change = false;
    coord_t maximum_path_z_span = 0;
    size_t x_aligned_segments = 0;
    size_t boundary_anchor_segments = 0;
    size_t short_serpentine_connectors = 0;
    const float maximum_path_width = std::max_element(
        paths.begin(), paths.end(), [](const ExtrusionPath &left,
                                       const ExtrusionPath &right) {
            return left.width < right.width;
        })->width;
    for (const ExtrusionPath &path : paths) {
        REQUIRE(path.role() == erTopSolidInfill);
        REQUIRE(path.z_contoured);
        for (size_t point_idx = 1; point_idx < path.polyline.points.size(); ++point_idx) {
            has_continuous_z_change |= path.polyline.points[point_idx - 1].z() !=
                                       path.polyline.points[point_idx].z();
            const Vec3crd delta = path.polyline.points[point_idx] -
                                  path.polyline.points[point_idx - 1];
            if (std::abs(delta.x()) + std::abs(delta.y()) > scale_(0.05)) {
                if (std::abs(delta.y()) <= scale_(0.001)) {
                    ++x_aligned_segments;
                } else if (std::abs(delta.x()) <= scale_(0.001)) {
                    // Arachne may add a long variable-width anchor along the
                    // rectangular wall band.  It closes the bead-envelope
                    // sliver at the wall rather than connecting unrelated
                    // scanlines, so its length is not bounded by raster
                    // spacing.
                    ++boundary_anchor_segments;
                } else {
                    CHECK(delta.head<2>().cast<double>().norm() <= scale_(0.6));
                    ++short_serpentine_connectors;
                }
            }
        }
        const auto [minimum_z, maximum_z] = std::minmax_element(
            path.polyline.points.begin(), path.polyline.points.end(),
            [](const Point3 &lhs, const Point3 &rhs) { return lhs.z() < rhs.z(); });
        maximum_path_z_span = std::max(maximum_path_z_span, maximum_z->z() - minimum_z->z());
    }
    CHECK(has_continuous_z_change);
    CHECK(x_aligned_segments > 0);
    CHECK(boundary_anchor_segments > 0);
    CHECK(boundary_anchor_segments + short_serpentine_connectors > 0);
    // Every point of the finishing course lies on the source plane. Sampling
    // an interior XY by first projecting it to the patch boundary produces a
    // visibly flat plateau even though the emitted XY remains in the
    // interior. The unknown object translation affects only the intercept,
    // so z - slope*x must remain constant across the complete finishing skin.
    const double expected_slope = std::tan(8. * M_PI / 180.);
    double minimum_plane_intercept = std::numeric_limits<double>::max();
    double maximum_plane_intercept = std::numeric_limits<double>::lowest();
    size_t finishing_surface_points = 0;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionPath *path : test_extrusion_paths(region->fills))
                    if (path->nonplanar_surface &&
                        !path->nonplanar_transition &&
                        path->role() == erTopSolidInfill)
                        for (const Point3 &point : path->polyline.points) {
                            const double intercept = layer->print_z +
                                unscale_(point.z()) -
                                expected_slope * unscale_(point.x());
                            minimum_plane_intercept = std::min(
                                minimum_plane_intercept, intercept);
                            maximum_plane_intercept = std::max(
                                maximum_plane_intercept, intercept);
                            ++finishing_surface_points;
                        }
    REQUIRE(finishing_surface_points > 0);
    CHECK(maximum_plane_intercept - minimum_plane_intercept < 0.01);
    // The boundary is the original slicer-owned wall loop, not a second
    // Arachne outline generated from the finishing patch. This keeps its
    // dimensional contour, configured inset count and seam topology.
    CHECK(std::any_of(boundary_paths.begin(), boundary_paths.end(),
        [](const ExtrusionPath &path) {
            return path.nonplanar_clearance_validated;
        }));
    // The final curved skin is generated from one projected surface rather
    // than nominal-layer fragments, so a raster may cross several ordinary
    // layer heights continuously. The stepped planar shell below supports it.
    CHECK(unscale<double>(maximum_path_z_span) > 0.2 + EPSILON);

    // Every owner course that survives final graph validation must reach the
    // writer. Conventional island tours are built from 2D slice centroids and
    // may omit an island containing only variable-Z material. That previously
    // dropped two complete penultimate courses from the Benchy stern while
    // the finishing course was still emitted above them.
    std::set<int64_t> expected_nonplanar_owner_z;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers()) {
            bool owns_variable_z_path = false;
            for (const LayerRegion *region : layer->regions()) {
                owns_variable_z_path |=
                    has_variable_z_nonplanar_path(region->perimeters);
                owns_variable_z_path |=
                    has_variable_z_nonplanar_path(region->fills);
            }
            if (owns_variable_z_path)
                expected_nonplanar_owner_z.emplace(
                    int64_t(std::llround(layer->print_z * 100000.)));
        }
    REQUIRE_FALSE(expected_nonplanar_owner_z.empty());

    ScopedTemporaryFile gcode_file(".gcode");
    GCodeProcessorResult preview;
    REQUIRE_NOTHROW(print.export_gcode(gcode_file.string(), &preview, nullptr));
    std::ifstream stream(gcode_file.string());
    REQUIRE(stream.good());
    const std::string gcode((std::istreambuf_iterator<char>(stream)),
                            std::istreambuf_iterator<char>());
    CHECK_FALSE(gcode.empty());
    CHECK(gcode.find(";TYPE:Non-planar top surface") != std::string::npos);
    CHECK(gcode.find(";TYPE:Non-planar transition") != std::string::npos);
    std::set<int64_t> emitted_nonplanar_owner_z;
    std::optional<int64_t> current_owner_z;
    std::istringstream owner_lines(gcode);
    for (std::string line; std::getline(owner_lines, line);) {
        if (line.rfind(";Z:", 0) == 0) {
            current_owner_z = int64_t(std::llround(
                std::stod(line.substr(3)) * 100000.));
        } else if (current_owner_z &&
                   line.find("; non-planar ") != std::string::npos) {
            emitted_nonplanar_owner_z.emplace(*current_owner_z);
        }
    }
    for (const int64_t owner_z : expected_nonplanar_owner_z) {
        CAPTURE(double(owner_z) / 100000.);
        CHECK(emitted_nonplanar_owner_z.count(owner_z) == 1);
    }
    // Adjacent variable-width pieces are one wall even when Arachne represents
    // them as separate ExtrusionPaths. Their intentional bead contact must not
    // be mistaken for a travel collision. Genuine moves between disconnected
    // rasters may still need clearance, so reject only a raise whose eventual
    // XYZ target was already within the normal geometry join tolerance.
    Vec3d gcode_position = Vec3d::Zero();
    bool have_gcode_position = false;
    std::optional<Vec3d> position_before_clearance_raise;
    size_t spurious_clearance_raises = 0;
    std::istringstream clearance_lines(gcode);
    for (std::string line; std::getline(clearance_lines, line);) {
        if (line.rfind("G0 ", 0) != 0 && line.rfind("G1 ", 0) != 0)
            continue;
        Vec3d next_position = gcode_position;
        bool has_coordinate = false;
        std::istringstream words(line);
        for (std::string word; words >> word;) {
            if (word.size() < 2)
                continue;
            const int axis = word.front() == 'X' ? 0 :
                             word.front() == 'Y' ? 1 :
                             word.front() == 'Z' ? 2 : -1;
            if (axis >= 0) {
                next_position[axis] = std::stod(word.substr(1));
                has_coordinate = true;
            }
        }
        if (line.find("raise for non-planar toolhead clearance") !=
                std::string::npos && have_gcode_position)
            position_before_clearance_raise = gcode_position;
        if (line.find("set Z for variable-Z surface") != std::string::npos &&
            position_before_clearance_raise) {
            const Vec3d delta = next_position - *position_before_clearance_raise;
            spurious_clearance_raises +=
                delta.head<2>().norm() <= 0.05 && std::abs(delta.z()) <= 0.05;
            position_before_clearance_raise.reset();
        }
        if (has_coordinate) {
            gcode_position = next_position;
            have_gcode_position = true;
        }
    }
    CHECK(spurious_clearance_raises == 0);
    // A mixed wall must be written as one extrusion entity. Splitting it at
    // the planar/non-planar metadata boundary produces the characteristic
    // retract, clearance travel and isolated raised contour that this feature
    // is intended to replace.
    bool wall_started = false;
    bool retracted_after_wall = false;
    bool continuous_wall_transition = false;
    bool nonplanar_started = false;
    std::istringstream gcode_lines(gcode);
    for (std::string line; std::getline(gcode_lines, line);) {
        if (line == ";LAYER_CHANGE") {
            nonplanar_started = false;
            wall_started = false;
            retracted_after_wall = false;
        } else if (line == ";TYPE:Outer wall" || line == ";TYPE:Inner wall" ||
                   line == ";TYPE:Brick wall") {
            wall_started = true;
            retracted_after_wall = false;
        } else if (wall_started && line.find("; retract") != std::string::npos) {
            retracted_after_wall = true;
        } else if (line.rfind(";TYPE:Non-planar", 0) == 0) {
            continuous_wall_transition |= !retracted_after_wall;
            nonplanar_started = true;
        } else if (line.rfind(";TYPE:", 0) == 0 && line != ";TYPE:Custom") {
            CAPTURE(line);
            CHECK_FALSE(nonplanar_started);
        }
    }
    CHECK(continuous_wall_transition);

    std::map<unsigned int, std::pair<float, float>> preview_z_ranges;
    for (const GCodeProcessorResult::MoveVertex &move : preview.moves) {
        if (move.type != EMoveType::Extrude || move.extrusion_role != erNonplanarSurface)
            continue;
        auto range = preview_z_ranges.try_emplace(
            move.layer_id, std::numeric_limits<float>::max(), std::numeric_limits<float>::lowest()).first;
        range->second.first  = std::min(range->second.first, move.position.z());
        range->second.second = std::max(range->second.second, move.position.z());
    }
    REQUIRE_FALSE(preview_z_ranges.empty());
    CHECK(std::any_of(preview_z_ranges.begin(), preview_z_ranges.end(), [](const auto &entry) {
        return entry.second.second - entry.second.first > 0.001f;
    }));
}

TEST_CASE("A connected non-planar top surface transitions across upper layer operations", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"nonplanar_top_surface_layers", 5},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});

    if (check_rejected_nonplanar_fallback(print))
        return;
    size_t owning_layers = 0;
    coord_t deepest_relative_z = 0;
    size_t planar_anchored_paths = 0;
    size_t unsupported_anchor_points = 0;
    size_t planar_wall_anchor_paths = 0;
    size_t unsupported_wall_anchor_points = 0;
    std::map<std::pair<coord_t, coord_t>, std::vector<double>> shell_z_by_xy;
    std::set<std::pair<coord_t, coord_t>> sparse_transition_xy;
    std::set<const Layer *> nonplanar_top_owner_layers;
    std::set<const Layer *> nonplanar_wall_owner_layers;
    for (const PrintObject *object : print.objects()) {
        for (const Layer *layer : object->layers()) {
            bool owns_nonplanar_top = false;
            for (const LayerRegion *region : layer->regions()) {
                const auto inspect = [&](const ExtrusionEntityCollection &collection) {
                    for (const ExtrusionPath *path : test_extrusion_paths(collection)) {
                        if (!path->nonplanar_surface)
                            continue;
                        const bool finishing_skin =
                            path->role() == erTopSolidInfill;
                        const bool transition_support =
                            path->nonplanar_transition &&
                            (path->role() == erInternalInfill ||
                             path->role() == erSolidInfill);
                        if (!finishing_skin && !transition_support)
                            continue;
                        if (finishing_skin) {
                            owns_nonplanar_top = true;
                            nonplanar_top_owner_layers.insert(layer);
                        }
                        for (const Point3 &point : path->polyline.points) {
                            deepest_relative_z = std::min(deepest_relative_z, point.z());
                            const auto xy = std::make_pair(point.x(), point.y());
                            shell_z_by_xy[xy].push_back(
                                layer->print_z + unscale_(point.z()));
                            if (transition_support)
                                sparse_transition_xy.insert(xy);
                        }

                        if (!path->nonplanar_transition ||
                            path->nonplanar_feature_transition)
                            continue;
                        std::vector<const Layer *> support_layers;
                        support_layers.reserve(path->polyline.points.size());
                        bool lies_on_planar_courses = true;
                        for (const Point3 &point : path->polyline.points) {
                            const double absolute_z = layer->print_z + unscale_(point.z());
                            const auto nearest = std::min_element(
                                object->layers().begin(), object->layers().end(),
                                [absolute_z](const Layer *left, const Layer *right) {
                                    return std::abs(left->print_z - absolute_z) <
                                           std::abs(right->print_z - absolute_z);
                                });
                            if (nearest == object->layers().end() ||
                                std::abs((*nearest)->print_z - absolute_z) > 1e-4) {
                                lies_on_planar_courses = false;
                                break;
                            }
                            support_layers.emplace_back(*nearest);
                        }
                        if (!lies_on_planar_courses)
                            continue;
                        ++planar_anchored_paths;
                        for (size_t point_idx = 0;
                             point_idx < path->polyline.points.size(); ++point_idx)
                            unsupported_anchor_points += !Geometry::contains(
                                support_layers[point_idx]->lslices,
                                path->polyline.points[point_idx].to_point());
                    }
                };
                inspect(region->perimeters);
                inspect(region->fills);

                const auto inspect_wall_anchors = [&](auto &&self,
                                                      const ExtrusionEntity &entity) -> void {
                    if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity)) {
                        if (!path->nonplanar_surface ||
                            !is_perimeter(path->role()) || path->polyline.points.empty())
                            return;
                        nonplanar_wall_owner_layers.insert(layer);
                        std::vector<const Layer *> support_layers;
                        support_layers.reserve(path->polyline.points.size());
                        bool lies_on_planar_courses = true;
                        for (const Point3 &point : path->polyline.points) {
                                const double absolute_z =
                                    layer->print_z + unscale_(point.z());
                                const auto support = std::min_element(
                                    object->layers().begin(), object->layers().end(),
                                    [absolute_z](const Layer *left, const Layer *right) {
                                        return std::abs(left->print_z - absolute_z) <
                                               std::abs(right->print_z - absolute_z);
                                    });
                                if (support == object->layers().end() ||
                                    std::abs((*support)->print_z - absolute_z) > 1e-4) {
                                    lies_on_planar_courses = false;
                                    break;
                                }
                                support_layers.emplace_back(*support);
                        }
                        if (!lies_on_planar_courses)
                            return;
                        ++planar_wall_anchor_paths;
                        for (size_t point_idx = 0;
                             point_idx < path->polyline.points.size(); ++point_idx) {
                            const ExPolygons support_area = offset_ex(
                                support_layers[point_idx]->lslices,
                                scale_(0.5 * double(path->width) + 0.02));
                            unsupported_wall_anchor_points += !Geometry::contains(
                                support_area,
                                path->polyline.points[point_idx].to_point());
                        }
                    } else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
                        for (const ExtrusionPath &path : loop->paths)
                            self(self, path);
                    } else if (const auto *multipath =
                                   dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
                        for (const ExtrusionPath &path : multipath->paths)
                            self(self, path);
                    } else if (const auto *collection =
                                   dynamic_cast<const ExtrusionEntityCollection *>(&entity)) {
                        for (const ExtrusionEntity *child : collection->entities)
                            self(self, *child);
                    }
                };
                inspect_wall_anchors(inspect_wall_anchors, region->perimeters);
                inspect_wall_anchors(inspect_wall_anchors, region->fills);
            }
            owning_layers += owns_nonplanar_top;
        }
    }

    // Only the exposed course is top-surface fill. The configured lower
    // courses are sparse structural transitions; labeling or filling all of
    // them as top skin consumes excessive material and replaces valid infill.
    REQUIRE(owning_layers == 1);
    // The boundary-reaching wedge retains one connected planar foundation and
    // one exposed surface-following boundary. Intermediate generated skin
    // courses are allowed to bond to the conventional slicer-owned wall graph;
    // requiring a newly projected closed perimeter on every raster course
    // recreates the dense, mutually colliding rings this regression guards
    // against. Perimeters keep their original slicer owner when one connected
    // wall spans multiple absolute Z courses, so owner IDs need not match the
    // raster owners one-for-one.
    REQUIRE_FALSE(nonplanar_top_owner_layers.empty());
    REQUIRE(nonplanar_wall_owner_layers.size() >= 2);
    const auto earlier_layer = [](const Layer *left, const Layer *right) {
        return left->print_z < right->print_z;
    };
    const Layer *first_top_owner = *std::min_element(
        nonplanar_top_owner_layers.begin(), nonplanar_top_owner_layers.end(),
        earlier_layer);
    const Layer *first_wall_owner = *std::min_element(
        nonplanar_wall_owner_layers.begin(), nonplanar_wall_owner_layers.end(),
        earlier_layer);
    CAPTURE(first_top_owner->id(), first_wall_owner->id());
    CHECK(first_wall_owner->print_z <= first_top_owner->print_z + 1e-4);
    // Generated skin courses remain anchored to their actual XY footprint.
    // Retained walls are checked separately below because their original XY
    // contour is intentionally preserved for dimensional accuracy.
    // The ordinary planar foundation is no longer emitted a second time as a
    // generated blend=0 path. Exact-course generated anchors must therefore
    // be absent; support for the first generated course is checked against
    // the preceding retained layer below.
    CHECK(planar_anchored_paths == 0);
    CHECK(unsupported_anchor_points == 0);
    // The retained perimeter graph starts on the same real flat course as the
    // dense foundation.  This is intentional: it gives the first rising wall
    // an attached planar endpoint instead of beginning on the already stepped
    // contour.  Every such anchor still has to lie inside the supporting bead
    // envelope.
    CHECK(planar_wall_anchor_paths > 0);
    CHECK(unsupported_wall_anchor_points == 0);
    // Corresponding points in the blended stack may be owned by different
    // nominal layers, but no adjacent deposited course may be farther apart
    // than the configured layer height. Selecting the support course below
    // the requested transition depth adds a rounding remainder to the stack
    // and makes the visible finishing shell float above its predecessor.
    size_t aligned_stack_points = 0;
    size_t foundation_points = 0;
    size_t unsupported_foundation_points = 0;
    double maximum_shell_gap = 0.;
    double maximum_foundation_gap = 0.;
    double minimum_inferred_anchor = std::numeric_limits<double>::max();
    double maximum_inferred_anchor = std::numeric_limits<double>::lowest();
    REQUIRE(print.objects().size() == 1);
    const auto object_layers = print.objects().front()->layers();
    for (auto &[xy, z_values] : shell_z_by_xy) {
        // Rows which exist only in the requested upper solid skins are
        // intentionally absent from deep sparse transition support. They are
        // bridge/top-skin spans and cannot be extrapolated to a per-row flat
        // anchor. Validate the complete aligned stack on rows retained by the
        // sparse structural transition.
        if (sparse_transition_xy.count(xy) == 0)
            continue;
        std::sort(z_values.begin(), z_values.end());
        z_values.erase(std::unique(z_values.begin(), z_values.end(),
            [](double left, double right) {
                return std::abs(left - right) < 1e-4;
            }), z_values.end());
        if (z_values.size() < 5)
            continue;
        ++aligned_stack_points;
        const double shell_step =
            (z_values.back() - z_values.front()) /
            double(z_values.size() - 1);
        const double inferred_anchor = z_values.front() - shell_step;
        minimum_inferred_anchor = std::min(
            minimum_inferred_anchor, inferred_anchor);
        maximum_inferred_anchor = std::max(
            maximum_inferred_anchor, inferred_anchor);
        const double first_generated_z = z_values.front();
        auto foundation = std::lower_bound(
            object_layers.begin(), object_layers.end(),
            first_generated_z - 1e-4,
            [](const Layer *layer, double z) { return layer->print_z < z; });
        if (foundation != object_layers.begin()) {
            --foundation;
            ++foundation_points;
            const double gap = first_generated_z - (*foundation)->print_z;
            maximum_foundation_gap = std::max(maximum_foundation_gap, gap);
            const ExPolygons support_area = offset_ex(
                (*foundation)->lslices, scale_(0.25));
            unsupported_foundation_points +=
                gap > 0.2 + 1e-4 ||
                !Geometry::contains(support_area, Point(xy.first, xy.second));
        }
        for (size_t idx = 1; idx < z_values.size(); ++idx)
            maximum_shell_gap = std::max(
                maximum_shell_gap, z_values[idx] - z_values[idx - 1]);
    }
    CHECK(aligned_stack_points > 0);
    CHECK(foundation_points > 0);
    CHECK(unsupported_foundation_points == 0);
    CHECK(maximum_foundation_gap <= 0.2 + 1e-4);
    CHECK(maximum_shell_gap <= 0.2 + 1e-4);
    // Every XY column must extrapolate to the same horizontal foundation.
    // Anchoring each point to surface_z - shell_depth reproduces a hidden
    // staircase and yields different inferred anchors across the roof.
    CHECK(maximum_inferred_anchor - minimum_inferred_anchor <= 0.02);
    // Walls remain in the original perimeter graph rather than being cloned
    // from a finishing-patch outline. A vertical-sided wedge legitimately has
    // the same XY wall footprint on every course, so connectivity—not forced
    // lateral motion—is the invariant here.
    CHECK_FALSE(nonplanar_perimeter_paths(print).empty());
    // At least one owner contains a path originating more than one nominal
    // layer below it, preserving continuous multi-layer Z motion.
    CHECK(deepest_relative_z < -scale_(0.2));

    // An open perimeter may be surface-following only when a loop or
    // multipath owns its connection to the neighboring planar wall pieces.
    // A bare path child would be scheduled as a separate operation and leave
    // the characteristic retract/travel-isolated raised Arachne fragment.
    size_t isolated_open_nonplanar_walls = 0;
    const auto inspect_collection = [&](auto &&self,
                                        const ExtrusionEntityCollection &collection) -> void {
        for (const ExtrusionEntity *entity : collection.entities) {
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                isolated_open_nonplanar_walls +=
                    path->nonplanar_surface && is_perimeter(path->role()) &&
                    path->first_point() != path->last_point();
            } else if (const auto *nested =
                           dynamic_cast<const ExtrusionEntityCollection *>(entity)) {
                self(self, *nested);
            }
            // ExtrusionLoop and ExtrusionMultiPath intentionally own open
            // component paths, so their children are connected by contract.
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                inspect_collection(inspect_collection, region->perimeters);
                inspect_collection(inspect_collection, region->fills);
            }
    CHECK(isolated_open_nonplanar_walls == 0);
}

static void init_native_roof_print(Print &print, double angle, bool infill_first = false)
{
    Test::init_and_process_print({shallow_top_wedge(angle)}, print, {
        {"top_surface_z_mode", "nonplanar_top_surface"}, {"nonplanar_top_surface", 1},
        {"nonplanar_top_surface_max_angle", 45}, {"nonplanar_top_surface_layers", 5},
        {"sparse_infill_density", 100}, {"sparse_infill_pattern", "rectilinear"},
        {"internal_solid_infill_pattern", "rectilinear"}, {"top_surface_pattern", "rectilinear"},
        {"wall_loops", 2}, {"zaa_enabled", 0}, {"layer_height", 0.2}, {"is_infill_first", infill_first},
        {"initial_layer_print_height", 0.2}, {"min_layer_height", "0.07"}, {"max_layer_height", "0.3"}
    });
}

TEST_CASE("Native non-planar roof planning retains a complete supported finishing interior",
          "[Fill][NonplanarSurface][NativeRoofCoverage]")
{
    const unsigned int original_log_level = get_logging_level();
    ScopeGuard restore_log_level([original_log_level]() { set_logging_level(original_log_level); });
    if (std::getenv("ORCA_NONPLANAR_REGRESSION_GCODE") != nullptr)
        set_logging_level(4);
    const double angle = GENERATE(3., 8.);
    Print print;
    init_native_roof_print(print, angle);
    const auto paths = nonplanar_top_paths(print);
    REQUIRE_FALSE(paths.empty()); // Rejection/fallback is not a successful roof.
    Polygons deposited;
    for (const ExtrusionPath &path : paths)
        path.polygons_covered_by_width(deposited, 0.f);
    const BoundingBox bounds = print.objects().front()->bounding_box();
    const ExPolygons interior = offset_ex(ExPolygons{ExPolygon(bounds.polygon())}, -scale_(2.));
    REQUIRE_FALSE(interior.empty());
    CHECK(diff_ex(interior, union_ex(deposited), ApplySafetyOffset::Yes).empty());
    const auto &layers = print.objects().front()->layers();
    size_t first_owner = layers.size();
    std::set<int> heights;
    size_t wall_courses = 0;
    ExPolygons anchor_footprint;
    // Local flow splits an unchanged wall chain into several paths. Rejoin
    // their XY centerlines so separate path endcaps do not replace loop joins
    // in the footprint comparison.
    const auto wall_footprint = [](const ExtrusionEntityCollection &collection) {
        Polygons footprint;
        std::optional<ExtrusionPath> chain;
        const auto flush = [&]() {
            if (chain) {
                chain->polygons_covered_by_width(footprint, 0.f);
                chain.reset();
            }
        };
        for (const ExtrusionPath *path : test_extrusion_paths(collection)) {
            if (!is_perimeter(path->role()) || path->polyline.points.empty())
                continue;
            if (chain && (chain->width != path->width || chain->inset_idx != path->inset_idx ||
                chain->last_point3().to_point() != path->first_point3().to_point()))
                flush();
            if (!chain) {
                chain = *path;
                for (Point3 &point : chain->polyline.points)
                    point.z() = 0;
            } else {
                for (size_t i = 1; i < path->polyline.points.size(); ++i)
                    chain->polyline.points.emplace_back(path->polyline.points[i].x(), path->polyline.points[i].y(), coord_t(0));
            }
        }
        flush();
        return union_ex(footprint);
    };
    for (size_t owner = 0; owner < layers.size(); ++owner) {
        Polygons walls;
        for (const ExtrusionPath *path : test_extrusion_paths(layers[owner]->regions().front()->perimeters)) {
            if (!path->nonplanar_surface || !is_perimeter(path->role()))
                continue;
            if (first_owner == layers.size()) {
                first_owner = owner;
                REQUIRE(owner > 0);
                anchor_footprint = wall_footprint(layers[owner - 1]->regions().front()->perimeters);
            }
            CHECK(path->height >= 0.07 - 1e-5);
            CHECK(path->height <= 0.3 + 1e-5);
            heights.insert(int(std::lround(path->height * 10000)));
            CHECK_THAT(path->mm3_per_mm,
                Catch::Matchers::WithinAbs(Flow(path->width, path->height, 0.f).mm3_per_mm(), 1e-6));
            if (owner == first_owner)
                for (const Point3 &point : path->polyline.points) {
                    const double height = layers[owner]->print_z + unscale_(point.z()) - layers[owner - 1]->print_z;
                    CHECK(height >= 0.07 - 1e-5);
                    CHECK(height <= 0.3 + 1e-5);
                }
            path->polygons_covered_by_width(walls, 0.f);
        }
        if (!walls.empty()) {
            ++wall_courses;
            for (const ExtrusionPath *fill : test_extrusion_paths(layers[owner]->regions().front()->fills))
                CHECK((fill->nonplanar_surface || fill->nonplanar_schedule_owned));
            // Every course retains the full dimensional wall footprint;
            // interior planar stair-cut edges must not become new walls.
            const ExPolygons actual = wall_footprint(layers[owner]->regions().front()->perimeters);
            INFO("angle=" << angle << " owner=" << owner << " missing area="
                 << area(diff_ex(anchor_footprint, actual, ApplySafetyOffset::Yes)) * SCALING_FACTOR * SCALING_FACTOR);
            CHECK(diff_ex(actual, anchor_footprint, ApplySafetyOffset::Yes).empty());
            CHECK(diff_ex(anchor_footprint, actual, ApplySafetyOffset::Yes).empty());
        }
    }
    CHECK(wall_courses > 1);
    CHECK(heights.size() > 1);
}

TEST_CASE("Native roof export must qualify actual nozzle-tip clearance",
          "[.NonplanarExportQualification][NotWorking]")
{
    // Explicit qualification gate, not a passing fallback test. Native
    // wall/infill endpoints still overlap the finite nozzle tip on slopes;
    // safe scheduling/path redesign is required before enabling this mode.
    Print print;
    const bool infill_first = GENERATE(false, true);
    const double angle = GENERATE(3., 8.);
    CAPTURE(infill_first, angle);
    init_native_roof_print(print, angle, infill_first);
    REQUIRE_FALSE(nonplanar_top_paths(print).empty());
    const std::string exported = Test::gcode(print);
    REQUIRE_FALSE(exported.empty());
    CHECK(exported.find("non-planar approach/departure") != std::string::npos);
}

TEST_CASE("Non-planar walls respect the configured wall sequence", "[Fill][NonplanarSurface][WallSequence]")
{
    const size_t mode = GENERATE(0u, 1u, 2u);
    const char *sequences[] = {"inner wall/outer wall", "outer wall/inner wall", "inner-outer-inner wall"};
    const std::vector<unsigned int> expected[] = {{2, 1, 0}, {0, 1, 2}, {2, 0, 1}};
    CAPTURE(mode);
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"wall_loops", 3},
         {"wall_sequence", sequences[mode]},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});
    if (!check_rejected_nonplanar_fallback(print))
        CHECK(nonplanar_wall_inset_order(print) == expected[mode]);
}

TEST_CASE("True non-planar top surfaces leave paths planar when disabled", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"nonplanar_top_surface", 0}, {"zaa_enabled", 0}, {"layer_height", 0.2}});

    CHECK(nonplanar_top_paths(print).empty());
}

TEST_CASE("Disabled surface Z mode ignores stale legacy non-planar flags",
          "[Fill][NonplanarSurface][GCode][Regression]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "disabled"},
         // Older projects may retain both compatibility booleans. The visible
         // selector is authoritative when it is explicitly present.
         {"nonplanar_top_surface", 1}, {"zaa_enabled", 1},
         {"layer_height", 0.2}});

    CHECK(nonplanar_top_paths(print).empty());
    CHECK(nonplanar_perimeter_paths(print).empty());
    ScopedTemporaryFile gcode_file(".gcode");
    REQUIRE_NOTHROW(print.export_gcode(gcode_file.string(), nullptr, nullptr));
    std::ifstream stream(gcode_file.string());
    const std::string gcode{
        std::istreambuf_iterator<char>(stream),
        std::istreambuf_iterator<char>()};
    CHECK(gcode.find(";TYPE:Non-planar top surface") == std::string::npos);
    CHECK(gcode.find(";TYPE:Non-planar transition") == std::string::npos);
}

TEST_CASE("Horizontal top surfaces are not classified as non-planar", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {Slic3r::Test::cube(10.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});

    CHECK(nonplanar_top_paths(print).empty());
    CHECK(nonplanar_perimeter_paths(print).empty());
}

TEST_CASE("A non-planar selection outside the roof leaves the complete native paths",
          "[Fill][NonplanarSurface][NonplanarSelection][Regression]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_selection_min_z", 1.},
         {"nonplanar_selection_max_z", 5.},
         {"layer_height", 0.2}});
    CHECK(nonplanar_top_paths(print).empty());
    CHECK(nonplanar_perimeter_paths(print).empty());
    REQUIRE_FALSE(print.objects().empty());
    size_t walls = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            walls += region->perimeters.entities.size();
    CHECK(walls > 0);
}

TEST_CASE("True non-planar top surfaces respect the configured surface angle", "[Fill][NonplanarSurface]")
{
    Print accepted;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, accepted,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 10},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});
    if (!check_rejected_nonplanar_fallback(accepted))
        CHECK_FALSE(nonplanar_top_paths(accepted).empty());

    Print rejected;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, rejected,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 5},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});
    CHECK(nonplanar_top_paths(rejected).empty());
}

TEST_CASE("Doubly curved top surfaces use closed non-planar tracks", "[Fill][NonplanarSurface]")
{
    TriangleMesh dome = make_sphere(10., PI / 24.);
    dome.translate(Vec3f(0.f, 0.f, 10.f));

    Print print;
    Slic3r::Test::init_and_process_print(
        {dome}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 20},
         {"nonplanar_top_surface_resolution", 0.2},
         {"nonplanar_top_surface_min_height", 0.05},
         {"top_surface_pattern", "rectilinear"},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});

    const std::vector<ExtrusionPath> paths = nonplanar_top_paths(print);
    if (check_rejected_nonplanar_fallback(print))
        return;
    REQUIRE_FALSE(paths.empty());
    // The configured rectilinear pattern remains appropriate for a plane,
    // even one sloped in both X and Y. A sphere's gradient changes across
    // both XY directions, so the adaptive non-planar generator must instead
    // follow it with closed concentric courses.
    CHECK(std::any_of(paths.begin(), paths.end(), [](const ExtrusionPath &path) {
        return path.polyline.points.size() > 3 &&
               path.polyline.points.front() == path.polyline.points.back();
    }));
}

TEST_CASE("Compact wall-only slopes do not emit isolated non-planar loops",
          "[Fill][NonplanarSurface][PerimeterOnly]")
{
    const unsigned int original_log_level = get_logging_level();
    ScopeGuard restore_log_level([original_log_level]() { set_logging_level(original_log_level); });
    if (std::getenv("ORCA_NONPLANAR_REGRESSION_GCODE") != nullptr)
        set_logging_level(4);
    const bool hybrid = GENERATE(false, true);
    const bool brick = GENERATE(false, true);
    CAPTURE(hybrid, brick);
    ExPolygon footprint(make_circle_num_segments(scale_(3.), 48));
    Polygon hole = make_circle_num_segments(scale_(1.5), 48);
    hole.reverse();
    footprint.holes.emplace_back(std::move(hole));
    const double slope = std::tan(8. * M_PI / 180.);
    TriangleMesh model = extrude_sloped_footprint(
        footprint, [](double) { return 0.; },
        [slope](double x) { return 8. + slope * x; });

    Print print;
    Slic3r::Test::init_and_process_print(
        {std::move(model)}, print,
        {{"top_surface_z_mode", hybrid ? "nonplanar_with_z_contouring_fallback" : "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"perimeter_layering", brick ? "brick" : "standard"},
         {"staggered_perimeter_offset", "50%"},
         {"wall_generator", "arachne"},
         {"wall_loops", 3}, {"zaa_enabled", hybrid}, {"layer_height", 0.2}});

    // The hollow rim must actually be accepted, not merely left planar to
    // satisfy a vacuous no-collision test. Its hole and outer envelope must
    // survive the common wall/skin generation path.
    const std::vector<ExtrusionPath> walls = nonplanar_perimeter_paths(print);
    REQUIRE_FALSE(walls.empty());
    size_t continuous_joins = 0;
    const auto check_joined_walls = [&](auto &&self, const ExtrusionEntity &entity) -> void {
        const ExtrusionPaths *paths = nullptr;
        if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            paths = &loop->paths;
        else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
            paths = &multipath->paths;
        else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            for (const ExtrusionEntity *child : collection->entities)
                self(self, *child);
        if (paths == nullptr)
            return;
        for (size_t i = 1; i < paths->size(); ++i) {
            const ExtrusionPath &before = (*paths)[i - 1], &after = (*paths)[i];
            if (!before.nonplanar_surface || !after.nonplanar_surface)
                continue;
            ++continuous_joins;
            CHECK(before.last_point3() == after.first_point3());
            CHECK(before.inset_idx == after.inset_idx);
            CHECK(entity.inset_idx == before.inset_idx);
            CHECK(before.mm3_per_mm > 0.);
            CHECK(after.mm3_per_mm > 0.);
        }
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                check_joined_walls(check_joined_walls, region->perimeters);
                check_joined_walls(check_joined_walls, region->fills);
            }
    // Splitting a course for local width or height must preserve continuity.
    // A constant-thickness annulus need not contain a width change.
    CHECK(continuous_joins > 0);
    const Vec2d center = get_extents(print.objects().front()->layers().front()->lslices)
                             .center().cast<double>() * SCALING_FACTOR;
    for (const ExtrusionPath &wall : walls)
        for (const Point3 &point : wall.polyline.points) {
            const double radius = (point.to_point().cast<double>() * SCALING_FACTOR - center).norm();
            CAPTURE(wall.width, wall.height, wall.inset_idx, radius, center.x(), center.y());
            CHECK(radius - 0.5 * wall.width >= 1.45);
            CHECK(radius + 0.5 * wall.width <= 3.05);
        }

    // Geometry acceptance is not a travel-clearance certificate. The annulus
    // can leave the upright nozzle touching raised material at departure.
    // Refusing that transition is preferable to the former unchecked lift;
    // only this explicit safety refusal is allowed, not arbitrary exceptions.
    std::string emitted_gcode;
    try {
        emitted_gcode = Slic3r::Test::gcode(print);
    } catch (const SlicingError &error) {
        REQUIRE_THAT(std::string(error.what()),
            Catch::Matchers::ContainsSubstring("No safe non-planar transition"));
        return;
    }

    // Keep the G-code support audit as a guard against a future implementation
    // reintroducing an unbonded partial wall while still satisfying the simple
    // entity-count assertion above.
    struct Segment { Vec3d start; Vec3d end; bool conventional_wall; };
    std::vector<Segment> deposited;
    size_t wall_crossings = 0;
    size_t wall_underpasses = 0;
    double unsupported_run = 0.;
    double maximum_unsupported_run = 0.;
    double bead_height = 0.2;
    std::optional<Vec3d> previous_extrusion_end;
    std::string type;
    GCodeReader reader;
    reader.parse_buffer(emitted_gcode,
        [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
            const std::string comment(line.comment());
            if (comment.rfind("TYPE:", 0) == 0)
                type = comment.substr(5);
            if (comment.rfind("HEIGHT:", 0) == 0)
                bead_height = std::stod(comment.substr(7));
            if (!line.extruding(self) || line.dist_XY(self) <= 0.01)
                return;
            const Segment current{
                Vec3d(self.x(), self.y(), self.z()),
                Vec3d(line.new_X(self), line.new_Y(self), line.new_Z(self)),
                type == "Outer wall" || type == "Inner wall" || type == "Brick wall"};
            if (type == "Non-planar top surface" || type == "Non-planar transition") {
                const Vec2d delta = (current.end - current.start).head<2>();
                const auto cross = [](const Vec2d &a, const Vec2d &b) {
                    return a.x() * b.y() - a.y() * b.x();
                };
                for (const Segment &previous : deposited) {
                    if (!previous.conventional_wall)
                        continue;
                    const Vec2d other_delta = (previous.end - previous.start).head<2>();
                    const double denominator = cross(delta, other_delta);
                    if (std::abs(denominator) < 1e-10)
                        continue;
                    const Vec2d offset = (previous.start - current.start).head<2>();
                    const double t = cross(offset, other_delta) / denominator;
                    const double u = cross(offset, delta) / denominator;
                    if (t <= 1e-6 || t >= 1. - 1e-6 || u <= 1e-6 || u >= 1. - 1e-6)
                        continue;
                    const double z = current.start.z() + t * (current.end.z() - current.start.z());
                    const double previous_z = previous.start.z() + u * (previous.end.z() - previous.start.z());
                    if (std::abs(z - previous_z) < 0.05)
                        ++wall_crossings;
                    if (previous_z - z >= 0.05 && previous_z - z < 0.18)
                        ++wall_underpasses;
                }
            }
            if (!previous_extrusion_end ||
                (current.start - *previous_extrusion_end).norm() > 0.01)
                unsupported_run = 0.;
            if (comment.find("non-planar perimeter") != std::string::npos ||
                type == "Non-planar transition") {
                const Vec3d midpoint = 0.5 * (current.start + current.end);
                const bool supported = std::any_of(
                    deposited.rbegin(), deposited.rend(),
                    [&](const Segment &candidate) {
                        const Vec2d delta = candidate.end.head<2>() -
                                            candidate.start.head<2>();
                        const double denominator = delta.squaredNorm();
                        const double t = denominator <= EPSILON ? 0. :
                            std::clamp(
                                (midpoint.head<2>() -
                                 candidate.start.head<2>()).dot(delta) /
                                    denominator,
                                0., 1.);
                        const Vec3d support = candidate.start +
                                              t * (candidate.end - candidate.start);
                        const double gap = midpoint.z() - support.z();
                        return (midpoint.head<2>() - support.head<2>()).norm() <= 0.4 &&
                               gap >= 0.04 && gap <= bead_height + 0.06;
                    });
                unsupported_run = supported ? 0. :
                    unsupported_run + (current.end - current.start).head<2>().norm();
                maximum_unsupported_run = std::max(
                    maximum_unsupported_run, unsupported_run);
            }
            deposited.emplace_back(current);
            previous_extrusion_end = current.end;
        });
    // Normal perimeter overhang policy permits a short cantilever, but a
    // projected ring may never become a long floating post-process loop.
    CHECK(maximum_unsupported_run <= 0.8);
    CHECK(wall_crossings == 0);
    CHECK(wall_underpasses == 0);
}

TEST_CASE("Narrow supported top caps remain eligible for non-planar finishing",
          "[Fill][NonplanarSurface][Regression]")
{
    // This has the proportions of Benchy's narrow sloped bow cap: its area is
    // below the broad-patch threshold and its short dimension is below 10 mm,
    // but it still contains a real solid source course. Size alone must not
    // force the hybrid mode to Z-contour geometry that passed support and
    // toolhead-clearance validation.
    Polygon footprint({Point::new_scale(0., 0.), Point::new_scale(6., 0.),
                       Point::new_scale(6., 14.), Point::new_scale(0., 14.)});
    const double slope = std::tan(8. * M_PI / 180.);
    TriangleMesh model = extrude_sloped_footprint(
        ExPolygon(footprint), [](double) { return 0.; },
        [slope](double x) { return 8. + slope * x; });

    Print print;
    Slic3r::Test::init_and_process_print(
        {std::move(model)}, print,
        {{"top_surface_z_mode", "nonplanar_with_z_contouring_fallback"},
         {"nonplanar_top_surface", true}, {"zaa_enabled", true},
         {"nonplanar_top_surface_max_angle", 45},
         {"wall_loops", 3}, {"layer_height", 0.2}});

    if (check_rejected_nonplanar_fallback(print))
        return;
    CHECK_FALSE(nonplanar_top_paths(print).empty());
    CHECK_FALSE(nonplanar_perimeter_paths(print).empty());
    CHECK_FALSE(has_planar_path_inside_nonplanar_top_coverage(print));
}

TEST_CASE("Non-planar skins exclude normal paths from their top footprint", "[Fill][NonplanarSurface]")
{
    Print nonplanar;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, nonplanar,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1}, {"wall_loops", 3},
         {"perimeter_layering", "brick"},
         {"top_surface_expansion", 0.}, {"zaa_enabled", 0}, {"layer_height", 0.2}});

    if (check_rejected_nonplanar_fallback(nonplanar))
        return;
    // Clipping closed loops may split one wall into several path entities, so
    // raw entity counts do not measure replacement. Verify the actual overlap
    // below instead.
    CHECK(perimeter_path_count(nonplanar, erExternalPerimeter) > 0);
    // Brick courses remain active in buried wall regions, while wall sections
    // accepted into the non-planar replacement use only the mesh-following Z
    // schedule. This permits both features in one print without combining two
    // independent offsets on the same physical extrusion.
    CHECK(staggered_perimeter_path_count(nonplanar) > 0);
    const std::vector<ExtrusionPath> nonplanar_walls =
        nonplanar_perimeter_paths(nonplanar);
    CHECK_FALSE(std::any_of(nonplanar_walls.begin(), nonplanar_walls.end(),
        [](const ExtrusionPath &path) { return path.staggered_perimeter; }));
    CHECK(std::any_of(nonplanar_walls.begin(), nonplanar_walls.end(),
        [](const ExtrusionPath &path) { return path.inset_idx == 0; }));
    CHECK(std::any_of(nonplanar_walls.begin(), nonplanar_walls.end(),
        [](const ExtrusionPath &path) { return path.inset_idx == 1; }));
    CHECK(std::any_of(nonplanar_walls.begin(), nonplanar_walls.end(),
        [](const ExtrusionPath &path) { return path.inset_idx == 2; }));
    CHECK_FALSE(has_planar_path_inside_nonplanar_top_coverage(nonplanar));
}

TEST_CASE("Non-planar top skins smooth exposed interlocking wall courses",
          "[Fill][NonplanarSurface][InterlockingWalls]")
{
    TriangleMesh interlocking_control = Slic3r::Test::cube(8.);
    interlocking_control.translate(Vec3f(20.f, 0.f, 0.f));
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.), std::move(interlocking_control)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"perimeter_layering", "interlocking_walls"},
         {"interlocking_wall_amplitude", 0.08},
         {"interlocking_wall_wavelength", 6.0},
         {"interlocking_wall_resolution", 0.4},
         {"wall_loops", 3}, {"zaa_enabled", 0}, {"layer_height", 0.2}});

    if (check_rejected_nonplanar_fallback(print))
        return;
    // Interlocking courses remain available on ordinary geometry in the same
    // print. A wall section whose entire staircase is replaced by the angled
    // transition has one authoritative Z schedule and is intentionally not
    // interlocked a second time.
    CHECK(interlocking_perimeter_path_count(print) > 0);
    const std::vector<ExtrusionPath> exposed = nonplanar_perimeter_paths(print);
    REQUIRE_FALSE(exposed.empty());
    // Once accepted into the exposed skin, the mesh-following schedule is the
    // only Z schedule and preview role on that physical wall section.
    CHECK_FALSE(std::any_of(exposed.begin(), exposed.end(),
        [](const ExtrusionPath &path) { return path.nonplanar_interlocking_wall; }));
    // Covered by the emitted wall/top intersection audit below; keeping the
    // older all-layer polygon scan here makes this focused regression
    // needlessly quadratic for a complete coplanar roof.
}

TEST_CASE("Non-planar Benchy roof output preserves chimney walls and connected blends",
          "[Fill][NonplanarSurface][GCode][Regression]")
{
    const unsigned int original_log_level = get_logging_level();
    ScopeGuard restore_log_level([original_log_level]() { set_logging_level(original_log_level); });
    if (std::getenv("ORCA_NONPLANAR_REGRESSION_GCODE") != nullptr)
        set_logging_level(4);
    const std::string perimeter_mode = GENERATE(
        std::string("standard"), std::string("brick"),
        std::string("interlocking_walls"));
    const bool hybrid = GENERATE(false, true);
    CAPTURE(perimeter_mode, hybrid);

    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({
        {"top_surface_z_mode", hybrid ?
            "nonplanar_with_z_contouring_fallback" : "nonplanar_top_surface"},
        {"nonplanar_top_surface", true},
        {"nonplanar_top_surface_max_angle", 45.},
        {"nonplanar_top_surface_layers", 5},
        {"nonplanar_top_surface_resolution", 0.3},
        {"nonplanar_top_surface_min_height", 0.05},
        {"perimeter_layering", perimeter_mode},
        {"staggered_perimeter_offset", "50%"},
        {"interlocking_wall_amplitude", 0.08},
        {"interlocking_wall_wavelength", 6.0},
        {"interlocking_wall_resolution", 0.4},
        {"wall_generator", "arachne"},
        {"wall_loops", 3},
        {"top_shell_layers", 4},
        {"top_shell_thickness", 0.6},
        {"sparse_infill_density", "15%"},
        {"layer_height", 0.25},
        {"initial_layer_print_height", 0.25},
        {"skirt_loops", 0},
        {"brim_type", "no_brim"},
        {"zaa_enabled", hybrid}
    });

    Print print;
    Model model;
    std::vector<TriangleMesh> meshes;
    meshes.emplace_back(benchy_roof_with_chimney(8.));
    Slic3r::Test::init_print(std::move(meshes), print, model, config, nullptr,
                             false);
    REQUIRE_NOTHROW(print.process());

    const std::vector<ExtrusionPath> top_paths = nonplanar_top_paths(print);
    const std::vector<ExtrusionPath> wall_paths = nonplanar_perimeter_paths(print);
    if (check_rejected_nonplanar_fallback(print))
        return;
    REQUIRE_FALSE(top_paths.empty());
    REQUIRE_FALSE(wall_paths.empty());
    // A top-level non-planar entity is emitted as an independent pressure
    // event. Sub-bead remnants are not useful Arachne width transitions here:
    // they become isolated dots/dashes with their own seam and retract. The
    // generator must either merge a fragment into its connected path or keep
    // the conventional slice for that patch.
    const auto has_short_standalone_path = [](const ExtrusionPath &path) {
        const double minimum_run = std::max(
            0.40, double(path.width));
        const bool short_run = unscale<double>(path.length()) + EPSILON < minimum_run;
        if (short_run)
            WARN("Standalone non-planar path: length=" << unscale<double>(path.length())
                 << " width=" << path.width << " role=" << int(path.role())
                 << " feature_course=" << path.nonplanar_feature_course
                 << " transition=" << path.nonplanar_transition
                 << " validated=" << path.nonplanar_clearance_validated
                 << " replacement_remainder=" << path.nonplanar_replacement_remainder
                 << " start=" << path.first_point3().transpose()
                 << " end=" << path.last_point3().transpose());
        return short_run;
    };
    // The flattened wall_paths list loses parent-loop identity. A short
    // width/height subpath inside a continuous loop is not a separate print
    // event. Test the actual entities, and retain the XYZ join checks below.
    const auto has_short_wall = [&](auto &&self, const ExtrusionEntity &entity) -> bool {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
            return path->nonplanar_surface && has_short_standalone_path(*path);
        const ExtrusionPaths *parts = nullptr;
        if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
            parts = &loop->paths;
        else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(&entity))
            parts = &multipath->paths;
        if (parts) {
            double length = 0., minimum_run = 0.4;
            bool nonplanar = false;
            for (const ExtrusionPath &part : *parts) {
                length += unscale<double>(part.length());
                minimum_run = std::max(minimum_run, double(part.width));
                nonplanar |= part.nonplanar_surface;
            }
            const bool short_run = nonplanar && length + EPSILON < minimum_run;
            if (short_run)
                WARN("Standalone non-planar chain: length=" << length
                     << " minimum=" << minimum_run << " parts=" << parts->size()
                     << " role=" << int(parts->front().role()));
            return short_run;
        }
        if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            return std::any_of(collection->entities.begin(), collection->entities.end(),
                [&](const ExtrusionEntity *child) { return self(self, *child); });
        return false;
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                CHECK_FALSE(has_short_wall(has_short_wall, region->perimeters));
                CHECK_FALSE(has_short_wall(has_short_wall, region->fills));
            }
    ExtrusionPath short_control(erPerimeter, 0.08, 0.4, 0.2);
    short_control.nonplanar_surface = true;
    short_control.polyline.points = {Point3(0, 0, 0), Point3(scale_(0.25), scale_(0.), scale_(0.))};
    CHECK(has_short_wall(has_short_wall, short_control));
    ExtrusionPath continuation(short_control);
    continuation.polyline.points = {short_control.last_point3(), Point3(scale_(0.5), scale_(0.), scale_(0.))};
    ExtrusionMultiPath connected_control(ExtrusionPaths{short_control, continuation});
    CHECK_FALSE(has_short_wall(has_short_wall, connected_control));

    size_t sparse_transition_paths = 0;
    size_t solid_support_transition_paths = 0;
    size_t solid_transition_paths = 0;
    std::map<size_t, double> sparse_transition_length_by_layer;
    std::map<size_t, double> solid_transition_length_by_layer;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                for (const ExtrusionPath *path : test_extrusion_paths(region->fills)) {
                    if (!path->nonplanar_transition)
                        continue;
                    if (path->role() == erInternalInfill) {
                        ++sparse_transition_paths;
                        sparse_transition_length_by_layer[layer->id()] +=
                            unscale<double>(path->length());
                    } else if (path->role() == erSolidInfill) {
                        ++solid_support_transition_paths;
                    } else if (path->role() == erTopSolidInfill) {
                        ++solid_transition_paths;
                        solid_transition_length_by_layer[layer->id()] +=
                            unscale<double>(path->length());
                    }
                }
            }
    CAPTURE(sparse_transition_paths, solid_support_transition_paths,
            solid_transition_paths);
    CHECK(sparse_transition_paths > 0);
    CHECK(solid_support_transition_paths > 0);
    REQUIRE_FALSE(sparse_transition_length_by_layer.empty());
    // The exposed course is the only top-solid raster. A transition carrying
    // top-solid role is a duplicated finishing skin and recreates the former
    // excessive-material/post-processing behavior.
    CHECK(solid_transition_paths == 0);
    CHECK(solid_transition_length_by_layer.empty());
    const double maximum_sparse_course_length = std::max_element(
        sparse_transition_length_by_layer.begin(),
        sparse_transition_length_by_layer.end(),
        [](const auto &left, const auto &right) {
            return left.second < right.second;
        })->second;
    const double finishing_surface_length = std::accumulate(
        top_paths.begin(), top_paths.end(), 0.,
        [](double length, const ExtrusionPath &path) {
            return length + unscale<double>(path.length());
        });
    CAPTURE(maximum_sparse_course_length, finishing_surface_length);
    // Role metadata alone is insufficient: a complete top raster relabeled
    // as internal infill would still make every transition course solid.
    // At the explicit 15% density above, the deposited structural course must
    // contain materially less extrusion than a requested finishing course.
    CHECK(maximum_sparse_course_length < 0.5 * finishing_surface_length);
    // A fixed-Z wall is an ordinary owner-layer perimeter. Leaving only the
    // provisional non-planar flag on it makes the writer emit a separate
    // closed operation without any transition or support relationship.
    // A pitched roof's level end edges are legitimate portions of a sloped
    // loop. Test the complete extrusion entity, not flattened width/height
    // samples which no longer retain their parent wall's topology.
    const auto has_fixed_nonplanar_wall = [&](auto &&self, const ExtrusionEntity &entity) -> bool {
        if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(&entity))
            return std::any_of(collection->entities.begin(), collection->entities.end(),
                [&](const ExtrusionEntity *child) { return self(self, *child); });
        coord_t minimum_z = std::numeric_limits<coord_t>::max();
        coord_t maximum_z = std::numeric_limits<coord_t>::lowest();
        bool nonplanar_wall = false;
        for (const ExtrusionPath *path : test_extrusion_paths(entity)) {
            nonplanar_wall |= is_perimeter(path->role()) && path->nonplanar_surface &&
                !path->nonplanar_schedule_owned &&
                !(path->nonplanar_feature_transition && path->nonplanar_leveling_transition);
            for (const Point3 &point : path->polyline.points) {
                minimum_z = std::min(minimum_z, point.z());
                maximum_z = std::max(maximum_z, point.z());
            }
        }
        return nonplanar_wall && minimum_z <= maximum_z &&
            maximum_z - minimum_z < scale_(0.001);
    };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                CHECK_FALSE(has_fixed_nonplanar_wall(has_fixed_nonplanar_wall, region->perimeters));
                CHECK_FALSE(has_fixed_nonplanar_wall(has_fixed_nonplanar_wall, region->fills));
            }
    CHECK(has_fixed_nonplanar_wall(has_fixed_nonplanar_wall, short_control));
    ExtrusionPath sloped_control(continuation);
    sloped_control.polyline.points.back().z() = scale_(0.1);
    ExtrusionMultiPath mixed_slope_control(ExtrusionPaths{short_control, sloped_control});
    CHECK_FALSE(has_fixed_nonplanar_wall(has_fixed_nonplanar_wall, mixed_slope_control));
    // Grouping disconnected paths in a collection must not hide a bad wall.
    ExtrusionEntityCollection disconnected_control;
    disconnected_control.entities = {short_control.clone(), sloped_control.clone()};
    CHECK(has_fixed_nonplanar_wall(has_fixed_nonplanar_wall, disconnected_control));
    // The finishing skin owns the requested wall stack. Feature-transition
    // rings around the chimney are a separate dependency and must not hide a
    // missing roof inset in this assertion: omitting an inner roof wall while
    // still insetting the raster for it leaves an unextruded eave band.
    std::set<unsigned int> roof_wall_insets;
    for (const ExtrusionPath &path : wall_paths)
        if (!path.nonplanar_feature_transition &&
            !path.nonplanar_transition && path.inset_idx <= 2)
            roof_wall_insets.insert(path.inset_idx);
    CAPTURE(roof_wall_insets);
    CHECK(roof_wall_insets.count(0) == 1);
    CHECK(roof_wall_insets.count(1) == 1);
    CHECK(roof_wall_insets.count(2) == 1);
    // A nominal inner wall crossing the accepted roof patch is the spurious
    // rectangular "box" seen in the Benchy preview. The top patch must replace
    // that section instead of adding a second closed wall around itself.
    CHECK_FALSE(has_planar_path_inside_nonplanar_top_coverage(print));

    const std::string generated_gcode = Slic3r::Test::gcode(print);
    if (const char *output = std::getenv("ORCA_NONPLANAR_REGRESSION_GCODE")) {
        std::ofstream file(output);
        REQUIRE(file.good());
        file << generated_gcode;
        REQUIRE(file.good());
    }
    REQUIRE_FALSE(generated_gcode.empty());
    CHECK(generated_gcode.find(";TYPE:Non-planar top surface") != std::string::npos);
    CHECK(generated_gcode.find(";TYPE:Non-planar transition") != std::string::npos);
    // Feature deferral changes the wall schedule only. Source-layer infill is
    // the physical foundation for both the draped roof and those walls; moving
    // it down into a later dependency course creates unsupported paths and may
    // cross a bridge that has already been emitted.
    CHECK(generated_gcode.find("surface-following feature fill") ==
          std::string::npos);

    // Validate support in actual print order. Geometry-only containment can
    // pass while the commit step clips away the wall course immediately below
    // the first draped perimeter. That produced a 0.4--0.6 mm vertical gap on
    // the real Benchy even though every generated point remained inside the
    // model slice. A non-planar wall bead must overlap material deposited
    // earlier and no more than one nominal course below it.
    struct DepositedSegment {
        Vec3d start;
        Vec3d end;
    };
    std::vector<DepositedSegment> deposited_segments;
    // Broad phase only: every bead within the existing 0.4 mm contact radius
    // is indexed. Keep the exact distance/Z/order checks below unchanged.
    std::map<std::pair<int, int>, std::vector<size_t>> support_grid;
    const auto deposit = [&](const Vec3d &start, const Vec3d &end) {
        const size_t index = deposited_segments.size();
        deposited_segments.push_back({start, end});
        const Vec2d lower = start.head<2>().cwiseMin(end.head<2>()) - Vec2d::Constant(0.4);
        const Vec2d upper = start.head<2>().cwiseMax(end.head<2>()) + Vec2d::Constant(0.4);
        for (int x = int(std::floor(lower.x())); x <= int(std::floor(upper.x())); ++x)
            for (int y = int(std::floor(lower.y())); y <= int(std::floor(upper.y())); ++y)
                support_grid[{x, y}].push_back(index);
    };
    size_t unsupported_nonplanar_segments = 0;
    std::map<std::string, size_t> unsupported_nonplanar_by_comment;
    std::vector<std::string> unsupported_nonplanar_samples;
    std::map<std::string, std::vector<std::string>>
        unsupported_nonplanar_samples_by_comment;
    std::string support_type;
    double support_height = config.opt_float("layer_height");
    GCodeReader support_reader;
    support_reader.parse_buffer(generated_gcode,
        [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
            const std::string comment(line.comment());
            if (comment.rfind("TYPE:", 0) == 0)
                support_type = comment.substr(5);
            if (comment.rfind("HEIGHT:", 0) == 0)
                support_height = std::stod(comment.substr(7));
            if (!line.extruding(self) || line.dist_XY(self) <= 0.01)
                return;
            const Vec3d start(self.x(), self.y(), self.z());
            const Vec3d end(line.new_X(self), line.new_Y(self), line.new_Z(self));
            if (support_type == "Non-planar transition" ||
                support_type == "Non-planar top surface" ||
                comment == "non-planar perimeter" ||
                comment == "surface-following feature perimeter" ||
                comment == "non-planar top surface") {
                // A deliberately classified overhang perimeter is printable
                // by cantilever/bridge policy and need not have a bead directly
                // below every midpoint. The regression targets ordinary
                // surface courses that incorrectly float while claiming to be
                // supported; bridge paths are validated by bridge tests.
                if (comment.find("(bridge)") != std::string::npos) {
                    deposit(
                        Vec3d(self.x(), self.y(), self.z()),
                        Vec3d(line.new_X(self), line.new_Y(self), line.new_Z(self)));
                    return;
                }
                // A single midpoint can pass while the ends of a long roof
                // raster hang over missing fillets. Check the entire exposed
                // skin at sub-bead spacing against already deposited material.
                const size_t support_samples = support_type == "Non-planar top surface" ?
                    std::max<size_t>(1, size_t(std::ceil((end - start).norm() / 0.2))) : 1;
                for (size_t sample_idx = 0; sample_idx < support_samples; ++sample_idx) {
                    const Vec3d midpoint = start +
                        (double(sample_idx) + 0.5) / double(support_samples) * (end - start);
                    bool supported = false;
                    double nearest_support_xy = std::numeric_limits<double>::max();
                    double nearest_support_gap = std::numeric_limits<double>::max();
                    double smallest_support_gap = std::numeric_limits<double>::max();
                    const auto bucket = support_grid.find({int(std::floor(midpoint.x())),
                                                           int(std::floor(midpoint.y()))});
                    if (bucket != support_grid.end())
                    for (auto index = bucket->second.rbegin(); index != bucket->second.rend(); ++index) {
                        const DepositedSegment *candidate = &deposited_segments[*index];
                        const Vec2d delta =
                            candidate->end.head<2>() - candidate->start.head<2>();
                        const double denominator = delta.squaredNorm();
                        const double t = denominator <= EPSILON ? 0. : std::clamp(
                            (midpoint.head<2>() - candidate->start.head<2>()).dot(delta) /
                                denominator,
                            0., 1.);
                        const Vec2d projected = candidate->start.head<2>() + t * delta;
                        const double xy_distance =
                            (projected - midpoint.head<2>()).norm();
                        const double support_z = candidate->start.z() +
                            t * (candidate->end.z() - candidate->start.z());
                        const double gap = midpoint.z() - support_z;
                        if (xy_distance < nearest_support_xy) {
                            nearest_support_xy = xy_distance;
                            nearest_support_gap = gap;
                        }
                        if (xy_distance > 0.4)
                            continue;
                        if (gap >= 0.04)
                            smallest_support_gap = std::min(smallest_support_gap, gap);
                        // Both the deposited and tested XYZ coordinates are
                        // rounded to 0.001 mm in G-code. Their separation can
                        // consequently differ by up to 0.001 mm from the
                        // geometric support limit; do not report that rounding
                        // as a missing support course.
                        constexpr double gcode_z_rounding = 0.001;
                        if (gap >= 0.04 && gap <=
                                support_height + 0.06 + gcode_z_rounding) {
                            supported = true;
                            break;
                        }
                    }
                    if (!supported) {
                        ++unsupported_nonplanar_segments;
                        const std::string unsupported_kind =
                            support_type + (comment.empty() ? "" : ":" + comment);
                        ++unsupported_nonplanar_by_comment[unsupported_kind];
                        const std::string sample =
                                "(" + std::to_string(midpoint.x()) + "," +
                                std::to_string(midpoint.y()) + "," +
                                std::to_string(midpoint.z()) + ") " +
                                unsupported_kind +
                                " nearest_local_xy=" + std::to_string(nearest_support_xy) +
                                " gap=" + std::to_string(nearest_support_gap) +
                                " smallest_gap=" + std::to_string(smallest_support_gap);
                        if (unsupported_nonplanar_samples.size() < 8)
                            unsupported_nonplanar_samples.emplace_back(sample);
                        auto &kind_samples =
                            unsupported_nonplanar_samples_by_comment[unsupported_kind];
                        if (kind_samples.size() < 5)
                            kind_samples.emplace_back(sample);
                    }
                }
            }
            deposit(start, end);
        });
    std::string unsupported_summary;
    for (const auto &[comment, count] : unsupported_nonplanar_by_comment)
        unsupported_summary += comment + '=' + std::to_string(count) + ' ';
    CAPTURE(unsupported_summary);
    CAPTURE(unsupported_nonplanar_samples);
    std::string categorized_unsupported_samples;
    for (const auto &[comment, samples] :
         unsupported_nonplanar_samples_by_comment) {
        categorized_unsupported_samples += comment + ": ";
        for (const std::string &sample : samples)
            categorized_unsupported_samples += sample + " | ";
    }
    CAPTURE(categorized_unsupported_samples);
    CHECK(unsupported_nonplanar_segments == 0);

    struct EmittedSegment {
        Vec3d start;
        Vec3d end;
        double middle_z;
        size_t chain;
        std::string type;
        std::string comment;
    };
    std::vector<EmittedSegment> emitted_wall_segments;
    std::vector<EmittedSegment> emitted_top_segments;
    std::vector<EmittedSegment> emitted_conventional_segments;
    size_t transition_segments = 0;
    size_t transition_z_moves = 0;
    std::map<std::string, std::pair<size_t, size_t>> transition_moves_by_layer;
    struct EmittedFeatureChain {
        Vec3d start;
        Vec3d end;
        size_t segments {0};
    };
    std::map<size_t, EmittedFeatureChain> emitted_feature_chains;
    double maximum_transition_gradient = 0.;
    std::string emitted_type;
    std::string emitted_layer;
    size_t emitted_chain = 0;
    std::optional<Vec3d> previous_extrusion_end;
    GCodeReader geometry_reader;
    geometry_reader.parse_buffer(generated_gcode,
        [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
            const std::string comment(line.comment());
            if (comment.rfind("TYPE:", 0) == 0)
                emitted_type = comment.substr(5);
            else if (comment.rfind("Z:", 0) == 0)
                emitted_layer = comment.substr(2);
            if (!line.extruding(self) || line.dist_XY(self) <= 0.01)
                return;
            const Vec3d start(self.x(), self.y(), self.z());
            const Vec3d end(line.new_X(self), line.new_Y(self), line.new_Z(self));
            if (!previous_extrusion_end ||
                (start - *previous_extrusion_end).norm() > 0.01)
                ++emitted_chain;
            previous_extrusion_end = end;
            if (comment.find("surface-following feature perimeter") !=
                    std::string::npos) {
                EmittedFeatureChain &chain =
                    emitted_feature_chains[emitted_chain];
                if (chain.segments == 0)
                    chain.start = start;
                chain.end = end;
                ++chain.segments;
            }
            if (emitted_type == "Non-planar transition") {
                const double dz = std::abs(end.z() - start.z());
                ++transition_segments;
                transition_z_moves += dz > 0.001;
                auto &layer_moves = transition_moves_by_layer[emitted_layer];
                ++layer_moves.first;
                layer_moves.second += dz > 0.001;
                maximum_transition_gradient = std::max(
                    maximum_transition_gradient, dz / line.dist_XY(self));
            }
            // GCodeReader preserves optional whitespace/tool annotations in
            // inline comments. Classify by the semantic tag so a top-surface
            // move emitted under the shared transition TYPE is not also
            // counted as a wall by the collision audit below.
            const bool inline_nonplanar_top =
                comment.find("non-planar top surface") != std::string::npos;
            const bool inline_nonplanar_wall =
                comment.find("non-planar perimeter") != std::string::npos ||
                comment.find("surface-following feature perimeter") !=
                    std::string::npos;
            const bool wall = inline_nonplanar_wall ||
                              (!inline_nonplanar_top &&
                              (emitted_type == "Outer wall" ||
                              emitted_type == "Inner wall" ||
                              emitted_type == "Overhang wall" ||
                              emitted_type == "Brick wall" ||
                              emitted_type == "Interlocking inner wall" ||
                              emitted_type == "Non-planar transition"));
            const double middle_z = 0.5 * (start.z() + end.z());
            if (wall)
                emitted_wall_segments.push_back(
                    {start, end, middle_z, emitted_chain, emitted_type, comment});
            if (inline_nonplanar_top ||
                emitted_type == "Non-planar top surface")
                emitted_top_segments.push_back(
                    {start, end, middle_z, emitted_chain, emitted_type, comment});
            if (!inline_nonplanar_top && !inline_nonplanar_wall &&
                emitted_type != "Non-planar transition" &&
                emitted_type != "Non-planar top surface")
                emitted_conventional_segments.push_back(
                    {start, end, middle_z, emitted_chain, emitted_type, comment});
        });
    REQUIRE(transition_segments > 0);
    CHECK(transition_z_moves > 0);
    // A horizontal foundation is an ordinary planar wall/top course.  Do not
    // relabel a newly generated fixed-Z closed loop as a transition: that was
    // the first tell-tale sign that the non-planar stack had been appended as
    // a post-process shell instead of deforming the slicer's wall graph. Every
    // layer advertised as a transition must contain an extrusion that truly
    // changes Z; otherwise the original planar course must remain authoritative.
    for (const auto &[layer, moves] : transition_moves_by_layer) {
        CAPTURE(layer, moves.first, moves.second);
        CHECK(moves.second > 0);
    }
    REQUIRE_FALSE(emitted_feature_chains.empty());
    for (const auto &[chain_index, chain] : emitted_feature_chains) {
        CAPTURE(chain_index, chain.segments, chain.start, chain.end);
        CHECK((chain.end - chain.start).norm() <= 0.05);
    }
    // A transition may traverse a long sloped roof in one move, so validate
    // gradient rather than absolute dZ. It must remain below the configured
    // 45-degree surface limit.
    CHECK(maximum_transition_gradient < 1.);

    // Select a stable band below the highest emitted wall rather than assuming
    // an absolute G-code Z origin. Only the hollow chimney exists there.
    REQUIRE_FALSE(emitted_wall_segments.empty());
    const double highest_wall_z = std::max_element(
        emitted_wall_segments.begin(), emitted_wall_segments.end(),
        [](const EmittedSegment &lhs, const EmittedSegment &rhs) {
            return lhs.middle_z < rhs.middle_z;
        })->middle_z;
    std::vector<EmittedSegment> chimney_wall_segments;
    std::copy_if(emitted_wall_segments.begin(), emitted_wall_segments.end(),
        std::back_inserter(chimney_wall_segments),
        [highest_wall_z](const EmittedSegment &segment) {
            return segment.middle_z > highest_wall_z - 5. &&
                   segment.middle_z < highest_wall_z - 2.5;
        });
    CAPTURE(highest_wall_z);
    REQUIRE_FALSE(chimney_wall_segments.empty());
    Vec2d minimum_xy = chimney_wall_segments.front().start.head<2>();
    Vec2d maximum_xy = minimum_xy;
    for (const EmittedSegment &segment : chimney_wall_segments) {
        minimum_xy = minimum_xy.cwiseMin(segment.start.head<2>());
        minimum_xy = minimum_xy.cwiseMin(segment.end.head<2>());
        maximum_xy = maximum_xy.cwiseMax(segment.start.head<2>());
        maximum_xy = maximum_xy.cwiseMax(segment.end.head<2>());
    }
    const Vec2d chimney_center = 0.5 * (minimum_xy + maximum_xy);
    double bore_wall_length = 0.;
    double outside_wall_length = 0.;
    for (const EmittedSegment &segment : chimney_wall_segments) {
        const Vec2d midpoint =
            0.5 * (segment.start.head<2>() + segment.end.head<2>());
        const double length =
            (segment.end.head<2>() - segment.start.head<2>()).norm();
        if ((midpoint - chimney_center).norm() < 3.2)
            bore_wall_length += length;
        else
            outside_wall_length += length;
    }
    CAPTURE(minimum_xy, maximum_xy, bore_wall_length, outside_wall_length);
    CHECK((maximum_xy.x() - minimum_xy.x()) > 8.);
    CHECK((maximum_xy.y() - minimum_xy.y()) > 8.);
    CHECK(bore_wall_length > 10.);
    CHECK(outside_wall_length > 30.);

    // A top raster may end on the innermost perimeter, but it must never pass
    // through a retained wall and continue on the other side at the same Z.
    // The real Benchy failure presented exactly this way: long roof rows
    // crossed a rectangular retained inner wall, creating duplicate material
    // and a nozzle collision in the preview.
    size_t wall_top_crossings = 0;
    std::vector<std::string> wall_top_crossing_samples;
    std::map<int, std::vector<size_t>> top_segments_by_x;
    for (size_t index = 0; index < emitted_top_segments.size(); ++index) {
        const EmittedSegment &top = emitted_top_segments[index];
        const double minimum_x = std::min(top.start.x(), top.end.x());
        const double maximum_x = std::max(top.start.x(), top.end.x());
        for (int bucket = int(std::floor(minimum_x / 2.));
             bucket <= int(std::floor(maximum_x / 2.)); ++bucket)
            top_segments_by_x[bucket].push_back(index);
    }
    for (const EmittedSegment &wall : emitted_wall_segments) {
        const Vec2d wall_start = wall.start.head<2>();
        const Vec2d wall_delta = wall.end.head<2>() - wall_start;
        std::set<size_t> candidate_indices;
        const double wall_minimum_x = std::min(wall.start.x(), wall.end.x());
        const double wall_maximum_x = std::max(wall.start.x(), wall.end.x());
        for (int bucket = int(std::floor(wall_minimum_x / 2.));
             bucket <= int(std::floor(wall_maximum_x / 2.)); ++bucket) {
            const auto found = top_segments_by_x.find(bucket);
            if (found != top_segments_by_x.end())
                candidate_indices.insert(found->second.begin(),
                                         found->second.end());
        }
        for (const size_t top_index : candidate_indices) {
            const EmittedSegment &top = emitted_top_segments[top_index];
            const Vec2d top_start = top.start.head<2>();
            const Vec2d top_delta = top.end.head<2>() - top_start;
            const Vec2d wall_min =
                wall.start.head<2>().cwiseMin(wall.end.head<2>());
            const Vec2d wall_max =
                wall.start.head<2>().cwiseMax(wall.end.head<2>());
            const Vec2d top_min =
                top.start.head<2>().cwiseMin(top.end.head<2>());
            const Vec2d top_max =
                top.start.head<2>().cwiseMax(top.end.head<2>());
            if (wall_max.x() < top_min.x() || top_max.x() < wall_min.x() ||
                wall_max.y() < top_min.y() || top_max.y() < wall_min.y() ||
                std::max(wall.start.z(), wall.end.z()) <
                    std::min(top.start.z(), top.end.z()) - 0.05 ||
                std::max(top.start.z(), top.end.z()) <
                    std::min(wall.start.z(), wall.end.z()) - 0.05)
                continue;
            const double denominator =
                wall_delta.x() * top_delta.y() -
                wall_delta.y() * top_delta.x();
            if (std::abs(denominator) <= EPSILON)
                continue;
            const Vec2d offset = top_start - wall_start;
            const double wall_t =
                (offset.x() * top_delta.y() -
                 offset.y() * top_delta.x()) / denominator;
            const double top_t =
                (offset.x() * wall_delta.y() -
                 offset.y() * wall_delta.x()) / denominator;
            // Endpoint contact is the intended wall-to-skin bond. Only a
            // proper interior crossing is an overlap.
            if (wall_t <= 0.01 || wall_t >= 0.99 ||
                top_t <= 0.01 || top_t >= 0.99)
                continue;
            const double wall_z = wall.start.z() +
                wall_t * (wall.end.z() - wall.start.z());
            const double top_z = top.start.z() +
                top_t * (top.end.z() - top.start.z());
            if (std::abs(wall_z - top_z) < 0.05) {
                ++wall_top_crossings;
                if (wall_top_crossing_samples.size() < 8)
                    wall_top_crossing_samples.emplace_back(
                        "wall=(" + std::to_string(wall.start.x()) + "," +
                        std::to_string(wall.start.y()) + " -> " +
                        std::to_string(wall.end.x()) + "," +
                        std::to_string(wall.end.y()) + ",z=" +
                        std::to_string(wall_z) + ",chain=" +
                        std::to_string(wall.chain) + "," + wall.type + "," +
                        wall.comment +
                        ") top=(" + std::to_string(top.start.x()) + "," +
                        std::to_string(top.start.y()) + " -> " +
                        std::to_string(top.end.x()) + "," +
                        std::to_string(top.end.y()) + ",z=" +
                        std::to_string(top_z) + ")");
            }
        }
    }
    CAPTURE(wall_top_crossing_samples);
    CHECK(wall_top_crossings == 0);

    // Successive roof/cabin wall courses may have slightly different XY
    // outlines. They may cross geometrically only when their physical Z is
    // separated; emitting both centerlines at the same Z deposits duplicate
    // material and makes the nozzle traverse the preceding course. This
    // catches intersections inside sparse Arachne segments, not just at the
    // source vertices used by the transition constraint.
    size_t wall_wall_same_z_crossings = 0;
    std::vector<std::string> wall_wall_crossing_samples;
    struct EmittedSegmentBounds {
        size_t index;
        Vec2d minimum;
        Vec2d maximum;
        double minimum_z;
        double maximum_z;
    };
    std::vector<EmittedSegmentBounds> wall_segment_bounds;
    wall_segment_bounds.reserve(emitted_wall_segments.size());
    for (size_t index = 0; index < emitted_wall_segments.size(); ++index) {
        const EmittedSegment &segment = emitted_wall_segments[index];
        wall_segment_bounds.push_back({
            index,
            segment.start.head<2>().cwiseMin(segment.end.head<2>()),
            segment.start.head<2>().cwiseMax(segment.end.head<2>()),
            std::min(segment.start.z(), segment.end.z()),
            std::max(segment.start.z(), segment.end.z())});
    }
    std::sort(wall_segment_bounds.begin(), wall_segment_bounds.end(),
        [](const EmittedSegmentBounds &left,
           const EmittedSegmentBounds &right) {
            return left.minimum.x() < right.minimum.x();
        });
    for (size_t left = 0; left < wall_segment_bounds.size(); ++left) {
        const EmittedSegmentBounds &first_bounds = wall_segment_bounds[left];
        const EmittedSegment &first =
            emitted_wall_segments[first_bounds.index];
        const Vec2d first_start = first.start.head<2>();
        const Vec2d first_delta = first.end.head<2>() - first_start;
        for (size_t right = left + 1;
             right < wall_segment_bounds.size(); ++right) {
            const EmittedSegmentBounds &second_bounds =
                wall_segment_bounds[right];
            if (second_bounds.minimum.x() > first_bounds.maximum.x())
                break;
            if (second_bounds.maximum.y() < first_bounds.minimum.y() ||
                second_bounds.minimum.y() > first_bounds.maximum.y() ||
                first_bounds.minimum_z > second_bounds.maximum_z + 0.05 ||
                second_bounds.minimum_z > first_bounds.maximum_z + 0.05)
                continue;
            const EmittedSegment &second =
                emitted_wall_segments[second_bounds.index];
            const Vec2d second_start = second.start.head<2>();
            const Vec2d second_delta = second.end.head<2>() - second_start;
            const double denominator =
                first_delta.x() * second_delta.y() -
                first_delta.y() * second_delta.x();
            const double first_length = first_delta.norm();
            const double second_length = second_delta.norm();
            if (first_length <= EPSILON || second_length <= EPSILON)
                continue;
            double first_z = 0.;
            double second_z = 0.;
            bool collision = false;
            if (std::abs(denominator) <=
                    1e-4 * first_length * second_length) {
                const Vec2d offset = second_start - first_start;
                const double offset_cross =
                    first_delta.x() * offset.y() -
                    first_delta.y() * offset.x();
                if (std::abs(offset_cross) > 0.02 * first_length)
                    continue;
                const double second_start_on_first =
                    offset.dot(first_delta) / first_delta.squaredNorm();
                const double second_end_on_first =
                    (second.end.head<2>() - first_start).dot(first_delta) /
                    first_delta.squaredNorm();
                const double overlap_start = std::max(
                    0.01, std::min(second_start_on_first, second_end_on_first));
                const double overlap_end = std::min(
                    0.99, std::max(second_start_on_first, second_end_on_first));
                if ((overlap_end - overlap_start) * first_length <= 0.05)
                    continue;
                const double first_t = 0.5 * (overlap_start + overlap_end);
                const Vec2d overlap_middle = first_start + first_t * first_delta;
                const double second_t =
                    (overlap_middle - second_start).dot(second_delta) /
                    second_delta.squaredNorm();
                if (second_t <= 0.01 || second_t >= 0.99)
                    continue;
                first_z = first.start.z() +
                    first_t * (first.end.z() - first.start.z());
                second_z = second.start.z() +
                    second_t * (second.end.z() - second.start.z());
                collision = std::abs(first_z - second_z) < 0.05;
            } else {
                const Vec2d offset = second_start - first_start;
                const double first_t =
                    (offset.x() * second_delta.y() -
                     offset.y() * second_delta.x()) / denominator;
                const double second_t =
                    (offset.x() * first_delta.y() -
                     offset.y() * first_delta.x()) / denominator;
                if (first_t <= 0.01 || first_t >= 0.99 ||
                    second_t <= 0.01 || second_t >= 0.99)
                    continue;
                first_z = first.start.z() +
                    first_t * (first.end.z() - first.start.z());
                second_z = second.start.z() +
                    second_t * (second.end.z() - second.start.z());
                collision = std::abs(first_z - second_z) < 0.05;
            }
            wall_wall_same_z_crossings += collision;
            if (collision &&
                wall_wall_crossing_samples.size() < 8)
                wall_wall_crossing_samples.emplace_back(
                    "(" + std::to_string(first.start.x()) + "," +
                    std::to_string(first.start.y()) + "," +
                    std::to_string(first.end.x()) + "," +
                    std::to_string(first.end.y()) + "," +
                    std::to_string(first_z) + ",chain=" +
                    std::to_string(first.chain) + "," + first.type + "," +
                    first.comment + ") x (" +
                    std::to_string(second.start.x()) + "," +
                    std::to_string(second.start.y()) + "," +
                    std::to_string(second.end.x()) + "," +
                    std::to_string(second.end.y()) + "," +
                    std::to_string(second_z) + ",chain=" +
                    std::to_string(second.chain) + "," + second.type + "," +
                    second.comment + ")");
        }
    }
    CAPTURE(wall_wall_crossing_samples);
    const auto gcode_context = [&generated_gcode](const std::string &needle) {
        const size_t position = generated_gcode.find(needle);
        if (position == std::string::npos)
            return std::string{};
        const size_t begin = position > 500 ? position - 500 : 0;
        return generated_gcode.substr(begin, 1000);
    };
    CHECK(wall_wall_same_z_crossings == 0);

    // Conventional bridge/infill centerlines must also be removed where the
    // draped skin replaces them. A retained bridge crossing the first roof
    // raster at the same physical Z is a real nozzle collision even though it
    // is not classified as a wall in preview.
    size_t conventional_top_crossings = 0;
    for (const EmittedSegment &conventional : emitted_conventional_segments) {
        const Vec2d conventional_start = conventional.start.head<2>();
        const Vec2d conventional_delta =
            conventional.end.head<2>() - conventional_start;
        for (const EmittedSegment &top : emitted_top_segments) {
            const Vec2d top_start = top.start.head<2>();
            const Vec2d top_delta = top.end.head<2>() - top_start;
            // The exact intersection test below is intentionally strict, but
            // almost every Benchy segment pair is spatially disjoint. Reject
            // those pairs before doing the line solve so this regression test
            // remains practical as non-planar rasters gain resolution.
            if (std::max(conventional.start.x(), conventional.end.x()) <=
                    std::min(top.start.x(), top.end.x()) ||
                std::max(top.start.x(), top.end.x()) <=
                    std::min(conventional.start.x(), conventional.end.x()) ||
                std::max(conventional.start.y(), conventional.end.y()) <=
                    std::min(top.start.y(), top.end.y()) ||
                std::max(top.start.y(), top.end.y()) <=
                    std::min(conventional.start.y(), conventional.end.y()))
                continue;
            const double denominator =
                conventional_delta.x() * top_delta.y() -
                conventional_delta.y() * top_delta.x();
            if (std::abs(denominator) <= EPSILON)
                continue;
            const Vec2d offset = top_start - conventional_start;
            const double conventional_t =
                (offset.x() * top_delta.y() -
                 offset.y() * top_delta.x()) / denominator;
            const double top_t =
                (offset.x() * conventional_delta.y() -
                 offset.y() * conventional_delta.x()) / denominator;
            if (conventional_t <= 0.01 || conventional_t >= 0.99 ||
                top_t <= 0.01 || top_t >= 0.99)
                continue;
            const double conventional_z = conventional.start.z() +
                conventional_t *
                    (conventional.end.z() - conventional.start.z());
            const double top_z = top.start.z() +
                top_t * (top.end.z() - top.start.z());
            conventional_top_crossings +=
                std::abs(conventional_z - top_z) < 0.05;
        }
    }
    CHECK(conventional_top_crossings == 0);

    // Boundary repair may create tiny variable-width tips beside a compact
    // feature. Distinct top-surface chains must not cross at the same Z; that
    // would deposit the same roof volume twice on every transition course.
    size_t top_top_crossings = 0;
    for (size_t left = 0; left < emitted_top_segments.size(); ++left) {
        const EmittedSegment &first = emitted_top_segments[left];
        const Vec2d first_start = first.start.head<2>();
        const Vec2d first_delta = first.end.head<2>() - first_start;
        for (size_t right = left + 1; right < emitted_top_segments.size(); ++right) {
            const EmittedSegment &second = emitted_top_segments[right];
            const Vec2d second_start = second.start.head<2>();
            const Vec2d second_delta = second.end.head<2>() - second_start;
            const double denominator = first_delta.x() * second_delta.y() -
                                       first_delta.y() * second_delta.x();
            if (std::abs(denominator) <= EPSILON)
                continue;
            const Vec2d offset = second_start - first_start;
            const double first_t =
                (offset.x() * second_delta.y() -
                 offset.y() * second_delta.x()) / denominator;
            const double second_t =
                (offset.x() * first_delta.y() -
                 offset.y() * first_delta.x()) / denominator;
            if (first_t <= 0.01 || first_t >= 0.99 ||
                second_t <= 0.01 || second_t >= 0.99)
                continue;
            const double first_z = first.start.z() +
                first_t * (first.end.z() - first.start.z());
            const double second_z = second.start.z() +
                second_t * (second.end.z() - second.start.z());
            top_top_crossings += std::abs(first_z - second_z) < 0.05;
        }
    }
    CHECK(top_top_crossings == 0);

    // Dependency-aware feature deferral is atomic at the wall-course level.
    // Each transformed chimney course must retain the configured three-wall
    // topology, including inset zero. Accepting a course after projecting only
    // one child path is what made the outer wall disappear at the roof base.
    struct FeatureCourseWalls {
        std::set<unsigned int> insets;
        bool has_external {false};
        bool has_detached_open_fragment {false};
    };
    std::map<size_t, FeatureCourseWalls> feature_course_walls;
    const auto check_feature_connections = [](const ExtrusionPaths &paths) {
        for (size_t idx = 1; idx < paths.size(); ++idx) {
            const ExtrusionPath &before = paths[idx - 1];
            const ExtrusionPath &after = paths[idx];
            if (!before.nonplanar_feature_transition || !after.nonplanar_feature_transition ||
                before.nonplanar_feature_course != after.nonplanar_feature_course)
                continue;
            CAPTURE(before.nonplanar_feature_course, before.inset_idx, after.inset_idx);
            CHECK((before.last_point3() - after.first_point3()).cast<double>().norm() <= scale_(0.005));
        }
    };
    const auto collect_feature_courses =
        [&feature_course_walls, &check_feature_connections](auto &&self,
                                const ExtrusionEntity &entity,
                                bool connected_parent) -> void {
            const auto collect_path = [&feature_course_walls](
                                          const ExtrusionPath &path,
                                          bool path_has_connected_parent) {
                if (!path.nonplanar_feature_transition ||
                    !is_perimeter(path.role()))
                    return;
                FeatureCourseWalls &course =
                    feature_course_walls[path.nonplanar_feature_course];
                course.insets.insert(path.inset_idx);
                course.has_external |= path.role() == erExternalPerimeter;
                // Variable-width Arachne rings contain several path
                // fragments. Feature deferral must retain their parent loop
                // or multipath; appending the open children independently
                // lets the sorter insert travels/retracts through the middle
                // of one configured chimney wall.
                course.has_detached_open_fragment |=
                    !path_has_connected_parent &&
                    path.polyline.points.size() >= 2 &&
                    path.polyline.points.front().to_point().distance_to(
                        path.polyline.points.back().to_point()) > scale_(0.05);
            };
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(&entity))
                collect_path(*path, connected_parent);
            else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity)) {
                check_feature_connections(loop->paths);
                for (const ExtrusionPath &path : loop->paths)
                    collect_path(path, true);
            }
            else if (const auto *multipath =
                         dynamic_cast<const ExtrusionMultiPath *>(&entity)) {
                check_feature_connections(multipath->paths);
                for (const ExtrusionPath &path : multipath->paths)
                    collect_path(path, true);
                const auto feature = std::find_if(
                    multipath->paths.begin(), multipath->paths.end(),
                    [](const ExtrusionPath &path) {
                        return path.nonplanar_feature_transition &&
                               is_perimeter(path.role());
                    });
                if (feature != multipath->paths.end() &&
                    !multipath->paths.empty() &&
                    multipath->paths.front().first_point().distance_to(
                        multipath->paths.back().last_point()) > scale_(0.05))
                    feature_course_walls[feature->nonplanar_feature_course]
                        .has_detached_open_fragment = true;
            }
            else if (const auto *collection =
                         dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                for (const ExtrusionEntity *child : collection->entities)
                    self(self, *child, connected_parent);
        };
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntityCollection *collection :
                    {&region->perimeters, &region->fills})
                    for (const ExtrusionEntity *entity : collection->entities)
                        collect_feature_courses(
                            collect_feature_courses, *entity, false);
    REQUIRE_FALSE(feature_course_walls.empty());
    for (const auto &[course_index, walls] : feature_course_walls) {
        CAPTURE(course_index, walls.insets);
        CHECK(walls.has_external);
        CHECK(walls.insets.count(0) == 1);
        CHECK(walls.insets.count(1) == 1);
        CHECK(walls.insets.count(2) == 1);
        CHECK_FALSE(walls.has_detached_open_fragment);
    }

    // Successive deferred feature courses must retain a printable physical
    // separation everywhere around the wall. Blending every chimney ring
    // independently toward the same roof surface collapsed the low side to
    // roughly 0.03 mm while retaining nominal 0.25 mm wall flow. In preview
    // those rings crossed one another; on a printer the nozzle would drag
    // through the preceding course. Compare corresponding external-wall
    // centerlines in XY and require at least half a nominal layer of Z
    // separation (the transition may intentionally vary local thickness).
    struct FeatureWallSegment {
        Vec3d start;
        Vec3d end;
    };
    std::map<size_t, std::vector<FeatureWallSegment>> feature_outer_courses;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions()) {
                const auto collect = [&](auto &&self,
                                         const ExtrusionEntity &entity) -> void {
                    const auto path = [&](const ExtrusionPath &value) {
                        if (!value.nonplanar_feature_transition ||
                            value.role() != erExternalPerimeter)
                            return;
                        const Points3 &points = value.polyline.points;
                        for (size_t point_idx = 1; point_idx < points.size(); ++point_idx) {
                            const auto absolute = [layer](const Point3 &point) {
                                return Vec3d(unscale_(point.x()), unscale_(point.y()),
                                    layer->print_z + unscale_(point.z()));
                            };
                            feature_outer_courses[value.nonplanar_feature_course].push_back(
                                {absolute(points[point_idx - 1]),
                                 absolute(points[point_idx])});
                        }
                    };
                    if (const auto *value = dynamic_cast<const ExtrusionPath *>(&entity))
                        path(*value);
                    else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(&entity))
                        for (const ExtrusionPath &value : loop->paths)
                            path(value);
                    else if (const auto *multipath =
                                 dynamic_cast<const ExtrusionMultiPath *>(&entity))
                        for (const ExtrusionPath &value : multipath->paths)
                            path(value);
                    else if (const auto *collection =
                                 dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                        for (const ExtrusionEntity *child : collection->entities)
                            self(self, *child);
                };
                for (const ExtrusionEntityCollection *collection :
                     {&region->perimeters, &region->fills})
                    for (const ExtrusionEntity *entity : collection->entities)
                        collect(collect, *entity);
            }
    REQUIRE(feature_outer_courses.size() > 1);
    double minimum_feature_course_separation =
        std::numeric_limits<double>::max();
    for (auto current = std::next(feature_outer_courses.begin());
         current != feature_outer_courses.end(); ++current) {
        const auto previous = std::prev(current);
        for (const FeatureWallSegment &segment : current->second) {
            const Vec3d midpoint = 0.5 * (segment.start + segment.end);
            for (const FeatureWallSegment &support : previous->second) {
                const Vec2d delta = support.end.head<2>() - support.start.head<2>();
                const double denominator = delta.squaredNorm();
                const double t = denominator <= EPSILON ? 0. : std::clamp(
                    (midpoint.head<2>() - support.start.head<2>()).dot(delta) /
                        denominator,
                    0., 1.);
                const Vec2d projected = support.start.head<2>() + t * delta;
                if ((projected - midpoint.head<2>()).norm() > 0.05)
                    continue;
                const double support_z = support.start.z() +
                    t * (support.end.z() - support.start.z());
                minimum_feature_course_separation = std::min(
                    minimum_feature_course_separation, midpoint.z() - support_z);
            }
        }
    }
    CAPTURE(minimum_feature_course_separation);
    CHECK(minimum_feature_course_separation >=
          0.5 * config.opt_float("layer_height"));

    // Once the feature has levelled back to normal layers, every complete
    // chimney layer must still contain all three walls. Brick mode changes an
    // inner wall's Z/order metadata; it may not punch intermittent holes in
    // the annulus or suppress its dimensional outer wall.
    size_t complete_chimney_layers = 0;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers()) {
            if (layer->print_z < 18. || layer->print_z > 20.)
                continue;
            std::set<unsigned int> insets;
            bool has_external = false;
            bool has_brick = false;
            const auto collect = [&](auto &&self,
                                     const ExtrusionEntity &entity) -> void {
                const auto path = [&](const ExtrusionPath &value) {
                    if (!is_perimeter(value.role()))
                        return;
                    insets.insert(value.inset_idx);
                    has_external |= value.role() == erExternalPerimeter;
                    has_brick |= value.staggered_perimeter;
                };
                if (const auto *value =
                        dynamic_cast<const ExtrusionPath *>(&entity))
                    path(*value);
                else if (const auto *loop =
                             dynamic_cast<const ExtrusionLoop *>(&entity))
                    for (const ExtrusionPath &value : loop->paths)
                        path(value);
                else if (const auto *multipath =
                             dynamic_cast<const ExtrusionMultiPath *>(&entity))
                    for (const ExtrusionPath &value : multipath->paths)
                        path(value);
                else if (const auto *collection =
                             dynamic_cast<const ExtrusionEntityCollection *>(&entity))
                    for (const ExtrusionEntity *child : collection->entities)
                        self(self, *child);
            };
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->perimeters.entities)
                    collect(collect, *entity);
            CAPTURE(layer->print_z, insets);
            CHECK(has_external);
            CHECK(insets.count(0) == 1);
            CHECK(insets.count(1) == 1);
            CHECK(insets.count(2) == 1);
            if (perimeter_mode == "brick")
                CHECK(has_brick);
            ++complete_chimney_layers;
        }
    CHECK(complete_chimney_layers >= 6);

    // Compare emitted 3D extrusion segments, not only the in-memory entities.
    // Re-emitting a retained roof wall underneath its non-planar replacement
    // produces an identical segment (possibly reversed) and is unprintable.
    std::map<std::array<long long, 6>, std::string> emitted_segments;
    size_t duplicate_roof_wall_segments = 0;
    std::string feature_type;
    GCodeReader reader;
    reader.parse_buffer(generated_gcode,
        [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
            const std::string comment(line.comment());
            if (comment.rfind("TYPE:", 0) == 0)
                feature_type = comment.substr(5);
            if (!line.extruding(self) || line.dist_XY(self) <= 0.01)
                return;
            const bool is_wall = feature_type == "Outer wall" ||
                                 feature_type == "Inner wall" ||
                                 feature_type == "Overhang wall" ||
                                 feature_type == "Brick wall" ||
                                 feature_type == "Interlocking inner wall" ||
                                 feature_type == "Non-planar transition" ||
                                 feature_type == "Non-planar top surface";
            if (!is_wall)
                return;
            const Vec3d start(self.x(), self.y(), self.z());
            const Vec3d end(line.new_X(self), line.new_Y(self), line.new_Z(self));
            if (std::max(start.z(), end.z()) < 10.5)
                return;
            const auto quantize = [](double value) {
                return std::llround(value * 1000.);
            };
            std::array<long long, 3> a{quantize(start.x()), quantize(start.y()),
                                       quantize(start.z())};
            std::array<long long, 3> b{quantize(end.x()), quantize(end.y()),
                                       quantize(end.z())};
            if (b < a)
                std::swap(a, b);
            const std::array<long long, 6> key{
                a[0], a[1], a[2], b[0], b[1], b[2]};
            const auto [found, inserted] = emitted_segments.try_emplace(key, feature_type);
            if (!inserted && found->second != feature_type) {
                const bool previous_nonplanar =
                    found->second.rfind("Non-planar", 0) == 0;
                const bool current_nonplanar =
                    feature_type.rfind("Non-planar", 0) == 0;
                duplicate_roof_wall_segments += previous_nonplanar || current_nonplanar;
            }
        });
    CHECK(duplicate_roof_wall_segments == 0);
}

TEST_CASE("Detailed toolhead geometry limits non-planar surface angle", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"sequential_print_gantry_geometry",
          R"({"slices":[{"height":"1","type":"convex","polygons":["-10,-10;10,-10;10,10;-10,10"]}]})"},
         {"zaa_enabled", 0},
         {"layer_height", 0.2}});

    // atan(1 / sqrt(10^2 + 10^2)) is about four degrees, so the requested
    // eight-degree skin cannot clear this physical toolhead definition.
    CHECK(nonplanar_top_paths(print).empty());
    // Rejection is a fallback to the original supported top skin, not a
    // destructive removal of its candidate paths. Otherwise internal solid
    // infill becomes the visible surface wherever a gantry vetoes a patch.
    bool has_planar_top_solid = false;
    for (const PrintObject *object : print.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                    if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                        path != nullptr && !path->nonplanar_surface &&
                        path->role() == erTopSolidInfill)
                        has_planar_top_solid = true;
    CHECK(has_planar_top_solid);
}

TEST_CASE("Only projected top paths receive the Z-contoured preview role",
          "[Fill][ContourZ][Regression]")
{
    const bool enabled = GENERATE(false, true);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"top_surface_z_mode", enabled ? "z_contouring" : "disabled"},
                                   {"zaa_enabled", enabled}, {"layer_height", 0.2}});
    Print print;
    Model model;
    Test::init_print({shallow_top_wedge(8.)}, print, model, config);
    GCodeProcessorResult result;
    const std::string gcode = Test::gcode(print, &result);
    const std::string label = ExtrusionEntity::role_to_string(erZContouredTop);
    CHECK(ExtrusionEntity::string_to_role(label) == erZContouredTop);
    CHECK((gcode.find(";TYPE:" + label) != std::string::npos) == enabled);
    const auto present = [&](ExtrusionRole role) {
        return std::any_of(result.moves.begin(), result.moves.end(), [role](const auto &move) {
            return move.type == EMoveType::Extrude && move.extrusion_role == role;
        });
    };
    CHECK(present(erZContouredTop) == enabled);
    CHECK((result.plate_mass.contoured_top_length > 0.) == enabled);
    CHECK(result.plate_mass.curved_top_length == 0.);
    REQUIRE(result.object_masses.size() == 1);
    CHECK_THAT(result.object_masses.front().contoured_top_length,
               Catch::Matchers::WithinAbs(result.plate_mass.contoured_top_length, 1e-5));
    CHECK_FALSE(present(erNonplanarSurface));
    CHECK(present(erExternalPerimeter));
    if (!enabled) CHECK(present(erTopSolidInfill));
}

TEST_CASE("Z contouring processes eight translated and rotated instances",
          "[Fill][ContourZ][Instances][Regression]")
{
    const bool rotate_copies = GENERATE(false, true);
    DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"top_surface_z_mode", "z_contouring"},
                                   {"zaa_enabled", true}, {"layer_height", 0.2}});
    Model model;
    Print print;
    Test::init_print({shallow_top_wedge(8.)}, print, model, config);
    ModelObject *object = model.objects.front();
    const ModelInstance &source = *object->instances.front();
    for (size_t i = 1; i < 8; ++i) {
        ModelInstance *instance = object->add_instance(source);
        instance->set_offset(source.get_offset() + Vec3d(40. * (i % 4), 40. * (i / 4), 0.));
        if (rotate_copies && i % 2)
            instance->set_rotation(Vec3d(0., 0., M_PI / 2.));
    }
    object->invalidate_bounding_box();
    print.apply(model, config);
    REQUIRE_NOTHROW(print.process());
    size_t instances = 0;
    for (const PrintObject *printed : print.objects()) {
        instances += printed->instances().size();
        size_t contoured_paths = 0;
        for (const Layer *layer : printed->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntityCollection *collection : {&region->perimeters, &region->fills})
                    for (const ExtrusionEntity *entity : collection->flatten().entities)
                        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity))
                            contoured_paths += path->z_contoured;
        CHECK(contoured_paths > 0);
    }
    CHECK(instances == 8);
    CHECK(print.objects().size() == (rotate_copies ? 2 : 1));
}

TEST_CASE("Hybrid top surfaces Z contour only paths rejected by non-planar clearance",
          "[Fill][NonplanarSurface][ContourZ][Regression]")
{
    Print rejected;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, rejected,
        {{"top_surface_z_mode", "nonplanar_with_z_contouring_fallback"},
         {"nonplanar_top_surface", true}, {"zaa_enabled", true},
         {"nonplanar_top_surface_max_angle", 45},
         {"sequential_print_gantry_geometry",
          R"({"slices":[{"height":"1","type":"convex","polygons":["-10,-10;10,-10;10,10;-10,10"]}]})"},
         {"layer_height", 0.2}});

    CHECK(nonplanar_top_paths(rejected).empty());
    size_t fallback_paths = 0;
    for (const PrintObject *object : rejected.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                    if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity);
                        path != nullptr && !path->nonplanar_surface &&
                        path->role() == erTopSolidInfill && path->z_contoured)
                        ++fallback_paths;
    CHECK(fallback_paths > 0);

    Print accepted;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, accepted,
        {{"top_surface_z_mode", "nonplanar_with_z_contouring_fallback"},
         {"nonplanar_top_surface", true}, {"zaa_enabled", true},
         {"nonplanar_top_surface_max_angle", 45},
         {"wall_loops", 3}, {"layer_height", 0.2}});
    if (check_rejected_nonplanar_fallback(accepted))
        return;
    CHECK_FALSE(nonplanar_top_paths(accepted).empty());
    CHECK_FALSE(has_planar_path_inside_nonplanar_top_coverage(accepted));

    size_t accepted_fallback_paths = 0;
    size_t planar_replacement_remainders = 0;
    for (const PrintObject *object : accepted.objects())
        for (const Layer *layer : object->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntityCollection *collection :
                     {&region->fills, &region->perimeters})
                    for (const ExtrusionEntity *entity : collection->flatten().entities)
                        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                            accepted_fallback_paths +=
                                !path->nonplanar_surface && path->z_contoured &&
                                path->role() == erTopSolidInfill;
                            if (path->nonplanar_replacement_remainder) {
                                ++planar_replacement_remainders;
                                CHECK_FALSE(path->z_contoured);
                                if (path->role() == erTopSolidInfill)
                                    CHECK(unscale<double>(path->length()) + EPSILON >=
                                          std::max(0.05, double(path->width)));
                            }
                        }
    // The hybrid pass is a fallback for rejected patches, not a second
    // deformation pass over conventional fragments left by an accepted skin.
    // Contouring those fragments creates isolated variable-Z dashes which
    // remain as floating garbage when the non-planar extrusion is hidden.
    CAPTURE(planar_replacement_remainders);
    CHECK(planar_replacement_remainders > 0);
    CHECK(accepted_fallback_paths == 0);
}

TEST_CASE("Ironing follows eligible non-planar top surfaces", "[Fill][NonplanarSurface]")
{
    Print print;
    Slic3r::Test::init_and_process_print(
        {shallow_top_wedge(8.)}, print,
        {{"top_surface_z_mode", "nonplanar_top_surface"},
         {"nonplanar_top_surface", 1},
         {"nonplanar_top_surface_max_angle", 45},
         {"nonplanar_top_surface_layers", 5},
         {"ironing_type", "top"},
         {"top_surface_pattern", "rectilinear"},
         {"layer_height", 0.2}});

    if (!check_rejected_nonplanar_fallback(print))
        CHECK(has_nonplanar_path_with_role(print, erIroning));
}

static constexpr double rotate_template_first_layer_height = 0.2;

// Slices a 20-layer box whose first layer is first_layer_height thick and the rest 0.2mm.
static void slice_for_rotate_templates(Print &print, double first_layer_height)
{
    Slic3r::Test::init_and_process_print({make_cube(20, 20, 3.8 + first_layer_height)}, print,
                                        {{"layer_height", 0.2},
                                         {"initial_layer_print_height", first_layer_height},
                                         // Read by the B and T counts.
                                         {"bottom_shell_layers", 3},
                                         {"top_shell_layers", 4}});
}

// The expected angles are the parser's current output, so a deliberate change to a template's output must update them.
static void check_rotate_template(const std::string &rotate_template, const std::vector<double> &expected,
                                  double first_layer_height = rotate_template_first_layer_height)
{
    CAPTURE(rotate_template);
    Print print;
    slice_for_rotate_templates(print, first_layer_height);
    const PrintObject &object = *print.objects().front();
    REQUIRE(object.layers().size() == expected.size());
    for (size_t i = 0; i < expected.size(); ++i) {
        // The infill direction does not apply when a template is set.
        const double angle = Geometry::rad2deg(calculate_infill_rotation_angle(&object, object.get_layer(i)->id(), 0., rotate_template));
        CAPTURE(i, angle, expected[i]);
        // Compare around the circle, so 360 matches 0.
        CHECK_THAT(std::remainder(angle - expected[i], 360.), Catch::Matchers::WithinAbs(0., 0.01));
    }
}

// Angles that several templates give the 20 layers of slice_for_rotate_templates().
static const std::vector<double> turn_9_per_layer  = {9, 18, 27, 36, 45, 54, 63, 72, 81, 90, 99, 108, 117, 126, 135, 144, 153, 162, 171, 180};
static const std::vector<double> turn_18_per_layer = {18, 36, 54, 72, 90, 108, 126, 144, 162, 180, 198, 216, 234, 252, 270, 288, 306, 324, 342, 360};
static const std::vector<double> step_45_every_5_layers = {45, 45, 45, 45, 45, 90, 90, 90, 90, 90, 135, 135, 135, 135, 135, 180, 180, 180, 180, 180};
static const std::vector<double> turn_10_per_layer_from_0 = {0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 160, 170, 180, 190};

TEST_CASE("Infill rotation template without operators cycles through its angles", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"0,90", {0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90}},
        {" 0, 90", {0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90}},
        {"0,45,90", {0, 45, 90, 0, 45, 90, 0, 45, 90, 0, 45, 90, 0, 45, 90, 0, 45, 90, 0, 45}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Relative infill rotation template turns by its angle on every layer", "[Fill][RotateTemplate]")
{
    check_rotate_template("+5", {5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80, 85, 90, 95, 100});
}

TEST_CASE("Infill rotation template angle can be a percent of a full turn", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"25%", {90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90}},
        {"+15%", {54, 108, 162, 216, 270, 324, 18, 72, 126, 180, 234, 288, 342, 36, 90, 144, 198, 252, 306, 0}},
        {"+25%/10", turn_9_per_layer},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Relative infill rotation template range spreads the turn over its layers", "[Fill][RotateTemplate]")
{
    check_rotate_template("+90/10", turn_9_per_layer);
}

TEST_CASE("Absolute infill rotation template range holds its angle for the range", "[Fill][RotateTemplate]")
{
    check_rotate_template("0, 90/10", {0, 90, 90, 90, 90, 90, 90, 90, 90, 90, 90, 0, 90, 90, 90, 90, 90, 90, 90, 90});
}

TEST_CASE("Infill rotation template step joint holds the end angle of each range", "[Fill][RotateTemplate]")
{
    check_rotate_template("+45#5", step_45_every_5_layers);
}

TEST_CASE("Infill rotation template middle joint holds half the turn for the range", "[Fill][RotateTemplate]")
{
    check_rotate_template("+90|5",
                          {45, 45, 45, 45, 45, 135, 135, 135, 135, 135, 225, 225, 225, 225, 225, 315, 315, 315, 315, 315});
}

TEST_CASE("Infill rotation template curve joints shape the turn over the range", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"+90N10", {0.58, 4.38, 13.38, 27.58, 45, 62.42, 76.62, 85.62, 89.42, 90,
                    90.58, 94.38, 103.38, 117.58, 135, 152.42, 166.62, 175.62, 179.42, 180}},
        {"+90n10", {4.79, 11.19, 20.19, 31.79, 45, 58.21, 69.81, 78.81, 85.21, 90,
                    94.79, 101.19, 110.19, 121.79, 135, 148.21, 159.81, 168.81, 175.21, 180}},
        {"+90Z10", {17.42, 31.62, 40.62, 44.42, 45, 45.58, 49.38, 58.38, 72.58, 90,
                    107.42, 121.62, 130.62, 134.42, 135, 135.58, 139.38, 148.38, 162.58, 180}},
        {"+90z10", {13.21, 24.81, 33.81, 40.21, 45, 49.79, 56.19, 65.19, 76.79, 90,
                    103.21, 114.81, 123.81, 130.21, 135, 139.79, 146.19, 155.19, 166.79, 180}},
        {"+90$10", {18.43, 26.57, 33.21, 39.23, 45, 50.77, 56.79, 63.43, 71.57, 90,
                    108.43, 116.57, 123.21, 129.23, 135, 140.77, 146.79, 153.43, 161.57, 180}},
        {"+90L10", {14.08, 27.81, 40.86, 52.9, 63.64, 72.81, 80.19, 85.6, 88.89, 90,
                    104.08, 117.81, 130.86, 142.9, 153.64, 162.81, 170.19, 175.6, 178.89, 180}},
        {"+90l10", {1.11, 4.4, 9.81, 17.19, 26.36, 37.1, 49.14, 62.19, 75.92, 90,
                    91.11, 94.4, 99.81, 107.19, 116.36, 127.1, 139.14, 152.19, 165.92, 180}},
        {"+90U10", {17.1, 32.4, 45.9, 57.6, 67.5, 75.6, 81.9, 86.4, 89.1, 90,
                    107.1, 122.4, 135.9, 147.6, 157.5, 165.6, 171.9, 176.4, 179.1, 180}},
        {"+90u10", {72.9, 57.6, 44.1, 32.4, 22.5, 14.4, 8.1, 3.6, 0.9, 0,
                    162.9, 147.6, 134.1, 122.4, 112.5, 104.4, 98.1, 93.6, 90.9, 90}},
        {"+90Q10", {24.39, 43.92, 59.13, 70.56, 78.75, 84.24, 87.57, 89.28, 89.91, 90,
                    114.39, 133.92, 149.13, 160.56, 168.75, 174.24, 177.57, 179.28, 179.91, 180}},
        {"+90q10", {65.61, 46.08, 30.87, 19.44, 11.25, 5.76, 2.43, 0.72, 0.09, 0,
                    155.61, 136.08, 120.87, 109.44, 101.25, 95.76, 92.43, 90.72, 90.09, 90}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template random joints vary the angle within their bounds", "[Fill][RotateTemplate]")
{
    Print print;
    slice_for_rotate_templates(print, rotate_template_first_layer_height);
    const PrintObject &object = *print.objects().front();
    REQUIRE(object.layers().size() == turn_9_per_layer.size());
    // Like "+90/10", both turn 90 degrees over every 10 layers, but they draw each angle at random, from a generator
    // seeded with the layer index.
    size_t anywhere_off_the_line = 0;
    size_t near_line_off_the_line = 0;
    for (size_t i = 0; i < turn_9_per_layer.size(); ++i) {
        const double range_start = 90. * double(i / 10);
        const double linear      = turn_9_per_layer[i];
        const double anywhere    = Geometry::rad2deg(calculate_infill_rotation_angle(&object, object.get_layer(i)->id(), 0., "+90~10"));
        const double near_line   = Geometry::rad2deg(calculate_infill_rotation_angle(&object, object.get_layer(i)->id(), 0., "+90^10"));
        CAPTURE(i, range_start, linear, anywhere, near_line);
        // ~ picks any angle of the range.
        CHECK(anywhere >= range_start - 0.01);
        CHECK(anywhere <= range_start + 90.01);
        // ^ stays within half the range of the linear turn.
        CHECK(std::abs(near_line - linear) <= 45.01);
        anywhere_off_the_line += std::abs(anywhere - linear) > 0.01;
        near_line_off_the_line += std::abs(near_line - linear) > 0.01;
    }
    CHECK(anywhere_off_the_line > 0);
    CHECK(near_line_off_the_line > 0);
}

TEST_CASE("Infill rotation template minus before the count flips the joint", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"+90/-10", {81, 72, 63, 54, 45, 36, 27, 18, 9, 0, 171, 162, 153, 144, 135, 126, 117, 108, 99, 90}},
        {"+90L-10", {88.89, 85.6, 80.19, 72.81, 63.64, 52.9, 40.86, 27.81, 14.08, 0,
                     178.89, 175.6, 170.19, 162.81, 153.64, 142.9, 130.86, 117.81, 104.08, 90}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template range can be a height in mm, cm, m, feet, inches or percent", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        // 1mm is 5 layers.
        {"+90/1mm", turn_18_per_layer},
        // 0.2cm, 0.002m and 50% of the 4mm object are each 10 layers.
        {"+90/0.2cm", turn_9_per_layer},
        {"+90/0.002m", turn_9_per_layer},
        {"+90/50%", turn_9_per_layer},
        // 0.01' is 3.048mm and 0.1" is 2.54mm, which do not end on a layer. The layer that crosses the end
        // of a range stops at 90, and the next range starts at the exact height.
        {"+90/0.01'", {5.91, 11.81, 17.72, 23.62, 29.53, 35.43, 41.34, 47.24, 53.15, 59.06,
                       64.96, 70.87, 76.77, 82.68, 88.58, 90, 100.39, 106.30, 112.20, 118.11}},
        {"+90/0.1\"", {7.09, 14.17, 21.26, 28.35, 35.43, 42.52, 49.61, 56.69, 63.78, 70.87,
                       77.95, 85.04, 90, 99.21, 106.30, 113.39, 120.47, 127.56, 134.65, 141.73}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template layer height unit counts layer_height under a thicker first layer", "[Fill][RotateTemplate]")
{
    const auto [first_layer_height, expected] = GENERATE(table<double, std::vector<double>>({
        // 5 layers of 0.2mm.
        {0.2, turn_18_per_layer},
        // With a 0.4mm first layer, the first range is still 5 x 0.2mm = 1mm, so the first layer turns twice as far.
        {0.4, {36, 54, 72, 90, 108, 126, 144, 162, 180, 198, 216, 234, 252, 270, 288, 306, 324, 342, 360, 378}},
    }));
    CAPTURE(first_layer_height);
    check_rotate_template("+90/5#", expected, first_layer_height);
}

TEST_CASE("Infill rotation template B and T counts take the bottom and top shell layers", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        // The absolute 0 after each range marks its end, after 3 layers for B and 4 for T.
        {"+10B, 0", {10, 20, 30, 0, 10, 20, 30, 0, 10, 20, 30, 0, 10, 20, 30, 0, 10, 20, 30, 0}},
        {"+10T, 0", {10, 20, 30, 40, 0, 10, 20, 30, 40, 0, 10, 20, 30, 40, 0, 10, 20, 30, 40, 0}},
        // On their own, B and T hold the angle for that many layers, on every pass through the template.
        {"B, +30", {0, 0, 0, 30, 30, 30, 30, 60, 60, 60, 60, 90, 90, 90, 90, 120, 120, 120, 120, 150}},
        {"T, +30", {0, 0, 0, 0, 30, 30, 30, 30, 30, 60, 60, 60, 60, 60, 90, 90, 90, 90, 90, 120}},
        // With ! they hold it only on the first pass.
        {"B!, +30", {0, 0, 0, 30, 60, 90, 120, 150, 180, 210, 240, 270, 300, 330, 360, 390, 420, 450, 480, 510}},
        {"T!, +30", {0, 0, 0, 0, 30, 60, 90, 120, 150, 180, 210, 240, 270, 300, 330, 360, 390, 420, 450, 480}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template range that would end above the object keeps its step in the layers left", "[Fill][RotateTemplate]")
{
    // Turns 30 degrees over every 3 layers, and 10 degrees per layer over the 2 layers left at the top.
    check_rotate_template("+10B", {10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 160, 170, 180, 190, 200});
}

TEST_CASE("Infill rotation template star count repeats an instruction", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"+10*3, 0", {10, 10, 10, 0, 10, 10, 10, 0, 10, 10, 10, 0, 10, 10, 10, 0, 10, 10, 10, 0}},
        {"+30*2, -60", {30, 30, 330, 0, 0, 300, 330, 330, 270, 300, 300, 240, 270, 270, 210, 240, 240, 180, 210, 210}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template bare star sets the start angle without using a layer", "[Fill][RotateTemplate]")
{
    // Starts at 5 degrees, then turns 20 degrees over the whole object.
    check_rotate_template("5*, +20/100%", {6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25});
}

TEST_CASE("Infill rotation template exclamation mark runs an instruction once", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"0!,+10", turn_10_per_layer_from_0},
        {"0!, +10, +20", {0, 10, 30, 40, 60, 70, 90, 100, 120, 130, 150, 160, 180, 190, 210, 220, 240, 250, 270, 280}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template sets an absolute angle", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"_45", std::vector<double>(20, -45.)},
        {"A_45", std::vector<double>(20, -45.)},
        {"A.5", std::vector<double>(20, 0.5)},
        // The zero before X is an angle, not the start of a hexadecimal number.
        {"0X5,90X_5", {0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90, 0, 90}},
        {"_45!, +10", {-45, -35, -25, -15, -5, 5, 15, 25, 35, 45, 55, 65, 75, 85, 95, 105, 115, 125, 135, 145}},
    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template fraction is a share of a half turn or of a full turn with a percent", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"A1:2", std::vector<double>(20, 90.)},
        {"1:2", std::vector<double>(20, 90.)},
        {"1:2%", std::vector<double>(20, 180.)},
        {"A1:8%", std::vector<double>(20, 45.)},
        {"+1:1", {180, 360, 540, 720, 900, 1080, 1260, 1440, 1620, 1800, 1980, 2160, 2340, 2520, 2700, 2880, 3060, 3240, 3420, 3600}},
        {"+1:2", {90, 180, 270, 360, 450, 540, 630, 720, 810, 900, 990, 1080, 1170, 1260, 1350, 1440, 1530, 1620, 1710, 1800}},
        {"+1:5%", {72, 144, 216, 288, 360, 432, 504, 576, 648, 720, 792, 864, 936, 1008, 1080, 1152, 1224, 1296, 1368, 1440}},
        {"_3:5%", std::vector<double>(20, -216.)},
        {"+:2", {90, 180, 270, 360, 450, 540, 630, 720, 810, 900, 990, 1080, 1170, 1260, 1350, 1440, 1530, 1620, 1710, 1800}},    }));
    check_rotate_template(rotate_template, expected);
}

TEST_CASE("Infill rotation template M, C, O and o joints shape the turn over the range", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        // // \ turns the angle like /, it only rounds the multiline count differently.
        // {"+90\\10", turn_9_per_layer},
        // M holds the middle angle of each range, and | is the same.
        {"+90M5", {45, 45, 45, 45, 45, 135, 135, 135, 135, 135, 225, 225, 225, 225, 225, 315, 315, 315, 315, 315}},
        {"+90|5", {45, 45, 45, 45, 45, 135, 135, 135, 135, 135, 225, 225, 225, 225, 225, 315, 315, 315, 315, 315}},
        // Half of a circle: sqrt(1 - (2x - 1)^2).
        {"+90C10", {54, 72, 82.49, 88.18, 90, 88.18, 82.49, 72, 54, 0,
                    144, 162, 172.49, 178.18, 180, 178.18, 172.49, 162, 144, 90}},
        {"+90C-10", {36, 18, 7.51, 1.82, 0, 1.82, 7.51, 18, 36, 90,
                     126, 108, 97.51, 91.82, 90, 91.82, 97.51, 108, 126, 180}},
        // Vertical cosine wave: (cos(2 pi x) + 1) / 2.
        {"+90O10", {81.40, 58.90, 31.10, 8.60, 0, 8.60, 31.10, 58.90, 81.40, 90,
                    171.40, 148.90, 121.10, 98.60, 90, 98.60, 121.10, 148.90, 171.40, 180}},
        // Vertical sine wave: (sin(2 pi x) + 1) / 2.
        {"+90o10", {71.45, 87.80, 87.80, 71.45, 45, 18.55, 2.20, 2.20, 18.55, 45,
                    161.45, 177.80, 177.80, 161.45, 135, 108.55, 92.20, 92.20, 108.55, 135}},
    }));
    check_rotate_template(rotate_template, expected);
}

// The infill parameters that a template gives the 20 layers of slice_for_rotate_templates(),
// for 15% sparse infill of one 0.45mm line.
// The model is turned by model_angle degrees with its infill aligned to it.
static std::vector<InfillParams> rotate_template_params(const std::string &rotate_template, double model_angle = 0.)
{
    Print print;
    slice_for_rotate_templates(print, rotate_template_first_layer_height);
    const PrintObject &object = *print.objects().front();
    std::vector<InfillParams> params;
    for (const Layer *layer : object.layers())
        params.push_back(calculate_infill_position_rad(&object, layer->id(), Geometry::deg2rad(model_angle), rotate_template, 15., 1, 0.45));
    return params;
}

TEST_CASE("Infill rotation template XY zone places the infill center", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, x, y] = GENERATE(table<std::string, double, double>({
        {"0X10Y_5", 10., -5.},
        {"X10X20", 30., 0.},
        {"0XY3", 3., 3.},
        {"0X_Y3", 3., -3.},
        {"0X1:4", 0.25, 0.},
        {"0X1cm", 10., 0.},
        {"0X1\"", 25.4, 0.},
        // 2 line widths.
        {"0X2&", 0.9, 0.},
        // 10% of the 4mm object.
        {"0X10%", 0.4, 0.},
        // A unit does not end the command, and a value may start with its decimal point.
        {"0X10mmY5", 10., 5.},
        {"0X1mY5", 1000., 5.},
        {"0X.5", 0.5, 0.},
    }));
    CAPTURE(rotate_template);
    for (const InfillParams &params : rotate_template_params(rotate_template)) {
        CHECK_THAT(params.shift.x() * SCALING_FACTOR, Catch::Matchers::WithinAbs(x, 0.001));
        CHECK_THAT(params.shift.y() * SCALING_FACTOR, Catch::Matchers::WithinAbs(y, 0.001));
    }
}

TEST_CASE("Infill rotation template relative XY shift moves the infill center over the range", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, x_per_layer, y_per_layer] = GENERATE(table<std::string, double, double>({
        {"0X+1", 1., 0.},
        {"0Y-2/10", 0., -0.2},
        {"0X+10mm/10", 1., 0.},
    }));
    CAPTURE(rotate_template);
    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        CHECK_THAT(params[i].shift.x() * SCALING_FACTOR, Catch::Matchers::WithinAbs(x_per_layer * double(i + 1), 0.001));
        CHECK_THAT(params[i].shift.y() * SCALING_FACTOR, Catch::Matchers::WithinAbs(y_per_layer * double(i + 1), 0.001));
    }
}

TEST_CASE("Infill rotation template x and y shifts follow the infill direction", "[Fill][RotateTemplate]")
{
    // The direction of the shift in degrees, and its length on every layer.
    const auto [rotate_template, direction, per_layer] = GENERATE(table<std::string, double, double>({
        {"30x+1", 30., 1.},
        {"30y+1", 120., 1.},
        {"30x-1", 210., 1.},
        {"30x+2/10", 30., 0.2},
        {"_30x+1", -30., 1.},
    }));
    CAPTURE(rotate_template);
    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        const double length = per_layer * double(i + 1);
        const double angle  = Geometry::deg2rad(direction);
        CHECK_THAT(params[i].shift.x() * SCALING_FACTOR, Catch::Matchers::WithinAbs(length * std::cos(angle), 0.001));
        CHECK_THAT(params[i].shift.y() * SCALING_FACTOR, Catch::Matchers::WithinAbs(length * std::sin(angle), 0.001));
    }
}

TEST_CASE("Infill rotation template shifts turn with the model when aligned to it", "[Fill][RotateTemplate]")
{
    const std::string rotate_template = GENERATE("0X10Y_5", "0x10y_5", "30x10", "30X2y3", "0X+1", "0y+2/10", "30X5x+1Y-2");
    CAPTURE(rotate_template);
    const double                    turn    = 30.;
    const std::vector<InfillParams> plain   = rotate_template_params(rotate_template);
    const std::vector<InfillParams> aligned = rotate_template_params(rotate_template, turn);
    for (size_t i = 0; i < plain.size(); ++i) {
        CAPTURE(i);
        const Vec2d expected = Eigen::Rotation2Dd(Geometry::deg2rad(turn)) * plain[i].shift;
        CHECK(plain[i].shift.norm() > 0.);
        CHECK_THAT(aligned[i].shift.x() * SCALING_FACTOR, Catch::Matchers::WithinAbs(expected.x() * SCALING_FACTOR, 0.001));
        CHECK_THAT(aligned[i].shift.y() * SCALING_FACTOR, Catch::Matchers::WithinAbs(expected.y() * SCALING_FACTOR, 0.001));
    }
}

TEST_CASE("Infill rotation template spacing unit is the distance between infill lines", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, density] = GENERATE(table<std::string, double>({
        {"0X2@", 0.15},
        // D3: triples the lines of each group at the same distance between groups, d3: keeps the total density instead.
        {"D3:X2@", 0.15},
        {"d3:X2@", 0.05},
    }));
    CAPTURE(rotate_template);
    // Lines of 0.45mm x 0.2mm.
    const double distance = Flow::rounded_rectangle_extrusion_spacing(0.45f, 0.2f) / density;
    for (const InfillParams &params : rotate_template_params(rotate_template))
        CHECK_THAT(params.shift.x() * SCALING_FACTOR, Catch::Matchers::WithinAbs(2. * distance, 0.001));
}

TEST_CASE("Infill rotation template spacing unit sets the height of a range", "[Fill][RotateTemplate]")
{
    // A range as high as the distance between lines of 0.45mm x 0.2mm at 15%.
    const std::vector<InfillParams> in_spacings = rotate_template_params("+90/1@");
    const std::vector<InfillParams> in_mm       = rotate_template_params(
        "+90/" + std::to_string(Flow::rounded_rectangle_extrusion_spacing(0.45f, 0.2f) / 0.15) + "mm");
    for (size_t i = 0; i < in_mm.size(); ++i) {
        CAPTURE(i);
        CHECK_THAT(in_spacings[i].angle, Catch::Matchers::WithinAbs(in_mm[i].angle, 0.001));
    }
}

TEST_CASE("Infill rotation template reads decimals under a decimal comma locale", "[Fill][RotateTemplate][Regression]")
{
    const std::string rotate_template = GENERATE("+22.5/50%", "0X1.5Y_.5", "D2.5:12.5%", "+1.5:2.5/1.5:2.5mm", "_7.5D+.5%/2.5mm");
    CAPTURE(rotate_template);
    const std::vector<InfillParams> expected = rotate_template_params(rotate_template);

    CommaNumericLocale comma;
    CNumericLocalesSetter restore;
    if (!comma.apply())
        SKIP("No locale with a decimal comma is installed");
    REQUIRE_FALSE(is_decimal_separator_point());

    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    REQUIRE(params.size() == expected.size());
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        CHECK_THAT(params[i].angle, Catch::Matchers::WithinAbs(expected[i].angle, 0.0001));
        CHECK_THAT(params[i].density, Catch::Matchers::WithinAbs(expected[i].density, 0.0001));
        CHECK(params[i].multiline == expected[i].multiline);
        CHECK_THAT((params[i].shift - expected[i].shift).norm() * SCALING_FACTOR, Catch::Matchers::WithinAbs(0., 0.0001));
    }
}

TEST_CASE("Infill rotation template skips a decimal point without digits", "[Fill][RotateTemplate][Regression]")
{
    const std::string rotate_template = GENERATE("+9.", ".+9", "+9..", "+2.5%.");
    check_rotate_template(rotate_template, turn_9_per_layer);
}

TEST_CASE("Infill rotation template D zone sets the sparse infill density", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<double>>({
        {"D25%", std::vector<double>(20, 25.)},
        {"D0.2", std::vector<double>(20, 20.)},
        {"D1", std::vector<double>(20, 100.)},
        {"d25%", std::vector<double>(20, 25.)},
        // The / joint changes the density linearly over the range.
        {"D20%D+40%/10", {24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60}},
        {"d20%d+40%/10", {24, 28, 32, 36, 40, 44, 48, 52, 56, 60, 24, 28, 32, 36, 40, 44, 48, 52, 56, 60}},
        // The \ joint changes the line spacing linearly, so the density follows 1/x.
        {"D20%D+40%\\10", {21.43, 23.08, 25, 27.27, 30, 33.33, 37.5, 42.86, 50, 60,
                          21.43, 23.08, 25, 27.27, 30, 33.33, 37.5, 42.86, 50, 60}},
    }));
    CAPTURE(rotate_template);
    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    REQUIRE(params.size() == expected.size());
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        CHECK_THAT(params[i].density, Catch::Matchers::WithinAbs(expected[i], 0.01));
    }
}

TEST_CASE("Infill rotation template D zone sets the multiline count", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, multiline, density] = GENERATE(table<std::string, int, double>({
        // D keeps the density of one line, so the density grows with the count.
        {"D2:", 2, 30.},
        {"D3:20%", 3, 60.},
        // d keeps the density of all lines.
        {"d2:", 2, 15.},
        {"d3:20%", 3, 20.},
    }));
    CAPTURE(rotate_template);
    for (const InfillParams &params : rotate_template_params(rotate_template)) {
        CHECK(params.multiline == multiline);
        CHECK_THAT(params.density, Catch::Matchers::WithinAbs(density, 0.01));
    }
}

TEST_CASE("Infill rotation template rounds a changing multiline count by its joint", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, expected] = GENERATE(table<std::string, std::vector<int>>({
        // Without a rounding mark the count rounds to the nearest whole number, > rounds up and < rounds down.
        {"D+1:/10", {1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3}},
        {"D+1>:/10", {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3}},
        {"D+1<:/10", {1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 3}},
        // D1: sets the count to 1 again at the start of each range.
        {"D1:D+1:/10", {1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2}},
    }));
    CAPTURE(rotate_template);
    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    REQUIRE(params.size() == expected.size());
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        CHECK(params[i].multiline == expected[i]);
    }
}

TEST_CASE("Infill rotation template D zone changes the multiline count over the range", "[Fill][RotateTemplate]")
{
    const auto [rotate_template, multiline, density] = GENERATE(table<std::string, std::vector<int>, std::vector<double>>({
        // D keeps the density of one line, so the density grows with the count.
        {"D+1:/33%", {1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4},
                     {15, 15, 15, 30, 30, 30, 30, 30, 30, 45, 45, 45, 45, 45, 45, 45, 60, 60, 60, 60}},
        // d keeps the density of all lines.
        {"d+1:/33%", {1, 1, 1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4}, std::vector<double>(20, 15.)},
    }));
    CAPTURE(rotate_template);
    const std::vector<InfillParams> params = rotate_template_params(rotate_template);
    REQUIRE(params.size() == multiline.size());
    for (size_t i = 0; i < params.size(); ++i) {
        CAPTURE(i);
        CHECK(params[i].multiline == multiline[i]);
        CHECK_THAT(params[i].density, Catch::Matchers::WithinAbs(density[i], 0.01));
    }
}

TEST_CASE("Printed infill follows the rotation template and ignores the infill direction", "[Fill][RotateTemplate]")
{
    // One template from each family that gives whole degrees, with the angles the cases above pin for it.
    const auto [rotate_template, pinned] = GENERATE(table<std::string, std::vector<double>>({
        {"+90/10", turn_9_per_layer},
        {"+45#5", step_45_every_5_layers},
        {"+90/5#", turn_18_per_layer},
        {"0!,+10", turn_10_per_layer_from_0},
    }));
    const bool sparse = GENERATE(true, false);
    CAPTURE(rotate_template, sparse);

    Print print;
    Slic3r::Test::init_and_process_print({make_cube(20, 20, 4)}, print,
                                        {{"sparse_infill_rotate_template", sparse ? rotate_template : ""},
                                         {"solid_infill_rotate_template", sparse ? "" : rotate_template},
                                         // Neither applies while a template is set.
                                         {"infill_direction", 30},
                                         {"solid_infill_direction", 30},
                                         // Without shells every layer is sparse, or solid at 100% density.
                                         {"sparse_infill_density", sparse ? "40%" : "100%"},
                                         {"sparse_infill_pattern", "rectilinear"},
                                         {"internal_solid_infill_pattern", "monotonic"},
                                         {"top_shell_layers", 0},
                                         {"bottom_shell_layers", 0},
                                         {"top_shell_thickness", 0},
                                         {"bottom_shell_thickness", 0},
                                         {"layer_height", 0.2},
                                         {"initial_layer_print_height", 0.2}});

    // As line directions, in the whole degrees angles_per_layer() gives.
    std::vector<int> expected;
    for (double angle : pinned)
        expected.push_back(int(std::lround(std::fmod(angle, 180.))));
    CHECK(angles_per_layer(print, sparse ? sparse_role : solid_role) == expected);
}

TEST_CASE("Sparse infill at 100% density turns solid and ignores the sparse rotation template", "[Fill][RotateTemplate]")
{
    struct Angles { std::vector<int> solid, sparse; };
    auto angles_for = [](const std::string &sparse_template) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                            {{"sparse_infill_rotate_template", sparse_template},
                                             {"sparse_infill_density", "100%"},
                                             {"internal_solid_infill_pattern", "monotonic"},
                                             {"layer_height", 0.2},
                                             {"initial_layer_print_height", 0.2}});
        return Angles{angles_per_layer(print, solid_role), angles_per_layer(print, sparse_role)};
    };

    const Angles with_template    = angles_for("+45");
    const Angles without_template = angles_for("");
    REQUIRE(with_template.solid.size() == 50);
    REQUIRE(std::count(with_template.solid.begin(), with_template.solid.end(), -1) == 0);
    CHECK(std::count(with_template.sparse.begin(), with_template.sparse.end(), -1) == 50);
    CHECK(with_template.solid == without_template.solid);
}

TEST_CASE("Infill rotation template turns with the model when aligned to it", "[Fill][RotateTemplate]")
{
    auto angles_for = [](double z_rotation) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"solid_infill_rotate_template", "0,90"},
                                       {"align_infill_direction_to_model", 1},
                                       {"sparse_infill_density", "100%"},
                                       {"internal_solid_infill_pattern", "monotonic"},
                                       {"layer_height", 0.2},
                                       {"initial_layer_print_height", 0.2}});
        Print print;
        Model model;
        Slic3r::Test::init_print({Slic3r::Test::cube(10)}, print, model, config, nullptr, false);
        model.objects.front()->instances.front()->set_rotation(Vec3d(0., 0., Geometry::deg2rad(z_rotation)));
        print.apply(model, config);
        print.process();
        return angles_per_layer(print, solid_role);
    };

    const std::vector<int> unrotated = angles_for(0.);
    const std::vector<int> rotated   = angles_for(30.);
    REQUIRE(unrotated.size() == 50);
    REQUIRE(rotated.size() == unrotated.size());
    REQUIRE(std::count(unrotated.begin(), unrotated.end(), -1) == 0);
    REQUIRE(std::count(rotated.begin(), rotated.end(), -1) == 0);
    for (size_t i = 0; i < unrotated.size(); ++i) {
        CAPTURE(i, unrotated[i], rotated[i]);
        CHECK(unrotated[i] == (i % 2 == 0 ? 0 : 90));
        CHECK(line_angle_delta(unrotated[i], rotated[i]) == 30);
    }
}

TEST_CASE("Ironing follows the solid infill rotation template", "[Fill]")
{
    Print print;
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                        {{"solid_infill_rotate_template", "+45"},
                                         {"internal_solid_infill_pattern", "monotonic"},
                                         {"top_surface_pattern", "monotonic"},
                                         // Every solid surface, so the comparison covers every layer.
                                         {"ironing_type", "solid"},
                                         {"sparse_infill_density", "100%"},
                                         {"ironing_angle", 0},
                                         {"ironing_angle_fixed", 0},
                                         {"layer_height", 0.2}});

    const std::vector<int> ironing = angles_per_layer(print, ironing_role);
    const std::vector<int> solid   = angles_per_layer(print, solid_role);
    REQUIRE(ironing.size() == solid.size());

    // With no fixed angle and no offset, ironing runs along the template's angle for that layer.
    int compared = 0;
    for (size_t i = 0; i < ironing.size(); ++i)
        if (ironing[i] != -1 && solid[i] != -1) {
            CAPTURE(i, ironing[i], solid[i]);
            CHECK(ironing[i] == solid[i]);
            ++compared;
        }
    // Most of the object, not one lucky layer.
    REQUIRE(compared > int(ironing.size()) / 2);
}


namespace {

PrintRegionConfig ironing_config(IroningType type,
                                 int top_surface_filament_id = 1,
                                 int top_shell_layers        = 3,
                                 int bottom_shell_layers     = 1)
{
    PrintRegionConfig cfg;
    cfg.ironing_type.value            = type;
    cfg.top_surface_filament_id.value = top_surface_filament_id;
    cfg.top_shell_layers.value        = top_shell_layers;
    cfg.bottom_shell_layers.value     = bottom_shell_layers;
    cfg.outer_wall_filament_id.value  = 1;
    cfg.wall_loops.value              = 2;
    return cfg;
}

} // namespace

TEST_CASE("Ironing an all-solid region uses the top surface filament on every layer", "[Fill]")
{
    const PrintRegionConfig cfg = ironing_config(IroningType::AllSolid, /*top_surface_filament_id=*/2);
    const bool is_topmost_layer = GENERATE(false, true);
    CAPTURE(is_topmost_layer);
    REQUIRE(Layer::choose_ironing_extruder(cfg, /*spiral_mode=*/false, is_topmost_layer) == 2);
}

TEST_CASE("Ironing top surfaces uses the top surface filament when the region has top shells", "[Fill]")
{
    const PrintRegionConfig cfg = ironing_config(IroningType::TopSurfaces,
                                                 /*top_surface_filament_id=*/3,
                                                 /*top_shell_layers=*/2);
    REQUIRE(Layer::choose_ironing_extruder(cfg, /*spiral_mode=*/false, /*is_topmost_layer=*/false) == 3);
}

TEST_CASE("Ironing top surfaces without top shells needs spiral mode and more than one bottom shell", "[Fill]")
{
    const PrintRegionConfig one_bottom_shell = ironing_config(IroningType::TopSurfaces,
                                                              /*top_surface_filament_id=*/1,
                                                              /*top_shell_layers=*/0,
                                                              /*bottom_shell_layers=*/1);
    const PrintRegionConfig two_bottom_shells = ironing_config(IroningType::TopSurfaces,
                                                               /*top_surface_filament_id=*/1,
                                                               /*top_shell_layers=*/0,
                                                               /*bottom_shell_layers=*/2);

    REQUIRE(Layer::choose_ironing_extruder(two_bottom_shells, /*spiral_mode=*/true, /*is_topmost_layer=*/false) == 1);
    REQUIRE(Layer::choose_ironing_extruder(one_bottom_shell, /*spiral_mode=*/true, /*is_topmost_layer=*/false) == -1);
    REQUIRE(Layer::choose_ironing_extruder(two_bottom_shells, /*spiral_mode=*/false, /*is_topmost_layer=*/false) == -1);
}

TEST_CASE("Ironing the topmost surface only applies to the topmost layer", "[Fill]")
{
    const PrintRegionConfig cfg = ironing_config(IroningType::TopmostOnly, /*top_surface_filament_id=*/4);
    REQUIRE(Layer::choose_ironing_extruder(cfg, /*spiral_mode=*/false, /*is_topmost_layer=*/true) == 4);
    REQUIRE(Layer::choose_ironing_extruder(cfg, /*spiral_mode=*/false, /*is_topmost_layer=*/false) == -1);
}

TEST_CASE("A region with ironing turned off is never ironed", "[Fill]")
{
    const PrintRegionConfig cfg = ironing_config(IroningType::NoIroning);
    const bool spiral_mode      = GENERATE(false, true);
    CAPTURE(spiral_mode);
    REQUIRE(Layer::choose_ironing_extruder(cfg, spiral_mode, /*is_topmost_layer=*/true) == -1);
}

// Ironing path count and total length in mm, over the whole object.
static std::pair<size_t, double> ironing_extent(const Print &print)
{
    size_t paths  = 0;
    double length = 0.;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                if (ironing_role(entity->role())) {
                    ++paths;
                    length += unscale<double>(entity->length());
                }
    return {paths, length};
}

TEST_CASE("Ironing spacing below the minimum irons at the minimum spacing", "[Fill]")
{
    const std::string pattern      = GENERATE("rectilinear", "concentric");
    const bool        via_filament = GENERATE(false, true);
    const double      spacing      = GENERATE(0., 0.001);
    CAPTURE(pattern, via_filament, spacing);

    auto ironing_for = [&pattern, via_filament](double spacing) {
        DynamicPrintConfig config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"ironing_type", "top"},
                                       {"ironing_pattern", pattern},
                                       {"layer_height", 0.2}});
        // The filament override replaces the process spacing, which stays at a usable value.
        if (via_filament)
            config.set_deserialize_strict({{"ironing_spacing", 0.1}, {"filament_ironing_spacing", spacing}});
        else
            config.set_deserialize_strict({{"ironing_spacing", spacing}});
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print, config);
        return ironing_extent(print);
    };

    const std::pair<size_t, double> clamped = ironing_for(spacing);
    const std::pair<size_t, double> minimum = ironing_for(IRONING_SPACING_MIN);
    REQUIRE(minimum.first > 0);
    CHECK(clamped.first == minimum.first);
    CHECK_THAT(clamped.second, Catch::Matchers::WithinRel(minimum.second, 1e-9));
}

TEST_CASE("Concentric fill at zero spacing returns without paths", "[Fill]")
{
    std::unique_ptr<Fill> filler(Fill::new_from_type(ipConcentric));
    filler->spacing      = 0.;
    filler->bounding_box = BoundingBox(Point(0, 0), Point::new_scale(10, 10));
    FillParams params;
    params.density = 1.f;
    Surface surface(stTop, ExPolygon({Point(0, 0), Point::new_scale(10, 0), Point::new_scale(10, 10), Point::new_scale(0, 10)}));
    CHECK(filler->fill_surface(&surface, params).empty());
}

TEST_CASE("Solid infill direction offsets every layer when no template is set", "[Fill]")
{
    auto angles_for = [](int direction) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(10)}, print,
                                            {{"solid_infill_direction", direction},
                                             {"sparse_infill_density", "100%"},
                                             {"internal_solid_infill_pattern", "monotonic"},
                                             {"layer_height", 0.2}});
        return angles_per_layer(print, solid_role);
    };

    const std::vector<int> at_0  = angles_for(0);
    const std::vector<int> at_30 = angles_for(30);
    REQUIRE(at_0.size() == at_30.size());
    REQUIRE(std::count(at_0.begin(), at_0.end(), -1) == 0);
    REQUIRE(std::count(at_30.begin(), at_30.end(), -1) == 0);

    for (size_t i = 0; i < at_0.size(); ++i) {
        const int delta = line_angle_delta(at_0[i], at_30[i]);
        CAPTURE(i, at_0[i], at_30[i]);
        CHECK(delta == 30);
    }
}

// Orca: the spiral inset pattern chains the concentric loops into a single continuous path per
// island, so it has to cope with the degenerate loops offsetting leaves behind and it must not join
// loops that only look adjacent.
namespace {

Slic3r::Polylines spiral_inset_fill(const Slic3r::ExPolygon &surface_shape, double spacing)
{
    std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("spiralinset"));
    filler->spacing = spacing;
    // Cancel the half-spacing contraction fill_surface() applies, so the filler sees the shape as given.
    filler->overlap = 0.5 * spacing;

    Slic3r::FillParams fill_params;
    fill_params.density     = 1.f;
    fill_params.dont_adjust = true;

    Slic3r::Surface surface(Slic3r::stBottom, surface_shape);
    return filler->fill_surface(&surface, fill_params);
}

Slic3r::ExPolygon rectangle(double x, double y, double w, double h)
{
    return Slic3r::ExPolygon({Slic3r::Point::new_scale(x, y), Slic3r::Point::new_scale(x + w, y),
                              Slic3r::Point::new_scale(x + w, y + h), Slic3r::Point::new_scale(x, y + h)});
}

// Area of the surface the toolpaths fail to cover, and the largest single patch of it, in mm2. Each
// bead is measured at its own width so the variable width walls are not sold short.
std::pair<double, double> uncovered_area(const Slic3r::ExPolygon &surface_shape, const Slic3r::Polygons &covered)
{
    double total = 0, biggest = 0;
    for (const Slic3r::ExPolygon &gap : Slic3r::diff_ex(Slic3r::ExPolygons{surface_shape}, Slic3r::union_(covered))) {
        const double area = unscale<double>(unscale<double>(gap.area()));
        total += area;
        biggest = std::max(biggest, area);
    }
    return {total, biggest};
}

Slic3r::Polygons beads_of(const Slic3r::Polylines &paths, double width)
{
    return Slic3r::offset(paths, float(scale_(0.5 * width)));
}

Slic3r::Polygons beads_of(const Slic3r::ThickPolylines &paths)
{
    Slic3r::Polygons covered;
    for (const Slic3r::ThickPolyline &path : paths)
        for (size_t i = 0; i + 1 < path.points.size(); ++i) {
            Slic3r::Polyline segment;
            segment.points = {path.points[i], path.points[i + 1]};
            Slic3r::append(covered, Slic3r::offset(Slic3r::Polylines{segment},
                                                  float(0.5 * std::max(path.width[2 * i], path.width[2 * i + 1]))));
        }
    return covered;
}

} // namespace

TEST_CASE("Spiral inset fill drops loops shorter than the end clipping", "[Fill][Regression]")
{
    // A sliver whose whole perimeter is shorter than the length clipped off the end of a loop, so the
    // clipping consumes the path entirely. Such a loop carries no extrusion and must be dropped
    // rather than kept as an empty path and read back from.
    const double spacing = 0.45;

    Slic3r::Polylines paths;
    REQUIRE_NOTHROW(paths = spiral_inset_fill(rectangle(0, 0, 0.05, 0.05), spacing));
    for (const Slic3r::Polyline &path : paths)
        CHECK(path.size() >= 2);

    // The same surface at a size the clipping cannot swallow still gets filled.
    REQUIRE_NOTHROW(paths = spiral_inset_fill(rectangle(0, 0, 5, 5), spacing));
    REQUIRE(paths.size() == 1);
    CHECK(paths.front().size() >= 2);
}

TEST_CASE("Spiral inset fill keeps separate islands on separate paths", "[Fill]")
{
    // Two lobes joined by a neck narrower than the loop spacing: the inward offsets break the surface
    // into two islands, which cannot share one spiral, and no path may leave the surface.
    const double spacing = 0.45;
    Slic3r::ExPolygon dumbbell = rectangle(0, 0, 6, 6);
    dumbbell = Slic3r::union_ex(Slic3r::ExPolygons{dumbbell, rectangle(6, 2.9, 4, 0.2), rectangle(10, 0, 6, 6)}).front();

    const Slic3r::Polylines paths = spiral_inset_fill(dumbbell, spacing);
    REQUIRE(paths.size() >= 2);

    // Inflate by a hair so that loops sitting exactly on the outline still count as contained.
    const Slic3r::ExPolygons within = Slic3r::offset_ex(dumbbell, float(SCALED_EPSILON));
    REQUIRE(within.size() == 1);
    for (const Slic3r::Polyline &path : paths) {
        CHECK(path.size() >= 2);
        CHECK(within.front().contains(path));
    }
}


TEST_CASE("Spiral inset fill runs a star as one spiral", "[Fill][Regression]")
{
    // Between the rings of a star the runs across are longer than a ring and a half, so each is kept only if it
    // stays on the surface. Tested against the surface after it had been moved away, none was, and the star broke
    // into several spirals.
    const double    spacing = 0.45;
    Slic3r::Polygon star;
    for (int i = 0; i < 10; ++i) {
        const double angle = PI * i / 5, radius = i % 2 ? 4. : 10.;
        star.points.emplace_back(Slic3r::Point::new_scale(radius * std::cos(angle), radius * std::sin(angle)));
    }
    const Slic3r::ExPolygon shape(star);

    const Slic3r::Polylines paths = spiral_inset_fill(shape, spacing);
    CHECK(paths.size() == 1);

    const Slic3r::ExPolygons within = Slic3r::offset_ex(shape, float(SCALED_EPSILON));
    REQUIRE(within.size() == 1);
    for (const Slic3r::Polyline &path : paths)
        CHECK(within.front().contains(path));
}

TEST_CASE("Spiral inset fill stays connected across sharp corners", "[Fill][Regression]")
{
    // At a corner of half-angle a, the next ring inward retreats along the bisector by spacing/sin(a),
    // which leaves it several spacings from the end of the ring it continues. Judging the break by
    // distance broke the spiral into loose rings at every spike; nesting is what decides the island.
    const double spacing = 0.45;
    const Slic3r::ExPolygon spike({Slic3r::Point::new_scale(0, 0), Slic3r::Point::new_scale(30, 0),
                                   Slic3r::Point::new_scale(15, 4)});

    const Slic3r::Polylines paths = spiral_inset_fill(spike, spacing);
    CHECK(paths.size() == 1);

    const Slic3r::ExPolygons within = Slic3r::offset_ex(spike, float(SCALED_EPSILON));
    REQUIRE(within.size() == 1);
    for (const Slic3r::Polyline &path : paths)
        CHECK(within.front().contains(path));
}

TEST_CASE("Spiral inset fill starts on a convex corner", "[Fill][Regression]")
{
    // The only right angle on this outline is the reflex one: the two edges meeting at the origin
    // span 90 degrees exactly as a square corner would, but the material lies outside them. The next
    // ring in steps away from a reflex corner along the bisector instead of hugging it, so starting
    // the spiral there sent it across a long diagonal on every single ring.
    const double spacing = 0.45;
    const Slic3r::ExPolygon notched({Slic3r::Point::new_scale(0, 0), Slic3r::Point::new_scale(0, 10),
                                     Slic3r::Point::new_scale(-16, 18), Slic3r::Point::new_scale(-16, -2),
                                     Slic3r::Point::new_scale(-8, -16), Slic3r::Point::new_scale(18, -16),
                                     Slic3r::Point::new_scale(10, 0)});

    const Slic3r::Polylines paths = spiral_inset_fill(notched, spacing);
    REQUIRE(paths.size() >= 1);

    // Every edge of the outline is at least 45 degrees off the bisector of that reflex corner, and
    // so is every ring offset from it. A long segment running along the bisector can therefore only
    // be the spiral striking out across the rings to reach the next one.
    for (const Slic3r::Polyline &path : paths)
        for (const Slic3r::Line &segment : path.lines()) {
            const Vec2d  v         = (segment.b - segment.a).cast<double>();
            const double direction = std::fmod(std::atan2(v.y(), v.x()) * 180.0 / M_PI + 180.0, 180.0);
            if (std::abs(direction - 45.0) > 25.0)
                continue;
            CAPTURE(direction, unscale<double>(segment.length()));
            CHECK(segment.length() <= scale_(1.5 * spacing));
        }
}

TEST_CASE("Spiral inset fill closes the gaps with variable width walls", "[Fill]")
{
    // Fixed width loops cannot fill a region that is not a whole number of lines across and leave the
    // remainder open, which on a ring shows up as a wedge several lines wide. Plain concentric avoids
    // that by building solid surfaces out of Arachne's variable width walls, and so must this pattern.
    const double spacing = 0.45;
    Slic3r::ExPolygon ring = rectangle(0, 0, 24, 24);
    Slic3r::Polygon   hole;
    for (int i = 0; i < 64; ++i) {
        const double angle = -2.0 * PI * i / 64.0; // clockwise, so it reads as a hole
        hole.points.emplace_back(Slic3r::Point::new_scale(12 + 7.3 * std::cos(angle), 12 + 7.3 * std::sin(angle)));
    }
    ring.holes.emplace_back(hole);

    Slic3r::PrintConfig       print_config;
    Slic3r::PrintObjectConfig object_config;
    auto make_filler = [&]() {
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("spiralinset"));
        filler->spacing             = spacing;
        filler->overlap             = 0.5 * spacing; // cancel the contraction, so both see the same surface
        filler->print_config        = &print_config;
        filler->print_object_config = &object_config;
        return filler;
    };

    Slic3r::FillParams params;
    params.density      = 1.f;
    params.dont_adjust  = false;
    params.layer_height = 0.2;

    const Slic3r::Surface surface(Slic3r::stTop, ring);

    std::unique_ptr<Slic3r::Fill> fixed = make_filler();
    const Slic3r::Polylines fixed_width = fixed->fill_surface(&surface, params);
    REQUIRE(!fixed_width.empty());
    const auto fixed_gaps = uncovered_area(ring, beads_of(fixed_width, fixed->spacing));

    params.use_arachne = true;
    std::unique_ptr<Slic3r::Fill> variable = make_filler();
    const Slic3r::ThickPolylines variable_width = variable->fill_surface_arachne(&surface, params);
    REQUIRE(!variable_width.empty());
    const auto variable_gaps = uncovered_area(ring, beads_of(variable_width));

    CAPTURE(fixed_gaps.first, fixed_gaps.second, variable_gaps.first, variable_gaps.second);
    // The wedges the fixed width loops leave behind are what the variable width walls take up.
    CHECK(variable_gaps.second < 0.5 * fixed_gaps.second);
    CHECK(variable_gaps.first < fixed_gaps.first);

    // And it is still a spiral: far fewer paths than the ring has loops.
    // And the walls are still chained into spirals rather than printed one path per wall. The ring is
    // at its narrowest (12 - 7.3) mm across and is filled from both sides, so it is at least this many
    // walls thick there and thicker elsewhere. Arachne's short thin feature walls cannot join a spiral,
    // so only the substantial paths count towards this.
    const size_t walls_across = size_t(2.0 * (12.0 - 7.3) / spacing);
    size_t       spirals      = 0;
    for (const Slic3r::ThickPolyline &path : variable_width)
        if (path.length() > scale_(10.0 * spacing))
            ++spirals;
    CAPTURE(spirals, walls_across, variable_width.size(), fixed_width.size());
    CHECK(2 * spirals < walls_across);
}

TEST_CASE("Spiral inset fill prints the open walls at the centre end of the spiral", "[Fill][Regression]")
{
    // Arachne leaves the middle of this ellipse as an open wall. Printed after an outward spiral, which
    // ends at the edge, it sent the nozzle back across the surface to the centre.
    const double    spacing = 0.45;
    Slic3r::Polygon ellipse;
    for (int i = 0; i < 90; ++i) {
        const double angle = 2.0 * PI * i / 90.0;
        ellipse.points.emplace_back(Slic3r::Point::new_scale(10 * std::cos(angle), 5 * std::sin(angle)));
    }
    const Slic3r::SurfaceFillOrder order = GENERATE(Slic3r::SurfaceFillOrder::Default, Slic3r::SurfaceFillOrder::Inward);
    CAPTURE(int(order));

    Slic3r::PrintConfig       print_config;
    Slic3r::PrintObjectConfig object_config;
    const Slic3r::Surface     surface(Slic3r::stTop, Slic3r::ExPolygon(ellipse));
    auto fill = [&](Slic3r::ExtrusionRole role) {
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("spiralinset"));
        filler->spacing             = spacing;
        filler->overlap             = 0.5 * spacing;
        filler->print_config        = &print_config;
        filler->print_object_config = &object_config;

        Slic3r::FillParams params;
        params.density        = 1.f;
        params.dont_adjust    = false;
        params.layer_height   = 0.2;
        params.use_arachne    = true;
        params.extrusion_role = role;
        params.fill_order     = order;
        return filler->fill_surface_arachne(&surface, params);
    };

    const Slic3r::ThickPolylines paths = fill(Slic3r::erTopSolidInfill);
    REQUIRE(paths.size() > 1);
    // The spiral goes last when it runs outwards and first when it runs inwards.
    const auto spiral = std::max_element(paths.begin(), paths.end(), [](const Slic3r::ThickPolyline &a, const Slic3r::ThickPolyline &b) {
        return a.length() < b.length();
    });
    CHECK(spiral == (order == Slic3r::SurfaceFillOrder::Inward ? paths.begin() : paths.end() - 1));

    // Internal solid infill gets the same walls rather than fixed width loops, which leave gaps.
    const Slic3r::ThickPolylines solid = fill(Slic3r::erSolidInfill);
    REQUIRE(solid.size() == paths.size());
    for (size_t i = 0; i < paths.size(); ++i) {
        CHECK(solid[i].points == paths[i].points);
        CHECK(solid[i].width == paths[i].width);
    }
}

namespace {

Slic3r::ThickPolylines concentric_fill(const Slic3r::ExPolygon &shape, double spacing, Slic3r::InfillPattern pattern = Slic3r::ipConcentric)
{
    const Slic3r::PrintConfig       print_config;
    const Slic3r::PrintObjectConfig object_config;
    std::unique_ptr<Slic3r::Fill>   filler(Slic3r::Fill::new_from_type(pattern));
    filler->spacing             = spacing;
    filler->overlap             = 0.5 * spacing; // cancel the contraction, so the fill sees the shape as given
    filler->print_config        = &print_config;
    filler->print_object_config = &object_config;
    Slic3r::FillParams params;
    params.density      = 1.f;
    params.dont_adjust  = false;
    params.use_arachne  = true;
    params.layer_height = 0.2;
    const Slic3r::Surface surface(Slic3r::stTop, shape);
    return filler->fill_surface_arachne(&surface, params);
}

Slic3r::ExPolygon frame(double left, double hole_radius)
{
    Slic3r::ExPolygon ring = rectangle(0, 0, 30, 30);
    Slic3r::Polygons  hole{rectangle(left, 8, 14, 14).contour};
    if (hole_radius > 0)
        hole = Slic3r::offset(Slic3r::offset(hole, -float(scale_(hole_radius))), float(scale_(hole_radius)), Slic3r::jtRound, scale_(0.005));
    hole.front().reverse();
    ring.holes = hole;
    return ring;
}

} // namespace

TEST_CASE("Concentric fill nests squares round a square hole", "[Fill]")
{
    // Variable width walls round the corners of a hole by about the width of the walls.
    const double hole_radius = GENERATE(0., 0.45, 0.9);
    CAPTURE(hole_radius);
    const Slic3r::ThickPolylines paths = concentric_fill(frame(8., hole_radius), 0.45);

    // Loops on the edges of the 8 mm sides and evenly between them, an odd number of spacings across.
    CHECK(paths.size() == 18);
    for (const Slic3r::ThickPolyline &path : paths) {
        for (const Slic3r::Line &line : path.lines())
            CHECK(std::min(std::abs(line.vector().x()), std::abs(line.vector().y())) <= SCALED_EPSILON);
        for (const double width : path.width)
            CHECK_THAT(unscale<double>(width), Catch::Matchers::WithinRel(8. / 17., 0.001));
    }
    CHECK(concentric_fill(frame(8., hole_radius), 0.45, Slic3r::ipSpiralInset).size() == 1);
}

TEST_CASE("Concentric fill widens the loops of a ring to cover it", "[Fill]")
{
    // A round hole in an octagon: loops of one width would meet in pockets.
    const double    spacing = 0.45;
    Slic3r::ExPolygon ring;
    Slic3r::Polygon   hole;
    for (int i = 0; i < 8; ++i)
        ring.contour.points.emplace_back(Slic3r::Point::new_scale(15. * std::cos(PI * i / 4.), 15. * std::sin(PI * i / 4.)));
    for (int i = 0; i < 64; ++i)
        hole.points.emplace_back(Slic3r::Point::new_scale(8. * std::cos(-PI * i / 32.), 8. * std::sin(-PI * i / 32.)));
    ring.holes.push_back(hole);

    const Slic3r::ThickPolylines loops = concentric_fill(ring, spacing);
    CHECK(loops.size() >= size_t(5.8 / spacing));
    for (const Slic3r::ThickPolyline &loop : loops) {
        CHECK(Slic3r::Polygon(loop.points).contains(Slic3r::Point(0, 0)));
        // Arachne's limits with the default 0.4 mm nozzle.
        for (const double width : loop.width) {
            CHECK(width >= scale_(0.85 * 0.4));
            CHECK(width <= scale_(2. * 0.85 * 0.4));
        }
    }
    const double area = unscale<double>(unscale<double>(ring.area()));
    CHECK(uncovered_area(ring, beads_of(loops)).second < 0.001 * area);

    const Slic3r::ThickPolylines spiral = concentric_fill(ring, spacing, Slic3r::ipSpiralInset);
    CHECK(spiral.size() == 1);
}

TEST_CASE("Concentric fill does not repeat a notch in the edge in every loop", "[Fill]")
{
    // Where a wall ends beside a top surface, its corner can be short of the edge by a fraction of a line.
    const Slic3r::ExPolygon      corner(Slic3r::Polygon::new_scale({{0., 0.}, {19.87, 0.}, {19.87, 0.4}, {20., 0.4}, {20., 8.}, {8., 8.}, {8., 20.}, {0., 20.}}));
    const Slic3r::ThickPolylines paths = concentric_fill(corner, 0.45);
    // Only the two loops nearest the notch follow it. The others have the six corners of an L.
    CHECK(paths.size() > 5);
    CHECK(std::count_if(paths.begin(), paths.end(), [](const Slic3r::ThickPolyline &path) { return path.points.size() == 7; }) >= int(paths.size()) - 2);
}

TEST_CASE("Concentric fill leaves no gap where its loops do not fit", "[Fill]")
{
    // Arms of 6 and 10 mm round an inner corner: no spacing fits both.
    const Slic3r::ExPolygon      corner(Slic3r::Polygon::new_scale({{0., 0.}, {24., 0.}, {24., 6.}, {10., 6.}, {10., 24.}, {0., 24.}}));
    const Slic3r::ThickPolylines paths  = concentric_fill(corner, 0.45);
    const auto [uncovered, biggest_gap] = uncovered_area(corner, beads_of(paths));
    CAPTURE(paths.size(), uncovered, biggest_gap);
    CHECK(uncovered < 0.015 * unscale<double>(unscale<double>(corner.area())));
}

TEST_CASE("Concentric fill keeps the sharp tips of its loops", "[Fill]")
{
    // The sides of a slanted hole meet the edge at 32 degrees. Loops cut short there leave a dot of fill in every tip.
    Slic3r::ExPolygon plate = rectangle(0, 0, 30, 30);
    plate.holes.push_back(Slic3r::Polygon::new_scale({{7., 7.}, {17., 23.}, {23., 23.}, {13., 7.}}));
    const Slic3r::ThickPolylines paths = concentric_fill(plate, 0.45);
    CHECK(std::count_if(paths.begin(), paths.end(), [](const Slic3r::ThickPolyline &path) { return path.length() < scale_(1.); }) == 0);
}

TEST_CASE("Concentric fill rounds the loops off small features", "[Fill]")
{
    // Kept sharp, the loops round a hole of 1 mm would spread its corners over the surface.
    Slic3r::ExPolygon plate = rectangle(0, 0, 30, 30);
    Slic3r::Polygon   hole  = rectangle(14.5, 14.5, 1, 1).contour;
    hole.reverse();
    plate.holes.push_back(hole);
    const Slic3r::Point centre = Slic3r::Point::new_scale(15., 15.);
    size_t              loops  = 0;
    for (const Slic3r::ThickPolyline &path : concentric_fill(plate, 0.45)) {
        double nearest = std::numeric_limits<double>::max(), farthest = 0.;
        for (const Slic3r::Point &point : path.equally_spaced_points(scale_(0.1))) {
            nearest  = std::min(nearest, unscale<double>(centre.distance_to(point)));
            farthest = std::max(farthest, unscale<double>(centre.distance_to(point)));
        }
        if (nearest > 2. && farthest < 6. && Slic3r::Polygon(path.points).contains(centre)) {
            ++loops;
            CHECK(farthest < 1.2 * nearest);
        }
    }
    CHECK(loops > 3);
}

TEST_CASE("Sparse concentric fill spaces the loops of a frame evenly across it", "[Fill]")
{
    // Offsets from both edges of an 8 mm side at 3 mm meet 2 mm apart, the leftover crowding one pair of loops.
    const std::string             pattern = GENERATE("concentric", "spiralinset");
    CAPTURE(pattern);
    std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type(pattern));
    filler->spacing = 0.45;
    filler->overlap = 0.5 * filler->spacing; // cancel the contraction, so the fill sees the shape as given
    Slic3r::FillParams params;
    params.density = 0.15f;
    const Slic3r::Surface   surface(Slic3r::stInternal, frame(8., 0.9));
    const Slic3r::Polylines paths = filler->fill_surface(&surface, params);

    std::vector<double> at;
    for (const Slic3r::Polyline &path : paths)
        for (const Slic3r::Line &line : path.lines())
            if ((line.a.y() < scale_(15.)) != (line.b.y() < scale_(15.)) && line.a.x() < scale_(15.))
                at.push_back(unscale<double>(line.a.x()));
    std::sort(at.begin(), at.end());
    REQUIRE(at.size() == 4);
    for (size_t i = 1; i < at.size(); ++i)
        CHECK_THAT(at[i] - at[i - 1], Catch::Matchers::WithinRel(8. / 3., 0.01));
}

TEST_CASE("Honeycomb infill rounds its cell corners with the smooth factor", "[Fill]")
{
    // A cell whose sides are several times the line width, so that the corners have room to be rounded.
    const double spacing = 0.45;
    const double density = 0.1;
    auto         fill    = [spacing, density](double smooth_factor) {
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("honeycomb"));
        filler->spacing = spacing;

        FillParams params;
        params.density = float(density);
        params.dont_adjust = true;
        // Keep the fragments apart, so that only the turns of the pattern itself are measured.
        params.anchor_length_max = 0.f;
        params.smooth_factor     = smooth_factor;

        Slic3r::ExPolygon square{ Slic3r::Points{
            Point::new_scale(0., 0.), Point::new_scale(50., 0.), Point::new_scale(50., 50.), Point::new_scale(0., 50.) } };
        Slic3r::Surface surface(stInternal, square);
        return filler->fill_surface(&surface, params);
    };

    // Cosine of the sharpest turn of any of the paths, 1 meaning none of them turns at all.
    auto sharpest_turn_cosine = [](const Slic3r::Polylines &polylines) {
        double sharpest = 1.;
        for (const Polyline &polyline : polylines)
            for (size_t i = 1; i + 1 < polyline.size(); ++i) {
                const Vec2d incoming = (polyline[i] - polyline[i - 1]).cast<double>().normalized();
                const Vec2d outgoing = (polyline[i + 1] - polyline[i]).cast<double>().normalized();
                sharpest = std::min(sharpest, incoming.dot(outgoing));
            }
        return sharpest;
    };
    auto point_count = [](const Slic3r::Polylines &polylines) {
        return std::accumulate(polylines.begin(), polylines.end(), size_t(0),
                               [](size_t count, const Polyline &polyline) { return count + polyline.size(); });
    };

    const Slic3r::Polylines sharp  = fill(0.);
    const Slic3r::Polylines smooth = fill(1.);

    REQUIRE(!sharp.empty());
    REQUIRE(smooth.size() == sharp.size());
    REQUIRE(point_count(smooth) > point_count(sharp));
    // The cell corners turn by 60 degrees; smoothing replaces them by gentle curves.
    REQUIRE(sharpest_turn_cosine(sharp) < 0.6);
    REQUIRE(sharpest_turn_cosine(smooth) > 0.9);
}

// Point count, number of turns sharper than 25 degrees and length of the sparse infill of a print.
// A rounded corner is a run of much gentler turns, so smoothing shows up as fewer sharp ones.
struct SparseInfillShape {
    size_t point_count { 0 };
    size_t sharp_turns { 0 };
    size_t path_count { 0 };
    double length { 0. };
    // Digest of every point in the order it is printed. The counts above all survive the same
    // extrusions being joined into different polylines, so only this tells two such fills apart.
    uint64_t sequence { 14695981039346656037ull };
};

static SparseInfillShape sparse_infill_shape(const Print &print)
{
    SparseInfillShape shape;

    auto account = [&shape](const ExtrusionPath &path) {
        if (!sparse_role(path.role()))
            return;
        const Points3 &pts = path.polyline.points;
        ++shape.path_count;
        shape.point_count += pts.size();
        for (const auto &pt : pts)
            for (const coord_t coordinate : {pt.x(), pt.y(), pt.z()})
                shape.sequence = (shape.sequence ^ uint64_t(coordinate)) * 1099511628211ull;
        for (size_t i = 1; i < pts.size(); ++i)
            shape.length += (pts[i] - pts[i - 1]).head<2>().cast<double>().norm();
        for (size_t i = 1; i + 1 < pts.size(); ++i) {
            const Vec2d incoming = (pts[i] - pts[i - 1]).head<2>().cast<double>();
            const Vec2d outgoing = (pts[i + 1] - pts[i]).head<2>().cast<double>();
            if (incoming.squaredNorm() > 0. && outgoing.squaredNorm() > 0. &&
                incoming.normalized().dot(outgoing.normalized()) < 0.9)
                ++shape.sharp_turns;
        }
    };

    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.flatten().entities) {
                if (auto *path = dynamic_cast<const ExtrusionPath *>(entity))
                    account(*path);
                else if (auto *multi = dynamic_cast<const ExtrusionMultiPath *>(entity))
                    for (const ExtrusionPath &p : multi->paths)
                        account(p);
                else if (auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const ExtrusionPath &p : loop->paths)
                        account(p);
            }
    return shape;
}

TEST_CASE("Lightning infill slices the same model the same way twice", "[Fill][Regression]")
{
    // Slicing twice in one process catches a generator that carries state from one slice to the
    // next, or whose result depends on how the parallel layer fill interleaves.
    auto shape = [] {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "lightning"},
                                             {"sparse_infill_density", "50%"},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape first  = shape();
    const SparseInfillShape second = shape();

    REQUIRE(first.path_count > 0);
    REQUIRE(second.path_count == first.path_count);
    REQUIRE(second.point_count == first.point_count);
    REQUIRE(second.sharp_turns == first.sharp_turns);
    // No tolerance: the same extrusions in the same order add up to the very same number.
    REQUIRE_THAT(second.length, Catch::Matchers::WithinAbs(first.length, 0.));
    // All of the above agree when the same branches are joined into different polylines, so the
    // point sequence is what actually decides whether the two slices produced the same infill.
    REQUIRE(second.sequence == first.sequence);
}

TEST_CASE("Lightning infill rounds the turns of its branches with the smooth factor", "[Fill]")
{
    auto shape_for = [](const std::string &smooth_factor) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "lightning"},
                                             {"sparse_infill_density", "15%"},
                                             {"sparse_infill_smooth_factor", smooth_factor},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");

    REQUIRE(sharp.point_count > 0);
    // The branch turns are replaced by curves, which cut the corners off and take more points to
    // describe. The turns where two branches are joined into one path stay sharp.
    REQUIRE(smooth.point_count > sharp.point_count);
    REQUIRE(smooth.sharp_turns < sharp.sharp_turns);
    REQUIRE(smooth.length < sharp.length);
}

TEST_CASE("Concentric infill rounds its loops with the smooth factor", "[Fill]")
{
    auto shape_for = [](const std::string &smooth_factor) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "concentric"},
                                             {"sparse_infill_density", "20%"},
                                             {"sparse_infill_smooth_factor", smooth_factor},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");

    REQUIRE(sharp.point_count > 0);
    REQUIRE(smooth.point_count > sharp.point_count);
    REQUIRE(smooth.sharp_turns < sharp.sharp_turns);
    REQUIRE(smooth.length < sharp.length);
}

TEST_CASE("Cross hatch infill rounds its transition layers with the smooth factor", "[Fill]")
{
    auto shape_for = [](const std::string &smooth_factor) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "crosshatch"},
                                             {"sparse_infill_density", "20%"},
                                             {"sparse_infill_smooth_factor", smooth_factor},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");

    REQUIRE(sharp.point_count > 0);
    REQUIRE(smooth.point_count > sharp.point_count);
    REQUIRE(smooth.sharp_turns < sharp.sharp_turns);
    REQUIRE(smooth.length < sharp.length);
}

TEST_CASE("Trapezoidal infill rounds its corners only with the non-crossing strategy", "[Fill]")
{
    const std::string pattern = GENERATE("grid", "quartercubic");
    // The default strategy is non-crossing with more than one line per infill wall and crossing with one.
    const auto [multiline, strategy, non_crossing] = GENERATE(table<int, std::string, bool>({ { 2, "default", true },
                                                                                              { 1, "default", false },
                                                                                              { 1, "non_crossing", true },
                                                                                              { 2, "crossing", false } }));
    CAPTURE(pattern, multiline, strategy);
    auto shape_for = [&pattern, multiline = multiline, strategy = strategy](const std::string &smooth_factor) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", pattern},
                                             {"sparse_infill_density", "20%"},
                                             {"fill_multiline", multiline},
                                             {"sparse_infill_strategy", strategy},
                                             {"sparse_infill_smooth_factor", smooth_factor},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");
    REQUIRE(sharp.point_count > 0);
    if (non_crossing) {
        CHECK(smooth.point_count > sharp.point_count);
        CHECK(smooth.sharp_turns < sharp.sharp_turns);
        CHECK(smooth.length < sharp.length);
    } else {
        // Crossing lines are straight, with no corner of their own.
        CHECK(smooth.sequence == sharp.sequence);
    }
}

TEST_CASE("Sparse infill strategy makes the lines cross or turn back where they meet", "[Fill]")
{
    const std::string pattern   = GENERATE("grid", "triangles", "tri-hexagon", "cubic", "quartercubic", "adaptivecubic", "supportcubic");
    const int         multiline = GENERATE(1, 2);
    const std::string strategy  = GENERATE("default", "crossing", "non_crossing");
    CAPTURE(pattern, multiline, strategy);

    Print print;
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                        {{"sparse_infill_pattern", pattern},
                                         {"sparse_infill_density", "20%"},
                                         {"fill_multiline", multiline},
                                         {"sparse_infill_strategy", strategy},
                                         // The bare pattern, without connections along the boundary.
                                         {"infill_anchor", 0},
                                         {"infill_anchor_max", 0},
                                         {"layer_height", 0.3}});

    size_t layers = 0, crossing_layers = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        Polylines printed;
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                if (entity->role() == erInternalInfill)
                    entity->collect_polylines(printed);
        if (printed.empty())
            continue;
        ++layers;
        if (!get_intersections(to_lines(printed)).empty())
            ++crossing_layers;
    }
    REQUIRE(layers > 0);
    if (strategy == "crossing" || (strategy == "default" && multiline == 1))
        CHECK(crossing_layers > 0);
    else
        CHECK(crossing_layers == 0);
}

TEST_CASE("Sparse infill strategy leaves the patterns without one unchanged", "[Fill]")
{
    const std::string pattern   = GENERATE("gyroid", "honeycomb");
    const int         multiline = GENERATE(1, 2);
    CAPTURE(pattern, multiline);
    auto shape_for = [&pattern, multiline](const std::string &strategy) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", pattern},
                                             {"sparse_infill_density", "20%"},
                                             {"fill_multiline", multiline},
                                             {"sparse_infill_strategy", strategy},
                                             {"layer_height", 0.3}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape reference = shape_for("default");
    REQUIRE(reference.point_count > 0);
    CHECK(shape_for("crossing").sequence == reference.sequence);
    CHECK(shape_for("non_crossing").sequence == reference.sequence);
}

TEST_CASE("Multiline infill of an object matches the infill of a larger object with the same center", "[Fill]")
{
    const InfillPattern pattern   = GENERATE(ipGrid, ipTriangles, ipStars, ipCubic, ipQuarterCubic);
    const int           multiline = GENERATE(2, 3);
    // A square with cells as large as itself, whose corners are as far out as the object bounding box
    // reaches, and a strip with small cells, whose extents change with every layer orientation.
    const auto [half, density] = GENERATE(table<Vec2d, float>({ { Vec2d(20., 20.), 0.15f }, { Vec2d(60., 4.), 0.35f } }));
    CAPTURE(pattern, multiline, half.x(), half.y(), density);

    // Off the origin; the same center gives both objects the same pattern.
    auto rectangle = [](const Vec2d &half) {
        const Vec2d center(100., 60.);
        return ExPolygon{ Points{ Point::new_scale(center.x() - half.x(), center.y() - half.y()),
                                  Point::new_scale(center.x() + half.x(), center.y() - half.y()),
                                  Point::new_scale(center.x() + half.x(), center.y() + half.y()),
                                  Point::new_scale(center.x() - half.x(), center.y() + half.y()) } };
    };
    const ExPolygon object = rectangle(half);
    const ExPolygon larger = rectangle(half + Vec2d(10., 10.));
    auto fill = [pattern, multiline, density = density](const ExPolygon &region, size_t layer_id) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing     = 0.45;
        filler->angle       = float(M_PI / 7.);
        filler->fixed_angle = true;
        filler->layer_id    = layer_id;
        filler->z           = 0.2 * double(layer_id + 1);
        filler->set_bounding_box(get_extents(region.contour));

        FillParams params;
        params.density           = density;
        params.multiline         = multiline;
        params.dont_adjust       = true;
        Surface surface(stInternal, region);
        return filler->fill_surface(&surface, params);
    };
    // Away from the boundary of the object, where both are clipped and connected the same way.
    const Polygons inner = shrink(to_polygons(object), scale_(1.));
    auto farthest = [&inner](const Polylines &from, const Polylines &to) {
        const AABBTreeLines::LinesDistancer<Line> tree(to_lines(to));
        double distance = 0.;
        for (const Polyline &path : intersection_pl(from, inner))
            for (const Point &point : path.equally_spaced_points(scale_(0.2)))
                distance = std::max(distance, tree.distance_from_lines<false>(point));
        return unscale<double>(distance);
    };

    // Both layer orientations of Grid, all three of the triangular family.
    for (size_t layer_id = 0; layer_id < 3; ++layer_id) {
        CAPTURE(layer_id);
        const Polylines walls = fill(object, layer_id);
        REQUIRE_FALSE(walls.empty());
        CHECK(get_intersections(to_lines(walls)).empty());
        const Polylines reference = fill(larger, layer_id);
        CHECK(farthest(reference, walls) < 0.01);
        CHECK(farthest(walls, reference) < 0.01);
    }
}

TEST_CASE("Gyroid infill of an object matches the infill of a larger object with the same center", "[Fill]")
{
    const bool   optimized = GENERATE(false, true);
    const int    multiline = GENERATE(1, 2);
    const float  density   = GENERATE(0.05f, 0.2f);
    const double spacing   = 0.45;
    CAPTURE(optimized, multiline, density);

    auto circle = [](double radius) {
        Polygon contour = make_circle_num_segments(scale_(radius), 120);
        contour.translate(Point::new_scale(100., 60.));
        return ExPolygon(std::move(contour));
    };
    const ExPolygon object = circle(20.);
    const ExPolygon larger = circle(30.);
    auto fill = [optimized, multiline, density, spacing](const ExPolygon &region, double z) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(ipGyroid));
        filler->spacing = spacing;
        filler->angle   = float(M_PI / 7.);
        filler->z       = z;

        FillParams params;
        params.density          = density;
        params.multiline        = multiline;
        params.gyroid_optimized = optimized;
        params.dont_adjust      = true;
        Surface surface(stInternal, region);
        return filler->fill_surface(&surface, params);
    };
    // Away from the boundary of the object, where both are clipped and connected the same way.
    const Polygons inner = shrink(to_polygons(object), scale_(1.));
    auto farthest = [&inner](const Polylines &from, const Polylines &to) {
        const AABBTreeLines::LinesDistancer<Line> tree(to_lines(to));
        double distance = 0.;
        for (const Polyline &path : intersection_pl(from, inner))
            for (const Point &point : path.equally_spaced_points(scale_(0.2)))
                distance = std::max(distance, tree.distance_from_lines<false>(point));
        return unscale<double>(distance);
    };

    // Marching squares simplifies rings that start elsewhere in each object.
    const double tolerance = optimized ? SPARSE_INFILL_RESOLUTION + 0.01 : 0.01;
    // Half a z period of the waves, through both switches between horizontal and vertical waves.
    const double wave_distance = spacing * multiline / (density * FillGyroid::DensityAdjust);
    for (int step = 0; step <= 8; ++step) {
        const double z = wave_distance * M_PI * step / 8.;
        CAPTURE(z);
        const Polylines paths = fill(object, z);
        REQUIRE_FALSE(paths.empty());
        const Polylines reference = fill(larger, z);
        CHECK(farthest(reference, paths) < tolerance);
        CHECK(farthest(paths, reference) < tolerance);
    }
}

TEST_CASE("Hilbert curve sparse infill lines up across layers of different sizes", "[Fill]")
{
    // A 40mm square up to 5mm, with a 12mm square off its center on top of it up to 10mm, so the
    // two islands neither share a corner nor need the same size of curve.
    TriangleMesh step = make_cube(40, 40, 5);
    TriangleMesh top  = make_cube(12, 12, 5);
    top.translate(4, 4, 5);
    step.merge(top);
    Print print;
    Slic3r::Test::init_and_process_print({std::move(step)}, print,
                                        {{"sparse_infill_pattern", "hilbertcurve"},
                                         {"sparse_infill_density", "25%"},
                                         {"top_shell_layers", 0},
                                         {"bottom_shell_layers", 0},
                                         {"top_shell_thickness", 0},
                                         {"bottom_shell_thickness", 0},
                                         {"layer_height", 0.2},
                                         {"initial_layer_print_height", 0.2},
                                         {"resolution", 0.012}});

    const PrintObject &object = *print.objects().front();
    // 10mm at 0.2mm.
    REQUIRE(object.layers().size() == 50);
    const Layer    &lower = *object.get_layer(12); // 2.4mm to 2.6mm
    const Layer    &upper = *object.get_layer(37); // 7.4mm to 7.6mm
    const Polylines below = layer_paths(lower, erInternalInfill);
    REQUIRE_FALSE(below.empty());
    const AABBTreeLines::LinesDistancer<Line> below_tree(to_lines(below));

    // Away from the perimeters, where the curve is cut and joined differently on each layer.
    const Polylines above = intersection_pl(layer_paths(upper, erInternalInfill), shrink(to_polygons(upper.lslices), scale_(2.)));
    REQUIRE_FALSE(above.empty());
    double max_distance = 0.;
    for (const Polyline &path : above)
        for (const Point &point : path.equally_spaced_points(scale_(0.25)))
            max_distance = std::max(max_distance, below_tree.distance_from_lines<false>(point));
    CHECK(unscale<double>(max_distance) <= 0.012);
}

TEST_CASE("Multiline infill keeps its lines parallel around a corner", "[Fill]")
{
    // A left turn by 135 degrees, drawn as two lines half of the 0.4 mm spacing to each side of it.
    const double turn = 0.75 * PI;
    Polylines paths{ Polyline{ Point::new_scale(0., 0.), Point::new_scale(10., 0.),
                               Point::new_scale(10. + 10. * std::cos(turn), 10. * std::sin(turn)) } };
    FillParams params;
    params.multiline = 2;
    multiline_fill(paths, params, 0.4f);
    REQUIRE(paths.size() == 1);

    // The outer line turns at the miter point, where the lines 0.2 mm out from both legs meet.
    const Point miter = Point::new_scale(10. + 0.2 * std::tan(0.5 * turn), -0.2);
    double nearest = std::numeric_limits<double>::max();
    for (const Point &point : paths.front().points)
        nearest = std::min(nearest, (point - miter).cast<double>().norm());
    REQUIRE(nearest < scaled<double>(0.001));
    // The round ends are flattened to a fraction of the offset rather than to the integer grid.
    REQUIRE(paths.front().size() < 100);
}

TEST_CASE("Multiline lateral infill prints overlapping walls as one wall without gaps", "[Fill]")
{
    const InfillPattern pattern   = GENERATE(ipLateralLattice, ipLateralHoneycomb);
    const int           multiline = GENERATE(2, 3);
    CAPTURE(pattern, multiline);
    const double    spacing = 0.45;
    const ExPolygon square{ Points{ Point::new_scale(0., 0.), Point::new_scale(40., 0.), Point::new_scale(40., 40.), Point::new_scale(0., 40.) } };
    // Away from the boundary, where the lines are connected.
    const Polygons inner = shrink(to_polygons(square), scale_(3.));

    // The walls of the two directions of both patterns slide over each other with z.
    for (size_t layer_id = 0; layer_id < 60; ++layer_id) {
        const double z = 0.2 * double(layer_id + 1);
        CAPTURE(z);
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing     = spacing;
        filler->angle       = 0.f;
        filler->fixed_angle = true;
        filler->layer_id    = layer_id;
        filler->z           = z;

        FillParams params;
        params.pattern                 = pattern;
        params.density                 = 0.3f;
        params.multiline               = multiline;
        params.lateral_lattice_angle_1 = -45.;
        params.lateral_lattice_angle_2 = 45.;
        params.infill_overhang_angle   = 60.f;
        params.dont_adjust             = true;
        Surface surface(stInternal, square);
        // The lines run along y.
        std::vector<double> xs;
        for (const Polyline &line : intersection_pl(filler->fill_surface(&surface, params), inner)) {
            REQUIRE(std::abs(line.first_point().x() - line.last_point().x()) < scale_(0.001));
            xs.push_back(unscale<double>(line.first_point().x() + line.last_point().x()) / 2.);
        }
        std::sort(xs.begin(), xs.end());

        // No line is closer than spacing to the next, and the lines spacing apart make up walls.
        std::vector<size_t> wall_lines{ 1 };
        for (size_t i = 1; i < xs.size(); ++i) {
            const double gap = xs[i] - xs[i - 1];
            CHECK(gap > spacing - 0.001);
            if (gap < spacing + 0.001)
                ++wall_lines.back();
            else
                wall_lines.push_back(1);
        }
        // Not one is thinner than a single wall, but the ones cut by the inner square.
        REQUIRE(wall_lines.size() > 2);
        for (size_t i = 1; i + 1 < wall_lines.size(); ++i)
            CHECK(wall_lines[i] >= size_t(multiline));
    }
}

TEST_CASE("Multiline cubic infill follows the cubic lines without crossing itself", "[Fill]")
{
    const std::string pattern = GENERATE("cubic", "quartercubic");
    const int    multiline = GENERATE(2, 3);
    const double spacing   = 0.45;
    const double density   = GENERATE(0.1, 0.3, 0.6);
    const double wall      = multiline * spacing;
    CAPTURE(pattern, multiline, density);

    const ExPolygon region{ Slic3r::Points{ Point::new_scale(0., 0.), Point::new_scale(40., 0.),
                                            Point::new_scale(40., 40.), Point::new_scale(0., 40.) } };
    auto fill = [&region, &pattern, spacing](int lines, double density, size_t layer_id, double z) {
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type(pattern));
        filler->spacing  = spacing;
        filler->angle    = float(M_PI / 7.);
        filler->layer_id = layer_id;
        filler->z        = z;

        FillParams params;
        params.density           = float(density);
        params.multiline         = lines;
        params.dont_adjust       = true;
        params.anchor_length_max = 0.f; // The bare pattern, without connections along the boundary.
        Slic3r::Surface surface(stInternal, region);
        return filler->fill_surface(&surface, params);
    };
    // Away from the boundary, where a line is clipped earlier than the side of its wall.
    const Polygons inner = shrink(to_polygons(region), scale_(3.));
    auto farthest = [&inner](const Polylines &from, const Polylines &to) {
        const AABBTreeLines::LinesDistancer<Line> tree(to_lines(to));
        double distance = 0.;
        for (const Polyline &path : intersection_pl(from, inner))
            for (const Point &point : path.equally_spaced_points(scale_(0.2)))
                distance = std::max(distance, tree.distance_from_lines<false>(point));
        return unscale<double>(distance);
    };

    // The closest two different paths come, up to a line spacing.
    auto closest_paths = [&inner, spacing](const Polylines &paths) {
        Lines               lines;
        std::vector<size_t> owner;
        for (size_t i = 0; i < paths.size(); ++i)
            for (const Line &line : paths[i].lines()) {
                lines.emplace_back(line);
                owner.emplace_back(i);
            }
        const AABBTreeLines::LinesDistancer<Line> tree(lines);
        double closest = spacing;
        for (size_t i = 0; i < paths.size(); ++i)
            for (const Polyline &piece : intersection_pl(paths[i], inner))
                for (const Point &point : piece.equally_spaced_points(scale_(0.1)))
                    for (size_t k : tree.all_lines_in_radius(point, scale_(spacing)))
                        if (owner[k] != i)
                            closest = std::min(closest, unscale<double>(lines[k].distance_to(point)));
        return closest;
    };

    // One z period of the pattern: sqrt(2) / 3 of the 3 * wall / density line spacing of Cubic, sqrt(2) of the
    // 4 * wall / density line spacing of Quarter Cubic.
    const double z_period = std::sqrt(2.) * wall / density * (pattern == "cubic" ? 1. : 4.);
    const size_t layers   = 30;
    for (size_t layer_id = 0; layer_id < layers; ++layer_id) {
        const double z = z_period * (layer_id + 0.5) / layers;
        CAPTURE(layer_id, z);
        const Polylines walls = fill(multiline, density, layer_id, z);
        REQUIRE_FALSE(walls.empty());
        CHECK(get_intersections(to_lines(walls)).empty());
        // Long paths running out to the boundary, not loops around the cells.
        CHECK(std::none_of(walls.begin(), walls.end(), [](const Polyline &path) { return path.first_point() == path.last_point(); }));
        // Neighbouring lines stay a line spacing apart, also where two walls touch. Cubic comes a little closer when dense.
        CHECK(closest_paths(walls) > (pattern == "cubic" ? 0.9 : 0.99) * spacing);

        // Single lines at the same spacing: the walls are drawn along them.
        const Polylines lines = fill(1, density / multiline, layer_id, z);
        REQUIRE_FALSE(lines.empty());
        CHECK(farthest(lines, walls) < 0.5 * wall);
        CHECK(farthest(walls, lines) < 1.5 * wall);
    }
}

TEST_CASE("Multiline quarter cubic infill keeps parallel lines together like the single line pattern", "[Fill]")
{
    const int    multiline = GENERATE(2, 3);
    const size_t layer_id  = GENERATE(0, 1);
    const double spacing   = 0.45;
    const double density   = 0.2;
    const double wall      = multiline * spacing;
    const double period    = 4. * wall / density;
    // The z where a pair of parallel lines is at its closest, with the middle of the pair and of the lines running along it.
    // The second pair of lines is 0.7071 of a period behind the first in z / sqrt(2).
    const auto [phase, along_x, across, along] = GENERATE_COPY(table<double, bool, double, double>({ { 0., true, 0., 0.5 * period },
                                                                                                     { 0.5, true, 0.5 * period, 0.5 * period },
                                                                                                     { 1. - std::sqrt(0.5), false, 0., 0.5 * period },
                                                                                                     { 1.5 - std::sqrt(0.5), false, 0.5 * period, 0.5 * period } }));
    CAPTURE(multiline, layer_id, phase);

    const ExPolygon region{ Slic3r::Points{ Point::new_scale(-60., -60.), Point::new_scale(60., -60.),
                                            Point::new_scale(60., 60.), Point::new_scale(-60., 60.) } };
    std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type(ipQuarterCubic));
    filler->spacing  = spacing;
    filler->angle    = float(-M_PI / 2.); // The lines run along x and y.
    filler->layer_id = layer_id;
    filler->z        = std::sqrt(2.) * (phase + 0.001) * period;

    FillParams params;
    params.pattern           = ipQuarterCubic;
    params.density           = float(density);
    params.multiline         = multiline;
    params.dont_adjust       = true;
    params.anchor_length_max = 0.f; // The bare pattern, without connections along the boundary.
    Slic3r::Surface surface(stInternal, region);
    const Polylines paths = filler->fill_surface(&surface, params);
    REQUIRE_FALSE(paths.empty());

    // Across the pair, away from any crossing: the lines of both walls, a line spacing apart with no gap in the middle.
    auto probe_point = [along_x = along_x, along = along](double position) {
        return along_x ? Point::new_scale(position, along) : Point::new_scale(along, position);
    };
    const Line probe(probe_point(across - 2. * wall), probe_point(across + 2. * wall));
    std::vector<double> positions;
    for (const Polyline &path : paths)
        for (const Line &line : path.lines())
            if (Point hit; probe.intersection(line, &hit))
                positions.emplace_back(unscale<double>(along_x ? hit.x() : hit.y()));
    std::sort(positions.begin(), positions.end());
    REQUIRE(positions.size() == size_t(2 * multiline));
    for (size_t i = 1; i < positions.size(); ++i)
        CHECK_THAT(positions[i] - positions[i - 1], Catch::Matchers::WithinAbs(spacing, 0.01));
}

TEST_CASE("Multiline adaptive cubic infill keeps its lines apart without closing them around the cells", "[Fill]")
{
    const std::string pattern   = GENERATE("adaptivecubic", "supportcubic");
    const int         multiline = GENERATE(2, 3);
    CAPTURE(pattern, multiline);

    // A sphere refines the octree all around, so the finer lines end on the coarser ones at every layer.
    TriangleMesh sphere = make_sphere(15., PI / 36.);
    Print print;
    Slic3r::Test::init_and_process_print({sphere}, print,
                                        {{"sparse_infill_pattern", pattern},
                                         {"sparse_infill_density", "40%"},
                                         {"fill_multiline", multiline},
                                         {"infill_anchor", 0},
                                         {"infill_anchor_max", 0},
                                         {"layer_height", 0.3}});

    size_t paths = 0, loops = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        Polylines printed;
        Polygons  sparse;
        double    spacing = 0.;
        for (const LayerRegion *region : layer->regions()) {
            for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                if (entity->role() == erInternalInfill)
                    entity->collect_polylines(printed);
            for (const Surface &surface : region->fill_surfaces.surfaces)
                if (surface.surface_type == stInternal)
                    append(sparse, shrink(to_polygons(surface.expolygon), scale_(1.)));
            spacing = region->flow(frInfill).spacing();
        }
        if (printed.empty())
            continue;
        CAPTURE(layer->print_z);
        paths += printed.size();
        loops += std::count_if(printed.begin(), printed.end(), [](const Polyline &pl) { return pl.first_point() == pl.last_point(); });
        CHECK(get_intersections(to_lines(printed)).empty());

        // Neighbouring lines stay a line spacing apart, less the overlap of a line end with the wall it stops on.
        // Pieces of one line that meet end to end are one line.
        std::vector<size_t> line_of(printed.size());
        std::iota(line_of.begin(), line_of.end(), 0);
        std::function<size_t(size_t)> find = [&](size_t i) { return line_of[i] == i ? i : line_of[i] = find(line_of[i]); };
        for (size_t i = 0; i < printed.size(); ++i)
            for (size_t j = i + 1; j < printed.size(); ++j)
                for (const Point &a : { printed[i].first_point(), printed[i].last_point() })
                    for (const Point &b : { printed[j].first_point(), printed[j].last_point() })
                        if ((a - b).cast<double>().norm() < SCALED_EPSILON)
                            line_of[find(i)] = find(j);
        Lines               lines;
        std::vector<size_t> owner;
        for (size_t i = 0; i < printed.size(); ++i)
            for (const Line &line : printed[i].lines()) {
                lines.push_back(line);
                owner.push_back(find(i));
            }
        AABBTreeLines::LinesDistancer<Line> tree(lines);
        double closest = spacing;
        for (size_t i = 0; i < printed.size(); ++i)
            for (const Point &p : printed[i].equally_spaced_points(scale_(0.1)))
                if (contains(sparse, p))
                    for (size_t k : tree.all_lines_in_radius(p, scale_(spacing)))
                        if (owner[k] != find(i))
                            closest = std::min(closest, unscale<double>(lines[k].distance_to(p)));
        CHECK(closest > 0.45 * spacing);
    }
    REQUIRE(paths > 0);
    // The lines run on through the cells instead of each cell getting its own loops.
    CHECK(loops < paths / 4);
}

TEST_CASE("Multiline adaptive cubic paths touch where they bounce off each other", "[Fill]")
{
    const int    sweep = GENERATE(0, 1, 2);
    // Offset of the third family in walls, so the three meet in points or in small triangles.
    const double shift = GENERATE(0., 0.1, 0.5, 1., 2.5, -0.5, -1.);
    // Like finer octree lines ending on coarser ones, the 60 degree lines may start on the horizontal line through 0.
    const bool   starting = GENERATE(false, true);
    CAPTURE(sweep, shift, starting);

    const double d1 = scale_(0.8), pitch = scale_(8.), inner = scale_(12.);
    Lines        lines;
    for (int k = 0; k < 3; ++k) {
        const Vec2d dir(std::cos(k * M_PI / 3.), std::sin(k * M_PI / 3.)), normal(-dir.y(), dir.x());
        for (int i = -6; i <= 6; ++i) {
            const Vec2d  mid   = (i * pitch + (k == 2 ? shift * d1 : 0.)) * normal;
            const double start = k == 1 && starting ? -mid.y() / dir.y() : -10. * pitch;
            lines.emplace_back((mid + start * dir).cast<coord_t>(), (mid + 10. * pitch * dir).cast<coord_t>());
        }
    }
    const Polylines paths = FillAdaptive::multiline_paths(lines, d1, 0., sweep, BoundingBox(Point::new_scale(-20., -20.), Point::new_scale(20., 20.)));
    REQUIRE_FALSE(paths.empty());
    CHECK(get_intersections(to_lines(paths)).empty());

    Lines               pieces;
    std::vector<size_t> owner;
    for (size_t i = 0; i < paths.size(); ++i)
        for (const Line &line : paths[i].lines()) {
            pieces.push_back(line);
            owner.push_back(i);
        }
    AABBTreeLines::LinesDistancer<Line> tree(pieces);
    auto clearance = [&](size_t i) {
        const Line &a        = pieces[i];
        double      distance = std::numeric_limits<double>::max();
        for (size_t j : tree.all_lines_in_radius(a.midpoint(), 0.5 * a.length() + 2. * d1))
            if (owner[j] != owner[i]) {
                const Line &b = pieces[j];
                distance      = std::min({ distance, a.distance_to(b.a), a.distance_to(b.b), b.distance_to(a.a), b.distance_to(a.b) });
            }
        return distance;
    };
    auto inside = [inner](const Point &p) { return std::abs(p.x()) < inner && std::abs(p.y()) < inner; };

    double closest = std::numeric_limits<double>::max();
    for (size_t i = 0; i < pieces.size(); ++i)
        if (inside(pieces[i].midpoint()))
            closest = std::min(closest, clearance(i));
    CHECK(closest > 0.99 * d1);

    // Each path at a crossing touches another one there, none stops short of it.
    double widest = 0.;
    for (size_t i = 0; i < lines.size(); ++i)
        for (size_t j = i + 1; j < lines.size(); ++j)
            if (Point crossing; line_alg::intersection(lines[i], lines[j], &crossing) && inside(crossing)) {
                std::map<size_t, double> at;
                for (size_t k : tree.all_lines_in_radius(crossing, 1.2 * d1))
                    at.emplace(owner[k], std::numeric_limits<double>::max());
                for (size_t k : tree.all_lines_in_radius(crossing, 2. * d1))
                    if (auto it = at.find(owner[k]); it != at.end())
                        it->second = std::min(it->second, clearance(k));
                for (const auto &path : at)
                    widest = std::max(widest, path.second);
            }
    CHECK(widest < 1.02 * d1);
}

TEST_CASE("Multiline adaptive cubic paths reach the line they end on when another path ends on them", "[Fill]")
{
    const int    sweep = GENERATE(0, 1, 2);
    // Where the 120 degree line starts on the horizontal one, in walls from the 60 degree line.
    const double start = GENERATE(0.3, 0.6, 1., 2.);
    CAPTURE(sweep, start);

    const double d1 = scale_(0.8), overlap = 0.1 * d1, length = scale_(30.);
    const Vec2d  diagonal(0.5, 0.5 * std::sqrt(3.)), horizontal(1., 0.), steep(-0.5, 0.5 * std::sqrt(3.));
    const Vec2d  on_horizontal = start * d1 * horizontal;
    const Lines  lines{ Line((-length * diagonal).cast<coord_t>(), (length * diagonal).cast<coord_t>()),
                        Line(Point(0, 0), (length * horizontal).cast<coord_t>()),
                        Line(on_horizontal.cast<coord_t>(), (on_horizontal - length * steep).cast<coord_t>()) };
    const Polylines paths = FillAdaptive::multiline_paths(lines, d1, overlap, sweep, BoundingBox(Point::new_scale(-40., -40.), Point::new_scale(40., 40.)));

    // The end of the path along each line nearest to where that line starts.
    auto end_along = [&paths](const Line &line) {
        for (const Polyline &path : paths)
            if (line.distance_to(path.first_point()) < SCALED_EPSILON && line.distance_to(path.last_point()) < SCALED_EPSILON)
                return (path.first_point() - line.a).cast<double>().norm() < (path.last_point() - line.a).cast<double>().norm() ? path.first_point() : path.last_point();
        return Point(std::numeric_limits<coord_t>::max(), 0);
    };
    const Point horizontal_end = end_along(lines[1]), steep_end = end_along(lines[2]);
    REQUIRE(horizontal_end.x() != std::numeric_limits<coord_t>::max());
    REQUIRE(steep_end.x() != std::numeric_limits<coord_t>::max());
    // Both reach the overlap into the wall of the path they stop at, none stops short of it.
    CHECK_THAT(line_alg::distance_to_infinite(lines[0], horizontal_end) / d1, Catch::Matchers::WithinAbs(0.9, 0.01));
    CHECK(lines[1].distance_to(steep_end) / d1 < 0.91);
    CHECK(get_intersections(to_lines(paths)).empty());
}

TEST_CASE("3D honeycomb infill rounds its octahedral waves with the smooth factor", "[Fill]")
{
    auto shape_for = [](const std::string &smooth_factor) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "3dhoneycomb"},
                                             {"sparse_infill_density", "20%"},
                                             {"sparse_infill_smooth_factor", smooth_factor},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");

    REQUIRE(sharp.point_count > 0);
    REQUIRE(smooth.point_count > sharp.point_count);
    REQUIRE(smooth.sharp_turns < sharp.sharp_turns);
    REQUIRE(smooth.length < sharp.length);
}

TEST_CASE("Smoothed concentric infill stays inside the fill region", "[Fill][Regression]")
{
    // The concentric loops are offsets of the fill region and are never clipped to it, so a corner
    // rounded across its boundary ends up in a hole or over a wall. Rounding cuts toward the inside of
    // the turn, which leaves the region at every corner of a hole, and in a region thinner than the
    // curve even at a corner turning inwards.
    const bool  thin_region = GENERATE(false, true);
    ExPolygon   region;
    if (thin_region) {
        // An L of two 1.2mm wide arms: cutting the corner they meet at crosses both of them.
        region = ExPolygon{ Slic3r::Points{
            Point::new_scale(0., 0.), Point::new_scale(20., 0.), Point::new_scale(20., 1.2),
            Point::new_scale(1.2, 1.2), Point::new_scale(1.2, 20.), Point::new_scale(0., 20.) } };
    } else {
        region = ExPolygon{ Slic3r::Points{ Point::new_scale(0., 0.), Point::new_scale(50., 0.),
                                            Point::new_scale(50., 50.), Point::new_scale(0., 50.) },
                            Slic3r::Points{ Point::new_scale(30., 20.), Point::new_scale(30., 30.),
                                            Point::new_scale(20., 30.), Point::new_scale(20., 20.) } };
    }
    CAPTURE(thin_region);

    auto fill = [&region](double smooth_factor) {
        std::unique_ptr<Slic3r::Fill> filler(Slic3r::Fill::new_from_type("concentric"));
        filler->spacing = 0.45;

        FillParams params;
        params.density       = 0.1f;
        params.dont_adjust   = true;
        params.smooth_factor = smooth_factor;

        Slic3r::Surface surface(stInternal, region);
        return filler->fill_surface(&surface, params);
    };
    auto point_count = [](const Slic3r::Polylines &polylines) {
        return std::accumulate(polylines.begin(), polylines.end(), size_t(0),
                               [](size_t count, const Polyline &polyline) { return count + polyline.size(); });
    };

    const Slic3r::Polylines sharp  = fill(0.);
    const Slic3r::Polylines smooth = fill(1.);
    REQUIRE(!sharp.empty());

    // Nothing leaves the fill region, which the unrounded loops already touch from the inside.
    const ExPolygons bounds = offset_ex(region, float(SCALED_EPSILON));
    REQUIRE(diff_pl(sharp, bounds).empty());
    REQUIRE(diff_pl(smooth, bounds).empty());
    // The corners that the region has room for are still rounded.
    if (!thin_region)
        REQUIRE(point_count(smooth) > point_count(sharp));
}

TEST_CASE("Smoothing multiline lightning infill keeps its outlines connected", "[Fill][Regression]")
{
    // With more than one line per infill wall, the branches are printed as outlines drawn around them,
    // and the outlines of branches that run close to each other merge into one. Rounding the branches
    // before those outlines are built moves them apart, which breaks the merged outlines up into
    // separate loops - many more of them, each needing its own travel move.
    // A micron change of the cube moves the loop count of a single slice by several percent, so the
    // shapes of a few nearly equal cubes are added up.
    auto shape_for = [](const std::string &smooth_factor) {
        SparseInfillShape sum;
        for (const double size : {20., 20.001, 20.002, 20.003}) {
            Print print;
            Slic3r::Test::init_and_process_print({Slic3r::Test::cube(size)}, print,
                                                {{"sparse_infill_pattern", "lightning"},
                                                 {"sparse_infill_density", "50%"},
                                                 {"fill_multiline", 2},
                                                 {"sparse_infill_smooth_factor", smooth_factor},
                                                 {"layer_height", 0.2}});
            const SparseInfillShape shape = sparse_infill_shape(print);
            sum.path_count += shape.path_count;
            sum.point_count += shape.point_count;
            sum.sharp_turns += shape.sharp_turns;
        }
        return sum;
    };

    const SparseInfillShape sharp  = shape_for("0%");
    const SparseInfillShape smooth = shape_for("100%");

    REQUIRE(sharp.path_count > 0);
    // Smoothing should leave the path count about where it was; uncapping the smoothing reach, the
    // regression this guards against, adds a quarter to a third. Outline ends next to each other are
    // joined into one path, so a few loops more or less are a larger share of the count.
    const size_t allowed_extra = sharp.path_count / 10; // 10%
    REQUIRE(smooth.path_count <= sharp.path_count + allowed_extra);
    // The outlines are still rounded.
    REQUIRE(smooth.point_count > sharp.point_count);
    REQUIRE(smooth.sharp_turns < sharp.sharp_turns);
}

// The farthest point, in mm, of the sparse infill that layer 4 hands to internal bridges as anchors from the printed sparse infill.
static double max_anchor_distance_from_printed_infill(const Print &print)
{
    const Layer &layer = *print.objects().front()->get_layer(4);
    const Polylines printed = layer_paths(layer, erInternalInfill);
    REQUIRE_FALSE(printed.empty());
    const AABBTreeLines::LinesDistancer<Line> printed_tree(to_lines(printed));

    // Orca: Exclude perimeter connections: anchoring and extrusion can trim those differently.
    const Polylines anchors = intersection_pl(layer.generate_sparse_infill_polylines_for_anchoring(nullptr, nullptr),
                                              shrink(to_polygons(layer.lslices), scale_(3.)));
    REQUIRE_FALSE(anchors.empty());
    double max_distance = 0.;
    for (const Polyline &path : anchors)
        for (const Point &point : path.equally_spaced_points(scale_(0.25)))
            max_distance = std::max(max_distance, printed_tree.distance_from_lines<false>(point));
    return unscale<double>(max_distance);
}

TEST_CASE("Sparse plane-path anchors match the printed infill", "[Fill][InternalBridge][Regression]")
{
    // Orca: Compare generated anchors with actual extrusion across plane-path patterns,
    // smoothing, multiline and rotations; an origin shift must not pass as valid support.
    const std::string pattern = GENERATE("hilbertcurve", "octagramspiral", "archimedeanchords");
    const std::string smoothing = GENERATE("0%", "100%");
    const int multiline = GENERATE(1, 2);
    const bool rotated = GENERATE(false, true);
    const bool separated = GENERATE(false, true);
    CAPTURE(pattern, smoothing, multiline, rotated, separated);

    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "15%"},
                                   {"sparse_infill_smooth_factor", smoothing},
                                   {"fill_multiline", multiline},
                                   {"infill_direction", 45},
                                   {"sparse_infill_rotate_template", rotated ? "0,25,50" : ""},
                                   {"align_infill_direction_to_model", rotated},
                                   {"separated_infills", separated},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"top_shell_thickness", 0},
                                   {"bottom_shell_thickness", 0},
                                   {"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2},
                                   {"resolution", 0.012}});
    Print print;
    Model model;
    TriangleMesh mesh = make_cube(30, 24, 1);
    if (separated) {
        // Orca: Two disconnected bodies in one object must each use their own infill origin.
        TriangleMesh second = make_cube(30, 24, 1);
        second.translate(50, 0, 0);
        mesh.merge(second);
    }
    Slic3r::Test::init_print({mesh}, print, model, config, nullptr, false);
    if (rotated) {
        model.objects.front()->instances.front()->set_rotation(Vec3d(0., 0., Geometry::deg2rad(23.)));
        print.apply(model, config);
    }
    print.process();

    // Orca: Allow only the configured simplification tolerance; infill-scale offsets
    // would hide anchors that no longer coincide with printed lines.
    CHECK(max_anchor_distance_from_printed_infill(print) <= config.opt_float("resolution"));
}

TEST_CASE("Sparse infill anchors follow the XY shift of the rotation template", "[Fill][InternalBridge][Regression]")
{
    // The shift moves the printed infill of every pattern, not only the plane-path ones.
    const std::string pattern = GENERATE("rectilinear", "hilbertcurve", "archimedeanchords");
    CAPTURE(pattern);

    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "15%"},
                                   {"sparse_infill_rotate_template", "0X1.3Y0.7"},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"top_shell_thickness", 0},
                                   {"bottom_shell_thickness", 0},
                                   {"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2},
                                   {"resolution", 0.012}});
    Print print;
    Model model;
    Slic3r::Test::init_print({make_cube(30, 24, 1)}, print, model, config, nullptr, false);
    print.process();

    CHECK(max_anchor_distance_from_printed_infill(print) <= config.opt_float("resolution"));
}

TEST_CASE("Printed sparse infill moves by the XY shift of the rotation template", "[Fill][RotateTemplate]")
{
    const std::string pattern = GENERATE("rectilinear", "archimedeanchords");
    CAPTURE(pattern);
    const Point shift = Point::new_scale(1.3, 0.7);

    // The sparse infill of layer 4, at least margin mm away from the walls.
    auto interior_infill = [&pattern](const std::string &rotate_template, double margin) {
        auto config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                       {"sparse_infill_density", "15%"},
                                       {"sparse_infill_rotate_template", rotate_template},
                                       {"top_shell_layers", 0},
                                       {"bottom_shell_layers", 0},
                                       {"top_shell_thickness", 0},
                                       {"bottom_shell_thickness", 0},
                                       {"layer_height", 0.2},
                                       {"initial_layer_print_height", 0.2}});
        Print print;
        Model model;
        Slic3r::Test::init_print({make_cube(30, 24, 1)}, print, model, config, nullptr, false);
        print.process();
        const Layer &layer = *print.objects().front()->get_layer(4);
        return intersection_pl(layer_paths(layer, erInternalInfill), shrink(to_polygons(layer.lslices), scale_(margin)));
    };
    // The unshifted infill reaches further, so the shifted infill still lands on it after moving back.
    const Polylines plain   = interior_infill("0", 1.);
    const Polylines shifted = interior_infill("0X1.3Y0.7", 3.);
    REQUIRE_FALSE(plain.empty());
    REQUIRE_FALSE(shifted.empty());

    const AABBTreeLines::LinesDistancer<Line> plain_tree(to_lines(plain));
    double off_plain = 0.;
    double off_moved = 0.;
    for (const Polyline &path : shifted)
        for (const Point &point : path.equally_spaced_points(scale_(0.25))) {
            off_plain = std::max(off_plain, plain_tree.distance_from_lines<false>(point));
            off_moved = std::max(off_moved, plain_tree.distance_from_lines<false>(Point(point - shift)));
        }
    // The shift moves the lines, and moving them back puts them on the unshifted infill.
    CHECK(unscale<double>(off_plain) > 0.3);
    CHECK(unscale<double>(off_moved) <= 0.025);
}

TEST_CASE("Rotation template spacing unit moves the infill by whole lines", "[Fill][RotateTemplate]")
{
    const std::string multiline = GENERATE("1", "2");
    CAPTURE(multiline);
    // The Y of the sparse infill lines along X on layer 2.
    auto line_positions = [&](const std::string &rotate_template) {
        auto config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"sparse_infill_pattern", "alignedrectilinear"},
                                       {"sparse_infill_density", "15%"},
                                       {"sparse_infill_line_width", "0.45"},
                                       {"fill_multiline", multiline},
                                       {"sparse_infill_rotate_template", rotate_template},
                                       {"top_shell_layers", 0},
                                       {"bottom_shell_layers", 0},
                                       {"top_shell_thickness", 0},
                                       {"bottom_shell_thickness", 0},
                                       {"layer_height", 0.2},
                                       {"initial_layer_print_height", 0.2}});
        Print print;
        Model model;
        Slic3r::Test::init_print({make_cube(40, 40, 1)}, print, model, config, nullptr, false);
        print.process();
        std::vector<double> positions;
        for (const Polyline &path : layer_paths(*print.objects().front()->get_layer(2), erInternalInfill))
            for (const Line &line : path.lines())
                if (std::abs(line.a.y() - line.b.y()) < SCALED_EPSILON && line.length() > scale_(5.))
                    positions.push_back(unscale<double>(line.a.y()));
        return positions;
    };
    const std::vector<double> plain   = line_positions("0");
    const std::vector<double> shifted = line_positions("0Y1@");
    REQUIRE_FALSE(plain.empty());
    REQUIRE_FALSE(shifted.empty());
    size_t compared = 0;
    for (double y : shifted) {
        // The lines next to the walls may be clipped in only one of the two.
        if (std::abs(y) > 15.)
            continue;
        double distance = std::numeric_limits<double>::max();
        for (double plain_y : plain)
            distance = std::min(distance, std::abs(y - plain_y));
        CAPTURE(y);
        CHECK_THAT(distance, Catch::Matchers::WithinAbs(0., 0.01));
        ++compared;
    }
    CHECK(compared > 3);
}

TEST_CASE("Rotation template line width units follow a percent or automatic line width", "[Fill][RotateTemplate]")
{
    // The sparse infill lines of layer 2, all along X, sorted by Y.
    auto line_positions = [](const std::string &line_width, const std::string &rotate_template) {
        auto config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"sparse_infill_pattern", "alignedrectilinear"},
                                       {"sparse_infill_density", "15%"},
                                       {"sparse_infill_line_width", line_width},
                                       {"line_width", "0.45"},
                                       {"nozzle_diameter", "0.4"},
                                       {"sparse_infill_rotate_template", rotate_template},
                                       {"top_shell_layers", 0},
                                       {"bottom_shell_layers", 0},
                                       {"top_shell_thickness", 0},
                                       {"bottom_shell_thickness", 0},
                                       {"layer_height", 0.2},
                                       {"initial_layer_print_height", 0.2}});
        Print print;
        Model model;
        Slic3r::Test::init_print({make_cube(30, 30, 1)}, print, model, config, nullptr, false);
        print.process();
        std::vector<double> positions;
        for (const Polyline &path : layer_paths(*print.objects().front()->get_layer(2), erInternalInfill))
            for (const Line &line : path.lines())
                if (std::abs(line.a.y() - line.b.y()) < SCALED_EPSILON && line.length() > scale_(15.))
                    positions.push_back(unscale<double>(line.a.y()));
        std::sort(positions.begin(), positions.end());
        return positions;
    };
    // 0 takes the 0.45mm of line_width.
    const auto [line_width, width_mm] = GENERATE(table<std::string, double>({{"0.45", 0.45}, {"112.5%", 0.45}, {"0", 0.45}}));
    CAPTURE(line_width);
    const std::vector<double> in_widths = line_positions(line_width, "0Y1.3&");
    const std::vector<double> in_mm     = line_positions(line_width, "0Y" + std::to_string(1.3 * width_mm));
    const std::vector<double> unshifted = line_positions(line_width, "0");
    REQUIRE_FALSE(in_widths.empty());
    REQUIRE(in_widths.size() == in_mm.size());
    for (size_t i = 0; i < in_widths.size(); ++i)
        CHECK_THAT(in_widths[i], Catch::Matchers::WithinAbs(in_mm[i], 0.001));
    REQUIRE_FALSE(unshifted.empty());
    CHECK(std::abs(in_widths.front() - unshifted.front()) > 0.3);
}

// Orca: Slices the meshes as the parts of one object, where they are, with modifiers of their own config.
static Print &slice_parts(Print &print, DynamicPrintConfig config, const std::vector<TriangleMesh> &parts,
                          const std::vector<std::pair<TriangleMesh, DynamicPrintConfig>> &modifiers = {},
                          const std::function<void(ModelObject &)> &configure_object = {})
{
    config.set_deserialize_strict({{"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2},
                                   {"elefant_foot_compensation", 0},
                                   {"top_shell_thickness", 0},
                                   {"bottom_shell_thickness", 0}});
    Model model;
    Slic3r::Test::init_print({parts.front()}, print, model, config, nullptr, false);
    for (size_t i = 1; i < parts.size(); ++ i)
        model.objects.front()->add_volume(TriangleMesh(parts[i]), ModelVolumeType::MODEL_PART, false);
    for (const auto &[mesh, modifier_config] : modifiers)
        model.objects.front()->add_volume(TriangleMesh(mesh), ModelVolumeType::PARAMETER_MODIFIER, false)->config.apply(modifier_config);
    if (configure_object)
        configure_object(*model.objects.front());
    print.apply(model, config);
    print.process();
    return print;
}

TEST_CASE("Cosmetic relief stays within its opted-in part", "[Fill][CosmeticTopRelief]")
{
    DynamicPrintConfig config = cosmetic_relief_config(false);
    Model model;
    Print print;
    Test::init_print({make_cube(40., 30., 2.)}, print, model, config, nullptr, false);
    model.objects.front()->volumes.front()->config.set_key_value("cosmetic_top_relief", new ConfigOptionBool(true));
    TriangleMesh second = make_cube(40., 30., 2.);
    second.translate(50., 0., 0.);
    model.objects.front()->add_volume(std::move(second), ModelVolumeType::MODEL_PART, false);
    print.apply(model, config);
    print.process();
    const Layer &top = *print.objects().front()->layers().back();
    size_t treated = 0, unchanged = 0;
    for (const LayerRegion *region : top.regions()) {
        if (region->fill_surfaces.empty())
            continue;
        const BoundingBox box = get_extents(to_expolygons(region->fill_surfaces.surfaces));
        const coord_t x = box.min.x() + scale_(10.);
        const coord_t half_gap = scale_(0.04), margin = scale_(1.);
        Polygon strip(Points{{x-half_gap, box.min.y()+margin},
                             {x+half_gap, box.min.y()+margin},
                             {x+half_gap, box.max.y()-margin},
                             {x-half_gap, box.max.y()-margin}});
        const bool empty = intersection_ex(union_ex(region->fills.polygons_covered_by_width()), Polygons{strip}).empty();
        if (region->region().config().cosmetic_top_relief.value) {
            ++treated;
            CHECK(empty);
        } else {
            ++unchanged;
            CHECK_FALSE(empty);
        }
    }
    CHECK(treated == 1);
    CHECK(unchanged == 1);
}

// Orca: Two identical cubes in one mesh that never touch, so each is a body of its own.
static Print &slice_two_bodies(Print &print, const DynamicPrintConfig &config, double height)
{
    TriangleMesh mesh = make_cube(20, 20, height);
    TriangleMesh second = make_cube(20, 20, height);
    second.translate(33, 7, 0);
    mesh.merge(second);
    return slice_parts(print, config, {mesh});
}

// Orca: Counts the points sampled along both sets that the other set does not repeat.
static void count_unmatched(const Polylines &a, const Polylines &b, size_t &sampled, size_t &unmatched)
{
    const std::array<const Polylines *, 2> sets{&a, &b};
    for (size_t i = 0; i < 2; ++ i) {
        const Polylines                          &other = *sets[1 - i];
        const AABBTreeLines::LinesDistancer<Line> distancer(to_lines(other));
        for (const Polyline &path : *sets[i])
            for (const Point &point : path.equally_spaced_points(scale_(0.2))) {
                ++ sampled;
                unmatched += other.empty() || distancer.distance_from_lines<false>(point) > scale_(0.05);
            }
    }
}

// Orca: Share of the paths of a role that the other body does not repeat around its own center.
static double unmatched_between_bodies(const Print &print, ExtrusionRole role)
{
    size_t sampled = 0, unmatched = 0;
    for (const Layer *layer : print.objects().front()->layers()) {
        REQUIRE(layer->lslices.size() == 2);
        const Polylines          polylines = layer_paths(*layer, role);
        std::array<Polylines, 2> paths;
        for (size_t body = 0; body < 2; ++ body) {
            // Orca: Exclude the links along the walls, which each body may chain differently.
            paths[body] = intersection_pl(polylines, shrink(to_polygons(layer->lslices[body]), scale_(3.)));
            for (Polyline &path : paths[body])
                path.translate(-layer->lslices_bboxes[body].center());
        }
        count_unmatched(paths[0], paths[1], sampled, unmatched);
    }
    REQUIRE(sampled > 0);
    return double(unmatched) / double(sampled);
}

// Orca: Share of the paths of a role inside a bed region that two slices of the same body do not share.
static double unmatched_between_prints(const Print &a, const Print &b, ExtrusionRole role, const Polygons &region)
{
    const PrintObject &object_a = *a.objects().front(), &object_b = *b.objects().front();
    REQUIRE(object_a.layer_count() == object_b.layer_count());
    size_t sampled = 0, unmatched = 0;
    for (size_t i = 0; i < object_a.layer_count(); ++ i) {
        std::array<Polylines, 2> paths;
        for (const PrintObject *object : {&object_a, &object_b}) {
            Polylines &out = paths[object == &object_b];
            out = layer_paths(*object->get_layer(int(i)), role);
            for (Polyline &path : out)
                path.translate(object->instances().front().shift);
            out = intersection_pl(out, region);
        }
        count_unmatched(paths[0], paths[1], sampled, unmatched);
    }
    REQUIRE(sampled > 0);
    return double(unmatched) / double(sampled);
}

TEST_CASE("Separated infill centers the sparse infill of each body on itself", "[Fill][Regression]")
{
    const std::string pattern = GENERATE("line", "zigzag", "crosszag", "honeycomb", "3dhoneycomb", "crosshatch", "tpmsd", "tpmsfk", "gyroid");
    const bool separated = GENERATE(false, true);
    CAPTURE(pattern, separated);
    auto config = DynamicPrintConfig::full_print_config();
    // Orca: The Zig Zag patterns mirror each body about its own center.
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "20%"},
                                   {"symmetric_infill_y_axis", true},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"separated_infills", separated}});
    Print print;
    const double unmatched = unmatched_between_bodies(slice_two_bodies(print, config, 2.), erInternalInfill);
    // Orca: Without separation both bodies cut one object-wide pattern at different places.
    if (separated)
        CHECK(unmatched < 0.02);
    else
        CHECK(unmatched > 0.5);
}

TEST_CASE("Solid infill preserves flow when coordinate rounding does not change spacing", "[Fill][Regression]")
{
    const InfillPattern pattern = GENERATE(ipRectilinear, ipMonotonic);
    const bool adjust = GENERATE(false, true);
    const double width = adjust ? 0.37 : 0.3;
    const Flow flow(0.4f, 0.4f, 0.4f);
    Surface surface(stInternalSolid, ExPolygon(Polygon({
        Point::new_scale(0, 0), Point::new_scale(20, 0),
        Point::new_scale(20, width), Point::new_scale(0, width)})));

    std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
    filler->set_bounding_box(BoundingBox(Point::new_scale(0, 0), Point::new_scale(20, width)));
    filler->angle = 0.f;
    filler->fixed_angle = true;
    filler->spacing = flow.spacing();
    // Let a line fit even in the region narrower than its spacing.
    filler->overlap = 0.05;
    FillParams params;
    params.density = 1.f;
    params.dont_adjust = false;
    params.extrusion_role = erSolidInfill;
    params.flow = flow;

    ExtrusionEntityCollection fills;
    REQUIRE_NOTHROW(filler->fill_surface_extrusion(&surface, params, fills.entities));
    REQUIRE_FALSE(fills.entities.empty());
    if (adjust)
        CHECK(filler->spacing > flow.spacing());
    else
        CHECK_THAT(filler->spacing, Catch::Matchers::WithinAbs(flow.spacing(), 1e-10));

    const Flow fitted = flow.with_spacing(float(filler->spacing));
    size_t paths = 0;
    for_each_extrusion_path(fills, [&paths, &fitted](const ExtrusionPath &path) {
        ++paths;
        CHECK_THAT(path.width, Catch::Matchers::WithinAbs(fitted.width(), 1e-6));
    });
    CHECK(paths > 0);
}

TEST_CASE("Bridge lines narrow to fill the width of the bridge at the requested density", "[Fill][Bridge][Regression]")
{
    const InfillPattern pattern = GENERATE(ipMonotonic, ipRectilinear);
    const double        density = GENERATE(1., 1.03, 1.1, 1.13, 1.25);
    const bool          thick   = GENERATE(false, true);
    // The narrowest ones would need lines more than 20% narrower, which keep their width instead.
    const double        width   = GENERATE(0.5, 0.9, 3.1, 10., 10.26);
    // How far the ends that rest on the supports stick out on each side.
    const double        flare   = GENERATE(0., 0.04, 0.4);
    const Flow          flow    = thick ? Flow::bridging_flow(0.4f, 0.4f) : Flow(0.4f, 0.2f, 0.4f);
    CAPTURE(int(pattern), density, thick, width, flare);

    // A bridge along Y, off the center of the object.
    const double left = 7. - flare, right = 7. + width + flare;
    Surface surface(stBottomBridge, ExPolygon(Polygon({
        Point::new_scale(left, 0), Point::new_scale(right, 0), Point::new_scale(right, 0.7), Point::new_scale(7 + width, 1),
        Point::new_scale(7 + width, 29), Point::new_scale(right, 29.3), Point::new_scale(right, 30), Point::new_scale(left, 30),
        Point::new_scale(left, 29.3), Point::new_scale(7, 29), Point::new_scale(7, 1), Point::new_scale(left, 0.7)})));
    surface.bridge_angle = 0.5 * PI;

    std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
    filler->set_bounding_box(BoundingBox(Point::new_scale(0, 0), Point::new_scale(31, 30)));
    filler->angle   = 0.f;
    filler->spacing = flow.spacing();
    FillParams params;
    params.density        = float(density);
    params.dont_adjust    = true;
    params.extrusion_role = erBridgeInfill;
    params.flow           = flow;

    ExtrusionEntityCollection fills;
    filler->fill_surface_extrusion(&surface, params, fills.entities);
    const double spacing = filler->spacing;
    const Flow   fitted  = flow.with_spacing(float(spacing));
    CHECK(spacing <= flow.spacing());
    CHECK(fitted.width() >= 0.8 * flow.width());

    std::vector<double> lines;
    for_each_extrusion_path(fills, [&lines, &fitted](const ExtrusionPath &path) {
        CHECK_THAT(path.width, Catch::Matchers::WithinAbs(fitted.width(), 0.001));
        CHECK_THAT(path.height, Catch::Matchers::WithinAbs(fitted.height(), 0.001));
        for (const Line &line : path.polyline.to_polyline().lines())
            if (line.length() > scaled(25.))
                lines.emplace_back(unscale<double>(line.midpoint().x()) - 7.);
    });
    REQUIRE(! lines.empty());
    std::sort(lines.begin(), lines.end());

    // The same small space is left at both sides.
    const double margin = lines.front() - 0.5 * spacing;
    CHECK_THAT(width - lines.back() - 0.5 * spacing, Catch::Matchers::WithinAbs(margin, 0.01));
    CHECK(margin >= 0.);
    CHECK(margin < (width > 3. ? 0.02 : spacing / 3.));
    const double distance = lines.size() > 1 ? (lines.back() - lines.front()) / double(lines.size() - 1) : 0.;
    for (size_t i = 1; i < lines.size(); ++i)
        CHECK_THAT(lines[i] - lines[i - 1], Catch::Matchers::WithinAbs(distance, 0.01));
    if (width > 3.)
        CHECK_THAT(distance, Catch::Matchers::WithinAbs(spacing / density, 0.001));
}

TEST_CASE("Separated infill centers monotonic and rectilinear bridges on each body", "[Fill][InternalBridge][Regression]")
{
    // Orca: Bridges use the Monotonic pattern below monotonic top surfaces and Rectilinear otherwise.
    const std::string top_pattern = GENERATE("monotonicline", "rectilinear");
    const bool separated = GENERATE(false, true);
    CAPTURE(top_pattern, separated);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", "rectilinear"},
                                   {"sparse_infill_density", "15%"},
                                   {"top_surface_pattern", top_pattern},
                                   {"top_shell_layers", 4},
                                   {"bottom_shell_layers", 0},
                                   {"separated_infills", separated}});
    Print print;
    const double unmatched = unmatched_between_bodies(slice_two_bodies(print, config, 4.), erInternalBridgeInfill);
    if (separated)
        CHECK(unmatched < 0.02);
    else
        CHECK(unmatched > 0.5);
}

// Orca: Share of the infill of an off center pillar, and of the frame of four overlapping bars around it,
// that each body sliced alone does not repeat. The frame is one body of several parts that holds the pillar.
static std::pair<double, double> frame_and_pillar_unmatched(const DynamicPrintConfig &config)
{
    auto box = [](double x, double y, double size_x, double size_y) {
        TriangleMesh mesh = make_cube(size_x, size_y, 6);
        mesh.translate(x, y, 0);
        return mesh;
    };
    const std::vector<TriangleMesh> frame{box(0, 0, 60, 14), box(0, 46, 60, 14), box(0, 0, 14, 60), box(46, 0, 14, 60)};
    const std::vector<TriangleMesh> pillar{box(18, 20, 16, 16)};
    std::vector<TriangleMesh>       both = frame;
    both.push_back(pillar.front());
    Print print_both, print_frame, print_pillar;
    slice_parts(print_both, config, both);
    slice_parts(print_frame, config, frame);
    slice_parts(print_pillar, config, pillar);

    // Orca: Bed regions 3 mm inside the walls, away from the links along them.
    auto rect = [](double x0, double y0, double x1, double y1) {
        return Polygon({Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1)});
    };
    return {unmatched_between_prints(print_both, print_pillar, erInternalInfill, {rect(21, 23, 31, 33)}),
            unmatched_between_prints(print_both, print_frame, erInternalInfill, diff(Polygons{rect(3, 3, 57, 57)}, Polygons{rect(11, 11, 49, 49)}))};
}

TEST_CASE("Separated infill fills each body like the body sliced alone", "[Fill][Regression]")
{
    // Orca: Hilbert Curve and the Zig Zag links follow the extent of the box, not only its center.
    const std::string pattern = GENERATE("hilbertcurve", "zigzag", "crosszag", "gyroid");
    CAPTURE(pattern);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "20%"},
                                   {"symmetric_infill_y_axis", true},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"separated_infills", true}});
    const std::pair<double, double> unmatched = frame_and_pillar_unmatched(config);
    CHECK(unmatched.first < 0.02);
    CHECK(unmatched.second < 0.02);
}

TEST_CASE("Adaptive infill fills each body like the body sliced alone", "[Fill][Regression]")
{
    const std::string pattern = GENERATE("adaptivecubic", "supportcubic");
    // Orca: Octree infill centers each body whether or not separated infills are enabled.
    const bool separated = GENERATE(false, true);
    CAPTURE(pattern, separated);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "40%"},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"separated_infills", separated}});
    // Orca: The octree of the whole object is laid out from its center, which the off center pillar does not share.
    const std::pair<double, double> unmatched = frame_and_pillar_unmatched(config);
    CHECK(unmatched.first < 0.02);
    CHECK(unmatched.second < 0.02);
}

static const Layer &layer_at_print_z(const Print &print, double z)
{
    const Layer *layer = print.objects().front()->get_layer_at_printz(z, EPSILON);
    REQUIRE(layer != nullptr);
    return *layer;
}

static ExPolygons top_mask(const Layer &layer, bool from_slices = false)
{
    ExPolygons top;
    for (const LayerRegion *region : layer.regions())
        append(top, to_expolygons((from_slices ? region->slices : region->fill_surfaces).filter_by_type(stTop)));
    translate(top, layer.object()->instances().front().shift);
    return union_ex(top);
}

static double mask_difference_area(const ExPolygons &a, const ExPolygons &b)
{
    return (area(diff_ex(a, b)) + area(diff_ex(b, a))) * SCALING_FACTOR * SCALING_FACTOR;
}

TEST_CASE("Top surface settings stay within their modifier region", "[Fill][Regression]")
{
    const std::string setting = GENERATE("top_surface_expansion", "top_surface_expansion_margin", "top_surface_expansion_direction");
    CAPTURE(setting);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"top_surface_expansion", 2.}, {"top_shell_layers", 3},
                                   {"bottom_shell_layers", 3}, {"wall_loops", 2},
                                   {"top_surface_pattern", "monotonicline"}});
    TriangleMesh body = make_cube(40, 40, 3);
    // Put the same feature in each half, away from the modifier boundary.
    // The direction case needs enclosed holes; the margin case needs features
    // reaching the physical walls.
    const bool margin = setting == "top_surface_expansion_margin";
    TriangleMesh feature = make_cube(8, margin ? 40 : 16, 3);
    feature.translate(8, margin ? 0 : 12, 3);
    body.merge(feature);
    feature.translate(16, 0, 0);
    body.merge(feature);
    TriangleMesh modifier = make_cube(20, 40, 6);
    DynamicPrintConfig override_config;
    if (setting == "top_surface_expansion")
        override_config.set_deserialize_strict({{setting, 0.}});
    else if (setting == "top_surface_expansion_margin")
        override_config.set_deserialize_strict({{setting, 2.}});
    else
        override_config.set_deserialize_strict(setting, "outward");
    Print baseline, modified, control;
    slice_parts(baseline, config, {body});
    slice_parts(modified, config, {body}, {{modifier, override_config}});
    DynamicPrintConfig control_config = config;
    control_config.apply(override_config);
    slice_parts(control, control_config, {body});
    // Sample the covered features and include the wall-adjacent band.
    const Polygon left = rectangle(7, 0, 10, 40).contour;
    const Polygon right = rectangle(23, 0, 10, 40).contour;
    auto top = [](const Print &print, const Polygon &clip) {
        return intersection_ex(top_mask(layer_at_print_z(print, 3.)), Polygons{clip});
    };
    // Verify that both samples respond to the setting before checking isolation.
    const ExPolygons baseline_left = top(baseline, left), control_left = top(control, left);
    const ExPolygons baseline_right = top(baseline, right), control_right = top(control, right);
    REQUIRE(mask_difference_area(baseline_left, control_left) > 0.1);
    REQUIRE(mask_difference_area(baseline_right, control_right) > 0.1);
    CHECK(mask_difference_area(top(modified, left), control_left) < 0.01);
    CHECK(mask_difference_area(top(modified, right), baseline_right) < 0.01);
}

TEST_CASE("Top fill stays out of a thin modifier with no top shells", "[Fill][Regression]")
{
    const std::string walls = GENERATE("classic", "arachne");
    const bool raised_feature = GENERATE(false, true);
    CAPTURE(walls, raised_feature);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"wall_generator", walls}, {"wall_loops", 2},
                                   {"top_shell_layers", 3}, {"top_surface_density", "100%"},
                                   {"bottom_shell_layers", 3}, {"minimum_sparse_infill_area", 0.},
                                   {"sparse_infill_density", "15%"}, {"top_surface_expansion", 0.},
                                   {"top_surface_pattern", "monotonicline"}});
    constexpr double width = 0.15;
    TriangleMesh modifier = make_cube(width, 32, 4);
    modifier.translate(15 - width / 2, -1, -0.5);
    DynamicPrintConfig no_top;
    no_top.set_deserialize_strict({{"top_shell_layers", 0}, {"top_shell_thickness", 0.}});
    TriangleMesh body = make_cube(30, 30, 3);
    if (raised_feature) {
        TriangleMesh feature = make_cube(4, 4, 2);
        feature.translate(4, 4, 3);
        body.merge(feature);
    }
    Print print;
    slice_parts(print, config, {body}, {{modifier, no_top}});
    const Layer &layer = layer_at_print_z(print, 3.);
    const Polygon strip = rectangle(15 - width / 2 + EPSILON, 3, width - 2 * EPSILON, 24).contour;
    const ExPolygons top = top_mask(layer);
    REQUIRE_FALSE(top.empty());
    CHECK(intersection_ex(top, Polygons{strip}).empty());
    Polylines paths = layer_paths(layer, erTopSolidInfill);
    REQUIRE_FALSE(paths.empty());
    for (Polyline &path : paths)
        path.translate(layer.object()->instances().front().shift);
    CHECK(intersection_pl(paths, Polygons{strip}).empty());
}

TEST_CASE("Disjoint top surfaces use their own narrow feature filtering width", "[Fill][Regression]")
{
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"outer_wall_line_width", 0.4}, {"top_surface_expansion", 0.}});
    // The raised feature leaves a 0.1 mm exposed strip, wider than twice the
    // narrow region's filtering radius but narrower than twice the wide one's.
    TriangleMesh narrow = make_cube(20, 20, 3);
    TriangleMesh feature = make_cube(19.9, 16, 3);
    feature.translate(0.1, 2, 3);
    narrow.merge(feature);
    TriangleMesh wide = narrow;
    wide.translate(25, 0, 0);
    TriangleMesh modifier = make_cube(22, 22, 7);
    modifier.translate(24, -1, -0.5);
    DynamicPrintConfig wide_config;
    wide_config.set_deserialize_strict({{"outer_wall_line_width", 0.6}});
    Print print;
    slice_parts(print, config, {narrow, wide}, {{modifier, wide_config}});

    const ExPolygons top = top_mask(layer_at_print_z(print, 3.), true);
    Polygon strip = rectangle(0.03, 4, 0.04, 12).contour;
    CHECK(area(intersection_ex(top, Polygons{strip})) * SCALING_FACTOR * SCALING_FACTOR > 0.4);
    strip.translate(Point::new_scale(25, 0));
    CHECK(intersection_ex(top, Polygons{strip}).empty());
}

TEST_CASE("An inactive modifier leaves the top fill of active regions unchanged", "[Fill][Regression]")
{
    const bool change_solid_speed = GENERATE(false, true);
    const bool spiral_band = GENERATE(false, true);
    CAPTURE(change_solid_speed, spiral_band);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"top_shell_layers", 3}, {"bottom_shell_layers", 3},
                                   {"top_surface_expansion", 0.}, {"top_surface_pattern", "monotonicline"},
                                   {"top_layer_direction", 0.}, {"top_surface_density", "100%"},
                                   {"top_surface_line_width", 0.4},
                                   {"sparse_infill_density", "20%"}});
    TriangleMesh body = make_cube(40, 40, 3);
    TriangleMesh feature = make_cylinder(3.25, 3);
    feature.translate(20, 20, 3);
    body.merge(feature);
    // A curved shared boundary exposes the independent-offset rounding defect.
    TriangleMesh active = make_cylinder(7, 4);
    active.translate(20, 20, 0);
    TriangleMesh second_active = make_cylinder(4, 4);
    second_active.translate(30, 10, 0);
    TriangleMesh inactive = make_cube(10, 10, 1);
    inactive.translate(25, 25, 0);
    DynamicPrintConfig dense, lower;
    dense.set_deserialize_strict({{"sparse_infill_density", "60%"}});
    if (change_solid_speed)
        dense.set_deserialize_strict({{"internal_solid_infill_speed", 42.}});
    lower.set_deserialize_strict({{"top_surface_expansion", 1.}});
    // A spiral band farther up the feature must not affect the ordinary top below it.
    auto configure = [spiral_band](ModelObject &object) {
        if (spiral_band) {
            DynamicPrintConfig range;
            range.set_deserialize_strict({{"range_spiral_mode", true}, {"layer_height", 0.2}});
            object.layer_config_ranges[{4.2, 5.4}].assign_config(range);
        }
    };
    Print unmodified, baseline, modified;
    slice_parts(unmodified, config, {body}, {}, configure);
    slice_parts(baseline, config, {body}, {{active, dense}, {second_active, dense}}, configure);
    slice_parts(modified, config, {body}, {{active, dense}, {second_active, dense}, {inactive, lower}}, configure);
    std::vector<ExPolygons> masks;
    std::array<size_t, 2> reference_line_counts{};
    for (const Print *print : {&unmodified, &baseline, &modified}) {
        CHECK(print->has_spiral_mode() == spiral_band);
        const Layer &layer = layer_at_print_z(*print, 3.);
        ExPolygons top = top_mask(layer);
        REQUIRE(top.size() == 1);
        // Physical classification has only the raised feature's hole. Fill grouping
        // uses the standard safety offset to join independently rounded region edges.
        const ExPolygons classified = top_mask(layer, true);
        REQUIRE(classified.size() == 1);
        CHECK(classified.front().holes.size() == 1);
        const ExPolygons grouped = union_safety_offset_ex(top);
        REQUIRE(grouped.size() == 1);
        CHECK(grouped.front().holes.size() == 1);

        // Horizontal top lines cross the circular modifier edge in this window,
        // clear of the raised feature and all physical walls.
        Polylines paths = layer_paths(layer, erTopSolidInfill);
        for (Polyline &path : paths)
            path.translate(layer.object()->instances().front().shift);
        size_t window_id = 0;
        for (const Polygon &window : {rectangle(10, 24, 8, 2).contour, rectangle(24, 4, 12, 12).contour}) {
            const Polylines clipped = intersection_pl(paths, Polygons{window});
            REQUIRE(clipped.size() >= 3);
            if (print == &unmodified)
                reference_line_counts[window_id] = clipped.size();
            CHECK(clipped.size() == reference_line_counts[window_id++]);
            const double width = unscale<double>(get_extents(window).size().x());
            for (const Polyline &path : clipped)
                CHECK(std::abs(path.points.front().x() - path.points.back().x()) >= scale_(width - 0.02));
        }
        masks.push_back(std::move(top));
    }
    // Both modifier configurations must retain the physical top of the original.
    for (size_t i = 1; i < masks.size(); ++i)
        CHECK(mask_difference_area(masks.front(), masks[i]) < 0.01);
    CHECK(diff_ex(masks[1], masks[2], ApplySafetyOffset::Yes).empty());
    CHECK(diff_ex(masks[2], masks[1], ApplySafetyOffset::Yes).empty());
}

TEST_CASE("Adaptive infill of a modifier leaves the density of the other regions", "[Fill][Regression]")
{
    const std::string pattern = GENERATE("adaptivecubic", "supportcubic");
    CAPTURE(pattern);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"sparse_infill_pattern", pattern},
                                   {"sparse_infill_density", "15%"},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0}});
    TriangleMesh bodies = make_cube(30, 30, 6), second = make_cube(30, 30, 6);
    second.translate(40, 0, 0);
    bodies.merge(second);
    // Orca: A denser modifier over the right half of the second body.
    TriangleMesh modifier = make_cube(20, 40, 10);
    modifier.translate(55, -5, -2);
    DynamicPrintConfig dense = config;
    dense.set_deserialize_strict({{"sparse_infill_density", "60%"}});
    Print print, print_sparse, print_dense;
    slice_parts(print, config, {bodies}, {{modifier, dense}});
    slice_parts(print_sparse, config, {bodies});
    slice_parts(print_dense, dense, {bodies});

    // Orca: Bed regions 3 mm inside the walls and the modifier, away from the links along them.
    auto rect = [](double x0, double y0, double x1, double y1) {
        return Polygon({Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1)});
    };
    CHECK(unmatched_between_prints(print, print_sparse, erInternalInfill, {rect(3, 3, 27, 27), rect(43, 3, 52, 27)}) < 0.02);
    CHECK(unmatched_between_prints(print, print_dense, erInternalInfill, {rect(58, 3, 67, 27)}) < 0.02);
}

TEST_CASE("Sparse infill of a modifier is extruded at the modifier's flow ratio", "[Fill][Regression]")
{
    const bool other_flow_ratios = GENERATE(false, true);
    CAPTURE(other_flow_ratios);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"set_other_flow_ratios", other_flow_ratios},
                                   {"sparse_infill_flow_ratio", 1},
                                   {"sparse_infill_pattern", "rectilinear"},
                                   {"sparse_infill_density", "20%"},
                                   {"top_shell_layers", 0},
                                   {"bottom_shell_layers", 0},
                                   {"top_shell_thickness", 0},
                                   {"bottom_shell_thickness", 0},
                                   {"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2},
                                   {"use_relative_e_distances", 1},
                                   {"enable_arc_fitting", "disabled"}});
    // Orca: A modifier over the right half (x > 15) of a 30 mm cube changes only the sparse infill flow ratio,
    // so its fill would otherwise share the left half's.
    constexpr double modifier_ratio = 1.5;
    DynamicPrintConfig modifier_config;
    modifier_config.set_deserialize_strict({{"sparse_infill_flow_ratio", modifier_ratio}});
    TriangleMesh modifier = make_cube(20, 40, 10);
    modifier.translate(15, -5, -2);
    Print print;
    Model model;
    Slic3r::Test::init_print({make_cube(30, 30, 4)}, print, model, config, nullptr, false);
    model.objects.front()->add_volume(std::move(modifier), ModelVolumeType::PARAMETER_MODIFIER, false)->config.apply(modifier_config);
    print.apply(model, config);
    const std::string gcode = Slic3r::Test::gcode(print);

    // Orca: E per mm of the sparse infill moves left (0) and right (1) of the modifier's edge, 2 mm clear of it,
    // above the first layer, whose own line width and flow ratio apply to all of it.
    std::array<double, 2> length{0., 0.}, extruded{0., 0.};
    bool sparse = false;
    GCodeReader reader;
    reader.apply_config(config);
    reader.parse_buffer(gcode, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.rfind("TYPE:", 0) == 0)
            sparse = comment == "TYPE:Sparse infill";
        // Orca: Unretractions extrude in place and belong to neither side.
        if (!sparse || !line.extruding(self) || line.dist_XY(self) <= 0.f || self.z() < 0.3)
            return;
        const double x_min = std::min(self.x(), line.new_X(self)), x_max = std::max(self.x(), line.new_X(self));
        if (x_max >= 13. && x_min <= 17.)
            return;
        const size_t side = x_min > 17.;
        length[side] += line.dist_XY(self);
        extruded[side] += line.dist_E(self);
    });
    REQUIRE(length[0] > 0.);
    REQUIRE(length[1] > 0.);
    const double expected = other_flow_ratios ? modifier_ratio : 1.;
    CHECK_THAT((extruded[1] / length[1]) / (extruded[0] / length[0]), Catch::Matchers::WithinRel(expected, 0.01));
}

// Length of the sparse infill of the first object over the layers with print_z in [z_min, z_max], inside clip.
static double sparse_infill_length(const Print &print, coordf_t z_min, coordf_t z_max, const Polygons &clip)
{
    Polylines polylines;
    for (const Layer *layer : print.objects().front()->layers())
        if (layer->print_z >= z_min && layer->print_z <= z_max)
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.flatten().entities)
                    if (entity->role() == erInternalInfill)
                        entity->collect_polylines(polylines);
    return unscale<double>(total_length(intersection_pl(polylines, clip)));
}

static Polygons centered_square(double half)
{
    return {Polygon({Point::new_scale(-half, -half), Point::new_scale(half, -half), Point::new_scale(half, half), Point::new_scale(-half, half)})};
}

TEST_CASE("Adaptive TPMS infill thins out from the surface to the interior density", "[Fill]")
{
    // The modes following the distance print more lines than their target where its levels meet: along the shells, or
    // where the patterns blend.
    const auto row = GENERATE(table<std::string, std::string, double>({{"tpmsd", "lobes", 0.5},
                                                                        {"tpmsfk", "lobes", 0.5},
                                                                        {"gyroid", "lobes", 0.5},
                                                                        {"gyroid", "stepped_shells", 0.6},
                                                                        {"tpmsfk", "smooth_blend", 0.6},
                                                                        {"tpmsd", "distance_warp", 0.5}}));
    const std::string pattern  = std::get<0>(row);
    const std::string mode     = std::get<1>(row);
    const double      max_core = std::get<2>(row);
    CAPTURE(pattern, mode);
    // A 40 mm cube in 0.4 mm layers, centered on the origin in XY. Its center is 20 mm from every face.
    auto slice = [&pattern](const std::string &adaptive, Print &print) {
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(40)}, print,
                                            {{"sparse_infill_pattern", pattern},
                                             {"sparse_infill_density", "25%"},
                                             {"adaptive_infill_mode", adaptive},
                                             {"adaptive_infill_interior_density", "5%"},
                                             {"adaptive_infill_gradient", "linear"},
                                             {"layer_height", 0.4},
                                             {"initial_layer_print_height", 0.4}});
    };
    Print uniform, adaptive;
    slice("disabled", uniform);
    slice(mode, adaptive);

    // The middle of the cube, at most 6.7 mm from the center: at most 5% + 20% * 6.7 / 20 = 11.7% dense.
    const Polygons core = centered_square(6.7);
    // Along the sides at mid height, 16 to 18.7 mm from the center: at least 5% + 20% * 16 / 20 = 21% dense.
    const Polygons shell = diff(centered_square(18.7), centered_square(16.));
    const double core_uniform = sparse_infill_length(uniform, 16.7, 23.3, core);
    const double shell_uniform = sparse_infill_length(uniform, 16.7, 23.3, shell);
    REQUIRE(core_uniform > 0.);
    REQUIRE(shell_uniform > 0.);
    CHECK(sparse_infill_length(adaptive, 16.7, 23.3, core) < max_core * core_uniform);
    CHECK(sparse_infill_length(adaptive, 16.7, 23.3, shell) > 0.75 * shell_uniform);
}

TEST_CASE("Adaptive TPMS infill of a tall object is sparsest at its middle height", "[Fill]")
{
    // A 30 x 30 x 90 mm box in 0.4 mm layers: its center is 45 mm high, the middle of its core, not a column.
    Print print;
    Slic3r::Test::init_and_process_print({make_cube(30., 30., 90.)}, print,
                                        {{"sparse_infill_pattern", "tpmsd"},
                                         {"sparse_infill_density", "25%"},
                                         {"adaptive_infill_mode", "lobes"},
                                         {"adaptive_infill_interior_density", "5%"},
                                         {"adaptive_infill_gradient", "linear"},
                                         {"layer_height", 0.4},
                                         {"initial_layer_print_height", 0.4}});
    const Polygons core   = centered_square(5.);
    const double   middle = sparse_infill_length(print, 40., 50., core);
    const double   low    = sparse_infill_length(print, 10., 20., core);
    REQUIRE(low > 0.);
    CHECK(middle < 0.7 * low);
}

TEST_CASE("2D adaptive TPMS infill does not change along its axis", "[Fill]")
{
    // A box of 30 x 30 mm sections, 90 mm long along the axis, centered on the origin in XY.
    const std::string mode = GENERATE("normal_x", "normal_z");
    CAPTURE(mode);
    const bool   along_x = mode == "normal_x";
    auto         slice   = [&](const std::string &adaptive, Print &print) {
        Slic3r::Test::init_and_process_print({along_x ? make_cube(90., 30., 30.) : make_cube(30., 30., 90.)}, print,
                                                         {{"sparse_infill_pattern", "gyroid"},
                                                          {"sparse_infill_density", "25%"},
                                                          {"adaptive_infill_mode", adaptive},
                                                          {"adaptive_infill_interior_density", "5%"},
                                                          {"adaptive_infill_gradient", "linear"},
                                                          {"layer_height", 0.4},
                                                          {"initial_layer_print_height", 0.4}});
    };
    Print uniform, adaptive;
    slice("disabled", uniform);
    slice(mode, adaptive);

    // The core of the sections near an end and at the middle of the box, at most 5 mm from their center.
    auto rectangle = [](double x0, double x1) {
        return Polygons{Polygon({Point::new_scale(x0, -5.), Point::new_scale(x1, -5.), Point::new_scale(x1, 5.), Point::new_scale(x0, 5.)})};
    };
    auto core = [&](const Print &print, bool end) {
        return along_x ? sparse_infill_length(print, 10., 20., rectangle(end ? -40. : -5., end ? -30. : 5.)) :
                         sparse_infill_length(print, end ? 10. : 40., end ? 20. : 50., centered_square(5.));
    };
    const double end    = core(adaptive, true);
    const double middle = core(adaptive, false);
    REQUIRE(end > 0.);
    CHECK(middle > 0.8 * end);
    CHECK(middle < 1.25 * end);
    CHECK(middle < 0.7 * core(uniform, false));
}

TEST_CASE("Adaptive TPMS shells and blend keep the whole deep core of a tall object sparse", "[Fill]")
{
    // Distance warp grades it partly along the height, like Lobes, as its warp is centered on the middle.
    const std::string mode = GENERATE("stepped_shells", "smooth_blend");
    CAPTURE(mode);
    // A 30 x 30 x 90 mm box: from 15 to 75 mm high its axis is 15 mm deep, as deep as its center.
    auto slice = [](const std::string &adaptive, Print &print) {
        Slic3r::Test::init_and_process_print({make_cube(30., 30., 90.)}, print,
                                            {{"sparse_infill_pattern", "tpmsd"},
                                             {"sparse_infill_density", "25%"},
                                             {"adaptive_infill_mode", adaptive},
                                             {"adaptive_infill_interior_density", "5%"},
                                             {"adaptive_infill_gradient", "linear"},
                                             {"layer_height", 0.4},
                                             {"initial_layer_print_height", 0.4}});
    };
    Print uniform, distance;
    slice("disabled", uniform);
    slice(mode, distance);
    // At 15 to 25 mm high the axis is as sparse as at the middle, where Lobes grades it towards the bottom.
    const Polygons core        = centered_square(5.);
    const double   uniform_low = sparse_infill_length(uniform, 15., 25., core);
    const double   low         = sparse_infill_length(distance, 15., 25., core);
    const double   middle      = sparse_infill_length(distance, 40., 50., core);
    CAPTURE(uniform_low, low, middle);
    REQUIRE(middle > 0.);
    CHECK(low < 0.7 * uniform_low);
    CHECK(low < 1.25 * middle);
}

TEST_CASE("Adaptive TPMS infill is sparse at the center of both of two united spheres", "[Fill]")
{
    // Two spheres of 20 mm, their centers 32 mm apart at 20 mm high: centered on the origin, they are at x = -16 and 16.
    TriangleMesh spheres = make_sphere(20., 2. * PI / 90.);
    spheres.translate(-16.f, 0.f, 20.f);
    TriangleMesh second = make_sphere(20., 2. * PI / 90.);
    second.translate(16.f, 0.f, 20.f);
    spheres.merge(second);
    auto slice = [&spheres](const std::string &adaptive, Print &print) {
        Slic3r::Test::init_and_process_print({TriangleMesh(spheres)}, print,
                                            {{"sparse_infill_pattern", "gyroid"},
                                             {"sparse_infill_density", "25%"},
                                             {"adaptive_infill_mode", adaptive},
                                             {"adaptive_infill_interior_density", "5%"},
                                             {"adaptive_infill_gradient", "linear"},
                                             {"layer_height", 0.4},
                                             {"initial_layer_print_height", 0.4}});
    };
    Print uniform, adaptive;
    slice("disabled", uniform);
    slice("lobes", adaptive);
    // Within 5 mm of either center: at most 5% + 20% * 7.1 / 20 = 12.1% dense, where one center for both
    // would leave the other sphere at more than 60% of the uniform density.
    for (const double x : {-16., 16.}) {
        CAPTURE(x);
        Polygons core = centered_square(5.);
        for (Polygon &square : core)
            square.translate(Point::new_scale(x, 0.));
        const double core_uniform = sparse_infill_length(uniform, 18., 22., core);
        REQUIRE(core_uniform > 0.);
        CHECK(sparse_infill_length(adaptive, 18., 22., core) < 0.45 * core_uniform);
    }
}

TEST_CASE("Adaptive TPMS gradients keep the surface density deeper in the order quadratic, linear, exponential", "[Fill]")
{
    // With a denser surface, t^2 <= t and the geometric interpolation is below the linear one at every depth.
    auto length_for = [](const std::string &gradient) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(40)}, print,
                                            {{"sparse_infill_pattern", "tpmsd"},
                                             {"sparse_infill_density", "25%"},
                                             {"adaptive_infill_mode", "lobes"},
                                             {"adaptive_infill_interior_density", "5%"},
                                             {"adaptive_infill_gradient", gradient},
                                             {"layer_height", 0.4},
                                             {"initial_layer_print_height", 0.4}});
        return sparse_infill_length(print, 0., 40., centered_square(20.));
    };
    const double quadratic   = length_for("quadratic");
    const double linear      = length_for("linear");
    const double exponential = length_for("exponential");
    CHECK(quadratic > linear);
    CHECK(linear > exponential);
}

TEST_CASE("Adaptive TPMS settings leave the infill unchanged when they do not apply", "[Fill]")
{
    // Adaptive density turned off, or turned on for a pattern that is no TPMS.
    const auto [pattern, adaptive] = GENERATE(
        table<std::string, std::string>({{"tpmsd", "disabled"}, {"tpmsfk", "disabled"}, {"gyroid", "disabled"}, {"grid", "lobes"}, {"grid", "stepped_shells"}, {"grid", "smooth_blend"}, {"grid", "distance_warp"}, {"grid", "normal_z"}}));
    CAPTURE(pattern, adaptive);
    Print reference, tuned;
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, reference,
                                        {{"sparse_infill_pattern", pattern}, {"sparse_infill_density", "20%"}, {"layer_height", 0.2}});
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, tuned,
                                        {{"sparse_infill_pattern", pattern},
                                         {"sparse_infill_density", "20%"},
                                         {"layer_height", 0.2},
                                         {"adaptive_infill_mode", adaptive},
                                         {"adaptive_infill_interior_density", "40%"},
                                         {"adaptive_infill_gradient", "exponential"}});
    const SparseInfillShape expected = sparse_infill_shape(reference);
    REQUIRE(expected.path_count > 0);
    CHECK(sparse_infill_shape(tuned).sequence == expected.sequence);
}

TEST_CASE("Adaptive gyroid infill ignores the Z-buckling optimization", "[Fill]")
{
    auto shape_for = [](const std::string &gyroid_optimized) {
        Print print;
        Slic3r::Test::init_and_process_print({Slic3r::Test::cube(20)}, print,
                                            {{"sparse_infill_pattern", "gyroid"},
                                             {"sparse_infill_density", "10%"},
                                             {"gyroid_optimized", gyroid_optimized},
                                             {"adaptive_infill_mode", "lobes"},
                                             {"layer_height", 0.2}});
        return sparse_infill_shape(print);
    };
    const SparseInfillShape expected = shape_for("0");
    REQUIRE(expected.path_count > 0);
    CHECK(shape_for("1").sequence == expected.sequence);
}

TEST_CASE("Adaptive TPMS infill of a region matches the infill of a larger region of the same object", "[Fill]")
{
    const InfillPattern pattern = GENERATE(ipGyroid, ipTpmsD, ipTpmsFK);
    CAPTURE(pattern);
    // An 80 x 80 x 40 mm box around both regions, which share its radial field.
    const ExPolygons box{ExPolygon(Points{Point::new_scale(60., 20.), Point::new_scale(140., 20.), Point::new_scale(140., 100.),
                                          Point::new_scale(60., 100.)})};
    std::vector<AdaptiveInfillField::Slice> slices;
    for (int i = 0; i < 200; ++i)
        slices.push_back({0.2 * i, 0.2 * (i + 1), &box});
    const AdaptiveInfillField field(slices, get_extents(box), AdaptiveInfillMode::Lobes, [] {});

    auto circle = [](double radius) {
        Polygon contour = make_circle_num_segments(scale_(radius), 120);
        contour.translate(Point::new_scale(100., 60.));
        return ExPolygon(std::move(contour));
    };
    const ExPolygon region = circle(20.);
    const ExPolygon larger = circle(30.);
    auto fill = [pattern, &field](const ExPolygon &expolygon, double z) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing           = 0.45;
        filler->angle             = float(M_PI / 7.);
        filler->z                 = z;
        filler->adaptive_infill_field = &field;

        FillParams params;
        params.density                = 0.2f;
        params.adaptive_infill_mode          = AdaptiveInfillMode::Lobes;
        params.adaptive_infill_interior_density  = 0.05f;
        params.adaptive_infill_gradient = AdaptiveInfillGradient::Linear;
        params.layer_height           = 0.2;
        params.dont_adjust            = true;
        Surface surface(stInternal, expolygon);
        return filler->fill_surface(&surface, params);
    };
    // Away from the boundary of the region, where both are clipped and connected the same way.
    const Polygons inner = shrink(to_polygons(region), scale_(1.));
    auto farthest = [&inner](const Polylines &from, const Polylines &to) {
        const AABBTreeLines::LinesDistancer<Line> tree(to_lines(to));
        double distance = 0.;
        for (const Polyline &path : intersection_pl(from, inner))
            for (const Point &point : path.equally_spaced_points(scale_(0.2)))
                distance = std::max(distance, tree.distance_from_lines<false>(point));
        return unscale<double>(distance);
    };
    // Marching squares simplifies rings that start elsewhere in each region. At 15.325 mm TPMS-FK has a saddle,
    // whose lines connect one way or the other with the sampling grid.
    const double tolerance = SPARSE_INFILL_RESOLUTION + 0.01;
    for (const double z : {5.1, 12.3, 15.325, 20.1, 27.9, 34.7}) {
        CAPTURE(z);
        const Polylines paths = fill(region, z);
        REQUIRE_FALSE(paths.empty());
        const Polylines reference = fill(larger, z);
        CHECK(farthest(reference, paths) < tolerance);
        CHECK(farthest(paths, reference) < tolerance);
    }
}

TEST_CASE("Infill lines do not end where the rings of the pattern start", "[Fill][Regression]")
{
    // Marching squares patterns and multiline outlines are closed rings, starting anywhere along their lines.
    const auto [pattern, mode, optimized, first_multiline] = GENERATE(table<InfillPattern, AdaptiveInfillMode, bool, int>(
        {{ipGyroid, AdaptiveInfillMode::DistanceWarp, false, 1},
         {ipTpmsD, AdaptiveInfillMode::DistanceWarp, false, 1},
         {ipTpmsFK, AdaptiveInfillMode::DistanceWarp, false, 1},
         {ipTpmsFK, AdaptiveInfillMode::Disabled, false, 1},
         {ipGyroid, AdaptiveInfillMode::Disabled, true, 1},
         {ipGyroid, AdaptiveInfillMode::Disabled, false, 2},
         {ipTpmsD, AdaptiveInfillMode::Disabled, false, 2},
         {ipHoneycomb, AdaptiveInfillMode::Disabled, false, 2},
         {ipQuarterCubic, AdaptiveInfillMode::Disabled, false, 2},
         {ipLateralLattice, AdaptiveInfillMode::Disabled, false, 2},
         {ipLateralHoneycomb, AdaptiveInfillMode::Disabled, false, 2},
         {ipRectilinear, AdaptiveInfillMode::Disabled, false, 2},
         {ipAlignedRectilinear, AdaptiveInfillMode::Disabled, false, 2},
         {ipGrid, AdaptiveInfillMode::Disabled, false, 2},
         {ipTriangles, AdaptiveInfillMode::Disabled, false, 2},
         {ipStars, AdaptiveInfillMode::Disabled, false, 2},
         {ipCubic, AdaptiveInfillMode::Disabled, false, 2},
         {ipCrossHatch, AdaptiveInfillMode::Disabled, false, 2},
         {ipHilbertCurve, AdaptiveInfillMode::Disabled, false, 2}}));
    // A single line of the other patterns is not a ring, and the center line of these two may stop short of the boundary.
    const int   lowest    = first_multiline; // C++17 lambdas can't capture a structured binding
    const int   highest   = pattern == ipCrossHatch || pattern == ipHilbertCurve ? 2 : 3;
    const int   multiline = GENERATE_COPY(filter([=](int m) { return m >= lowest && m <= highest; }, values({1, 2, 3})));
    const float density   = GENERATE(0.1f, 0.3f);
    const bool  with_hole = GENERATE(false, true);
    CAPTURE(pattern, mode, optimized, multiline, density, with_hole);

    // A 60 mm cube, filled with lines connected along the boundary of its 0.45 mm narrower section.
    const double     spacing = 0.45;
    const ExPolygons box{ExPolygon(Points{Point::new_scale(0., 0.), Point::new_scale(60., 0.), Point::new_scale(60., 60.), Point::new_scale(0., 60.)})};
    ExPolygon        region = box.front();
    if (with_hole) {
        Polygon hole = make_circle_num_segments(scale_(10.), 60);
        hole.translate(Point::new_scale(30., 30.));
        hole.reverse();
        region.holes.emplace_back(std::move(hole));
    }
    // The field depends only on the box, so every case shares one.
    const AdaptiveInfillField *field = nullptr;
    if (mode != AdaptiveInfillMode::Disabled) {
        static const AdaptiveInfillField distance_field = [&box] {
            std::vector<AdaptiveInfillField::Slice> slices;
            for (int i = 0; i < 300; ++i)
                slices.push_back({0.2 * i, 0.2 * (i + 1), &box});
            return AdaptiveInfillField(slices, get_extents(box), AdaptiveInfillMode::DistanceWarp, [] {});
        }();
        field = &distance_field;
    }
    const AABBTreeLines::LinesDistancer<Line> walls(to_lines(offset_ex(region, -float(scale_(0.5 * spacing)))));
    auto on_wall = [&walls](const Point &point) { return walls.distance_from_lines<false>(point) < scale_(0.01); };
    auto runs_between_walls = [&on_wall](const Polyline &path) {
        for (size_t i = 1; i < path.size(); ++i)
            if (path.points[i - 1].distance_to(path.points[i]) > scale_(0.1) && on_wall(path.points[i - 1]) && on_wall(path.points[i]))
                return true;
        return false;
    };

    for (const double z : {12.3, 28.7, 47.9, 54.9}) {
        CAPTURE(z);
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing  = spacing;
        filler->angle    = float(M_PI / 4.);
        filler->set_bounding_box(get_extents(box));
        filler->z        = z;
        filler->layer_id = size_t(std::lround(z / 0.2));
        filler->adaptive_infill_field = field;

        FillParams params;
        params.pattern                          = pattern;
        params.density                          = density;
        params.multiline                        = multiline;
        params.gyroid_optimized                 = optimized;
        params.adaptive_infill_mode             = mode;
        params.adaptive_infill_interior_density = 0.05f;
        params.adaptive_infill_gradient         = AdaptiveInfillGradient::Linear;
        params.layer_height                     = 0.2;
        params.dont_adjust                      = true;
        Surface surface(stInternal, region);
        const Polylines paths = filler->fill_surface(&surface, params);
        REQUIRE_FALSE(paths.empty());

        for (const Polyline &path : paths)
            if (path.first_point() == path.last_point()) {
                // Not a line joined with its duplicate.
                CHECK(path.size() > 3);
                // The anchors of a line may meet on the boundary. Away from it this is an island of the pattern, unless
                // it runs along the boundary, which means a ring cut at its start.
                if (!on_wall(path.first_point()))
                    CHECK_FALSE(runs_between_walls(path));
            } else {
                CHECK(on_wall(path.first_point()));
                CHECK(on_wall(path.last_point()));
            }
    }
}

TEST_CASE("Adaptive TPMS anchors match the printed infill", "[Fill][InternalBridge]")
{
    const std::string pattern = GENERATE("tpmsd", "tpmsfk", "gyroid");
    CAPTURE(pattern);
    Print print;
    Slic3r::Test::init_and_process_print({Slic3r::Test::cube(30)}, print,
                                        {{"sparse_infill_pattern", pattern},
                                         {"sparse_infill_density", "25%"},
                                         {"adaptive_infill_mode", "lobes"},
                                         {"adaptive_infill_interior_density", "5%"},
                                         {"layer_height", 0.2},
                                         {"initial_layer_print_height", 0.2},
                                         {"resolution", 0.012}});

    const Layer &layer = *print.objects().front()->get_layer(40);
    const Polylines printed = layer_paths(layer, erInternalInfill);
    REQUIRE_FALSE(printed.empty());
    const AABBTreeLines::LinesDistancer<Line> printed_tree(to_lines(printed));

    // Exclude the perimeter connections, which anchoring and extrusion trim differently.
    const Polylines anchors = intersection_pl(layer.generate_sparse_infill_polylines_for_anchoring(nullptr, nullptr),
                                              shrink(to_polygons(layer.lslices), scale_(3.)));
    REQUIRE_FALSE(anchors.empty());
    double max_distance = 0.;
    for (const Polyline &path : anchors)
        for (const Point &point : path.equally_spaced_points(scale_(0.25)))
            max_distance = std::max(max_distance, printed_tree.distance_from_lines<false>(point));
    CHECK(unscale<double>(max_distance) <= 0.012);
}

TEST_CASE("Infill lines whose ends are next to each other join into one path", "[Fill]")
{
    // An out-and-back pair 1 mm apart, as multiline infill leaves, and a line 19 mm away.
    Polylines lines { Polyline(Point::new_scale(0., 0.), Point::new_scale(10., 0.)), Polyline(Point::new_scale(0., 1.), Point::new_scale(10., 1.)),
                      Polyline(Point::new_scale(0., 20.), Point::new_scale(10., 20.)) };
    join_close_ends(lines, scale_(1.5), true);

    REQUIRE(lines.size() == 2);
    const auto joined = std::find_if(lines.begin(), lines.end(), [](const Polyline &pl) { return pl.size() == 4; });
    REQUIRE(joined != lines.end());
    // Both lines plus the 1 mm between them, joined at one end only, as joining the other end too would close a loop.
    CHECK_THAT(unscale<double>(joined->length()), Catch::Matchers::WithinAbs(21., 1e-6));
    CHECK(joined->first_point() != joined->last_point());
}

TEST_CASE("Joined infill lines print each line once", "[Fill]")
{
    // The middle line comes first and both of its ends get joined, so the group has to be walked from an outer line.
    Polylines lines { Polyline(Point::new_scale(0., 0.), Point::new_scale(10., 0.)), Polyline(Point::new_scale(0., 1.), Point::new_scale(10., 1.)),
                      Polyline(Point::new_scale(10., -1.), Point::new_scale(0., -1.)) };
    join_close_ends(lines, scale_(1.5), true);

    REQUIRE(lines.size() == 1);
    CHECK(lines.front().size() == 6);
    // Three 10 mm lines and two 1 mm joins.
    CHECK_THAT(unscale<double>(lines.front().length()), Catch::Matchers::WithinAbs(32., 1e-6));
}

TEST_CASE("Infill line ends are not joined across another line", "[Fill]")
{
    // A pair 1 mm apart whose left ends have a third line running between them, which a join there would cross.
    Polylines lines { Polyline(Point::new_scale(0., 0.), Point::new_scale(10., 0.)), Polyline(Point::new_scale(0., 1.), Point::new_scale(10., 1.)),
                      Polyline(Point::new_scale(-5., 0.5), Point::new_scale(5., 0.5)) };
    join_close_ends(lines, scale_(1.5), true);

    REQUIRE(lines.size() == 2);
    const auto joined = std::find_if(lines.begin(), lines.end(), [](const Polyline &pl) { return pl.size() == 4; });
    REQUIRE(joined != lines.end());
    // Joined on the right, where nothing is in between, so the left ends stay open.
    CHECK(joined->first_point().x() == 0);
    CHECK(joined->last_point().x() == 0);
}

TEST_CASE("Infill lines that cannot reverse join only end to start", "[Fill]")
{
    const Point a(Point::new_scale(0., 0.)), b(Point::new_scale(10., 0.)), c(Point::new_scale(10., 1.)), d(Point::new_scale(0., 1.));
    SECTION("Ends that would need a reversal stay apart") {
        Polylines lines { Polyline(a, b), Polyline(d, c) };
        join_close_ends(lines, scale_(1.5), false);
        CHECK(lines.size() == 2);
    }
    SECTION("The end of one line joins the start of the next, both kept in their direction") {
        Polylines lines { Polyline(c, d), Polyline(a, b) };
        join_close_ends(lines, scale_(1.5), false);
        REQUIRE(lines.size() == 1);
        const Points &points = lines.front().points;
        REQUIRE(points.size() == 4);
        auto position = [&points](const Point &p) { return std::find(points.begin(), points.end(), p) - points.begin(); };
        CHECK(position(a) < position(b));
        CHECK(position(c) < position(d));
    }
}

TEST_CASE("Global fill crosses the holes of a surface in one sweep", "[Fill]")
{
    const double spacing = 0.45;
    const double angle   = M_PI / 7.;
    auto rectangle = [](double x0, double y0, double x1, double y1) {
        return Polygon{ Point::new_scale(x0, y0), Point::new_scale(x1, y0), Point::new_scale(x1, y1), Point::new_scale(x0, y1) };
    };
    ExPolygon region(rectangle(0., 0., 40., 30.));
    for (Polygon hole : { rectangle(6., 6., 14., 16.), rectangle(22., 10., 34., 20.) }) {
        hole.reverse();
        region.holes.emplace_back(std::move(hole));
    }

    // The lines are turned upright, so the fill advances one column at a time along X.
    auto fill = [&](const std::string &pattern, bool global_fill) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing = spacing;
        filler->angle   = float(angle);
        filler->set_bounding_box(get_extents(region.contour));
        FillParams params;
        params.density     = 1.f;
        params.global_fill = global_fill;
        Surface   surface(stTop, region);
        Polylines lines = filler->fill_surface(&surface, params);
        for (Polyline &line : lines)
            line.rotate(- angle - 0.5 * M_PI);
        return lines;
    };
    auto columns_between = [&](const Polyline &from, const Polyline &to) {
        return std::lround(unscale<double>(to.first_point().x() - from.last_point().x()) / spacing);
    };
    auto goes_up = [](const Polyline &line) { return line.last_point().y() > line.first_point().y(); };

    const Polylines regions = fill("monotonicline", false);
    const Polylines sweep   = fill("monotonicline", true);

    // Monotonic line fills one side of a hole, then goes back to fill the other.
    size_t steps_back = 0;
    for (size_t i = 1; i < regions.size(); ++ i)
        steps_back += columns_between(regions[i - 1], regions[i]) < 0;
    REQUIRE(steps_back > 0);

    size_t lines_sharing_a_column = 0;
    for (size_t i = 1; i < sweep.size(); ++ i) {
        const Polyline &prev = sweep[i - 1];
        const Polyline &line = sweep[i];
        CAPTURE(i);
        const auto step = columns_between(prev, line);
        REQUIRE(step >= 0);
        REQUIRE(step <= 1);
        if (step == 0) {
            // The far side of a hole, met while crossing the surface.
            ++ lines_sharing_a_column;
            CHECK(goes_up(line) == goes_up(prev));
            CHECK((line.first_point().y() > prev.last_point().y()) == goes_up(prev));
        } else
            CHECK(goes_up(line) != goes_up(prev));
    }
    CHECK(lines_sharing_a_column > 0);

    // Only the order and the direction of the lines change.
    auto sorted_lines = [](const Polylines &lines) {
        std::vector<std::array<coord_t, 4>> out;
        for (const Polyline &line : lines) {
            const auto [low, high] = std::minmax(line.first_point(), line.last_point(), [](const Point &a, const Point &b) { return a.y() < b.y(); });
            out.push_back({ low.x(), low.y(), high.x(), high.y() });
        }
        std::sort(out.begin(), out.end());
        return out;
    };
    CHECK(sorted_lines(sweep) == sorted_lines(regions));

    // Rectilinear lines stay joined by their turns along the contour.
    for (const char *pattern : { "rectilinear", "alignedrectilinear" }) {
        CAPTURE(pattern);
        auto steps_back = [&](const Polylines &lines) {
            coord_t furthest = lines.front().first_point().x();
            size_t  steps    = 0;
            for (const Polyline &line : lines)
                for (const Point &point : line.points) {
                    steps += point.x() < furthest - scaled<coord_t>(0.1 * spacing);
                    furthest = std::max(furthest, point.x());
                }
            return steps;
        };
        const Polylines joined = fill(pattern, true);
        REQUIRE(steps_back(fill(pattern, false)) > 0);
        CHECK(steps_back(joined) == 0);
        CHECK(joined.size() < sweep.size() / 2);
        CHECK_THAT(total_length(joined), Catch::Matchers::WithinRel(total_length(fill(pattern, false)), 0.02));
    }
}

// Orca: the top surface fills of the topmost layer, which keep their order, each as its extrusions in print order.
static std::vector<std::vector<const ExtrusionEntity *>> top_surface_fills(const Print &print)
{
    std::vector<std::vector<const ExtrusionEntity *>> fills;
    for (const LayerRegion *region : print.objects().front()->layers().back()->regions())
        for (const ExtrusionEntity *entity : region->fills.entities)
            if (auto *fill = dynamic_cast<const ExtrusionEntityCollection *>(entity); fill && fill->no_sort)
                if (std::any_of(fill->entities.begin(), fill->entities.end(), [](const ExtrusionEntity *ee) { return ee->role() == erTopSolidInfill; }))
                    fills.emplace_back(fill->entities.begin(), fill->entities.end());
    return fills;
}

TEST_CASE("Contour concentric fill follows the outer contour and stops at the holes", "[Fill]")
{
    const double spacing = 0.45;
    ExPolygon    region  = rectangle(0, 0, 30, 20);
    Polygon      hole;
    for (int i = 0; i < 64; ++ i) {
        const double angle = - 2. * PI * i / 64.; // clockwise, so it reads as a hole
        hole.points.emplace_back(Point::new_scale(11. + 4.6 * std::cos(angle), 8. + 4.6 * std::sin(angle)));
    }
    region.holes.emplace_back(hole);
    hole.reverse();

    const PrintConfig       print_config;
    const PrintObjectConfig object_config;
    const bool              variable_width = GENERATE(false, true);
    CAPTURE(variable_width);
    auto fill = [&](const std::string &pattern) {
        std::unique_ptr<Fill> filler(Fill::new_from_type(pattern));
        filler->spacing             = spacing;
        filler->loop_clipping       = scaled<coord_t>(0.04);
        filler->print_config        = &print_config;
        filler->print_object_config = &object_config;
        FillParams params;
        params.density      = 1.f;
        params.layer_height = 0.2;
        params.use_arachne  = variable_width;
        params.dont_adjust  = ! variable_width;
        const Surface surface(stTop, region);
        if (! variable_width)
            return filler->fill_surface(&surface, params);
        const ThickPolylines lines = filler->fill_surface_arachne(&surface, params);
        for (const ThickPolyline &line : lines)
            REQUIRE(line.width.size() == 2 * (line.points.size() - 1));
        return Polylines(lines.begin(), lines.end());
    };
    // Fraction of the length that runs along a side of the rectangle.
    auto along_the_sides = [](const Polylines &lines) {
        double along = 0., all = 0.;
        for (const Polyline &polyline : lines)
            for (const Line &line : polyline.lines()) {
                const Vec2d v = (line.b - line.a).cast<double>();
                all += v.norm();
                if (std::min(std::abs(v.x()), std::abs(v.y())) < 0.02 * v.norm())
                    along += v.norm();
            }
        return along / all;
    };

    CHECK(along_the_sides(fill("concentric")) < 0.9);
    const Polylines lines = fill("contourconcentric");
    CHECK(along_the_sides(lines) > 0.99);
    CHECK(intersection_pl(lines, hole).empty());

    // The hole cuts loops in pieces that reach up to it, and leaves the others whole.
    size_t ends_at_hole = 0, whole = 0;
    for (const Polyline &line : lines) {
        for (const Point &end : { line.first_point(), line.last_point() })
            ends_at_hole += unscale<double>((end - hole.point_projection(end)).cast<double>().norm()) < spacing;
        whole += unscale<double>((line.last_point() - line.first_point()).cast<double>().norm()) < 0.1;
    }
    CHECK(ends_at_hole > 10);
    CHECK(whole > 5);
}

TEST_CASE("Contour concentric top surfaces print their loops in the fill order", "[Fill]")
{
    // Global fill prints the loops in order too, inward.
    const auto [order, global_fill] = GENERATE(table<std::string, int>({ { "outward", 0 }, { "inward", 0 }, { "default", 1 } }));
    CAPTURE(order, global_fill);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{"top_surface_pattern", "contourconcentric"},
                                   {"top_surface_fill_order", order},
                                   {"top_surface_global_fill", global_fill},
                                   {"gap_fill_target", "nowhere"},
                                   {"top_shell_layers", 3},
                                   {"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2}});
    Print print;
    Model model;
    // The hole cuts the inner loops, and the outer contour has a notch.
    Slic3r::Test::init_print({Slic3r::Test::TestMesh::cube_with_concave_hole}, print, model, config);
    print.process();

    const ExPolygons &slices = print.objects().front()->layers().back()->lslices;
    REQUIRE(slices.size() == 1);
    // Where it is nearest to the contour, as a loop is deeper at an inner corner than along its sides.
    auto depth = [&slices](const ExtrusionEntity &entity) {
        double nearest = std::numeric_limits<double>::max();
        for (const Point &p : entity.as_polyline().points)
            nearest = std::min(nearest, unscale<double>((p - slices.front().contour.point_projection(p)).cast<double>().norm()));
        return nearest;
    };
    const auto fills = top_surface_fills(print);
    REQUIRE(fills.size() == 1);
    REQUIRE(fills.front().size() > 10);
    for (size_t i = 1; i < fills.front().size(); ++ i) {
        const double before = depth(*fills.front()[i - 1]);
        const double after  = depth(*fills.front()[i]);
        CAPTURE(i, before, after);
        if (order == "outward")
            CHECK(after < before + 0.1);
        else
            CHECK(after > before - 0.1);
    }
}

TEST_CASE("Global fill prints a spiral along its path across the holes", "[Fill]")
{
    const std::string pattern = GENERATE("archimedeanchords", "octagramspiral");
    const bool        top     = GENERATE(true, false);
    CAPTURE(pattern, top);
    const std::string side = top ? "top" : "bottom";
    // The spiral as printed, with whether its order is kept.
    auto spiral = [&](const std::string &order, int global_fill) {
        auto config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{side + "_surface_pattern", pattern},
                                       {side + "_surface_fill_order", order},
                                       {side + "_surface_global_fill", global_fill},
                                       {"gap_fill_target", "nowhere"}});
        Print print;
        Model model;
        Slic3r::Test::init_print({Slic3r::Test::TestMesh::cube_with_hole}, print, model, config);
        print.process();
        std::vector<Points> paths;
        bool                keeps_order = true;
        for (const Layer *layer : print.objects().front()->layers())
            for (const LayerRegion *region : layer->regions())
                for (const ExtrusionEntity *entity : region->fills.entities)
                    if (auto *fill = dynamic_cast<const ExtrusionEntityCollection *>(entity); fill && fill->role() == (top ? erTopSolidInfill : erBottomSurface)) {
                        keeps_order &= fill->no_sort;
                        for (const ExtrusionEntity *path : fill->entities)
                            paths.emplace_back(path->as_polyline().points);
                    }
        return std::make_pair(paths, keeps_order);
    };
    const auto global = spiral("default", 1);
    REQUIRE(global.first.size() > 1);
    CHECK(global.second);
    CHECK(global.first == spiral("outward", 0).first);
    CHECK_FALSE(spiral("default", 0).second);
}

static double travel_between(const std::vector<const ExtrusionEntity *> &extrusions)
{
    double travel = 0.;
    for (size_t i = 1; i < extrusions.size(); ++ i)
        travel += unscale<double>((extrusions[i]->first_point() - extrusions[i - 1]->last_point()).cast<double>().norm());
    return travel;
}

TEST_CASE("Monotonic line top surfaces print their gap fill next to their lines and keep the lines in order", "[Fill]")
{
    // The slanted legs of the letter A leave gap fill along the walls where the lines end.
    auto slice_letter = [](Print &print, Model &model, const char *gap_fill_target) {
        auto config = DynamicPrintConfig::full_print_config();
        config.set_deserialize_strict({{"top_surface_pattern", "monotonicline"},
                                       {"gap_fill_target", gap_fill_target},
                                       {"filter_out_gap_fill", 0},
                                       {"top_shell_layers", 3},
                                       {"layer_height", 0.2},
                                       {"initial_layer_print_height", 0.2}});
        Slic3r::Test::init_print({Slic3r::Test::TestMesh::A}, print, model, config);
        print.process();
    };
    Print print_without, print_with;
    Model model_without, model_with;
    slice_letter(print_without, model_without, "nowhere");
    slice_letter(print_with, model_with, "topbottom");
    const auto without = top_surface_fills(print_without);
    const auto with    = top_surface_fills(print_with);
    REQUIRE(with.size() == without.size());

    auto   is_gap_fill = [](const ExtrusionEntity *ee) { return ee->role() == erGapFill; };
    size_t gap_fills = 0, gap_fills_before_a_line = 0;
    for (size_t i = 0; i < with.size(); ++ i) {
        std::vector<const ExtrusionEntity *> lines, gaps;
        std::partition_copy(with[i].begin(), with[i].end(), std::back_inserter(gaps), std::back_inserter(lines), is_gap_fill);
        const auto last_line = std::find_if_not(with[i].rbegin(), with[i].rend(), is_gap_fill);
        gap_fills += gaps.size();
        gap_fills_before_a_line += std::count_if(last_line, with[i].rend(), is_gap_fill);
        // The lines are those of the surface without gap fill, in the same order and direction.
        REQUIRE(lines.size() == without[i].size());
        for (size_t j = 0; j < lines.size(); ++ j) {
            CHECK(lines[j]->first_point() == without[i][j]->first_point());
            CHECK(lines[j]->last_point() == without[i][j]->last_point());
        }
        // Printed where they are, the gap fills travel less than printed after the last line.
        if (! gaps.empty()) {
            std::vector<const ExtrusionEntity *> appended = lines;
            appended.insert(appended.end(), gaps.begin(), gaps.end());
            CHECK(travel_between(with[i]) < travel_between(appended));
        }
    }
    REQUIRE(gap_fills > 0);
    CHECK(gap_fills_before_a_line > 0);
}

// Orca: counts the gap fills of the fills that keep their order, and those printed before an extrusion of the fill they touch.
static std::pair<size_t, size_t> gap_fills_and_those_before_an_extrusion_they_touch(const Print &print)
{
    size_t gap_fills = 0, before = 0;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions())
            for (const ExtrusionEntity *entity : region->fills.entities) {
                auto *fill = dynamic_cast<const ExtrusionEntityCollection *>(entity);
                if (fill == nullptr || ! fill->no_sort)
                    continue;
                for (size_t i = 0; i < fill->entities.size(); ++ i) {
                    if (fill->entities[i]->role() != erGapFill)
                        continue;
                    ++ gap_fills;
                    const Polygons gap = fill->entities[i]->polygons_covered_by_width(float(scale_(0.05)));
                    before += std::any_of(fill->entities.begin() + i + 1, fill->entities.end(), [&gap](const ExtrusionEntity *ee) {
                        return ee->role() != erGapFill && ! intersection(gap, ee->polygons_covered_by_width()).empty();
                    });
                }
            }
    return { gap_fills, before };
}

TEST_CASE("Gap fill of a fill that keeps its order prints after the extrusions it touches", "[Fill]")
{
    using Slic3r::Test::TestMesh;
    const auto [pattern_key, pattern, global_fill, target] = GENERATE(table<const char *, const char *, int, const char *>({
        { "internal_solid_infill_pattern", "spiralinset", 0, "everywhere" },
        { "top_surface_pattern", "concentric", 0, "topbottom" },
        { "top_surface_pattern", "monotonic", 0, "topbottom" },
        { "top_surface_pattern", "monotonicline", 0, "topbottom" },
        { "top_surface_pattern", "monotonicline", 1, "topbottom" },
        { "top_surface_pattern", "rectilinear", 1, "topbottom" },
    }));
    // The slanted legs of the V and the hole of the cube leave gap fill next to the lines of each pattern.
    const TestMesh mesh = GENERATE(TestMesh::V, TestMesh::cube_with_hole);
    auto config = DynamicPrintConfig::full_print_config();
    config.set_deserialize_strict({{pattern_key, pattern},
                                   {"top_surface_global_fill", global_fill},
                                   {"gap_fill_target", target},
                                   {"filter_out_gap_fill", 0},
                                   {"layer_height", 0.2},
                                   {"initial_layer_print_height", 0.2}});
    Print print;
    Model model;
    Slic3r::Test::init_print({mesh}, print, model, config);
    print.process();
    const auto [gap_fills, before] = gap_fills_and_those_before_an_extrusion_they_touch(print);
    INFO(pattern << (global_fill ? " with global fill" : "") << " on " << Slic3r::Test::mesh_names.at(mesh));
    REQUIRE(gap_fills > 0);
    CHECK(before == 0);
}

TEST_CASE("Infill lines ending on the same boundary point are joined without a loop around the boundary", "[Fill]")
{
    // Two lines meet the boundary of a 20 mm square at one point, like a gyroid crest touching the wall.
    const ExPolygon square(Polygon({Point::new_scale(0, 0), Point::new_scale(20, 0), Point::new_scale(20, 20), Point::new_scale(0, 20)}));
    Polylines infill{Polyline(Point::new_scale(0, 5), Point::new_scale(10, 0)), Polyline(Point::new_scale(10, 0), Point::new_scale(20, 5))};
    const double lines_length = unscale<double>(infill[0].length() + infill[1].length());

    FillParams params;
    params.density           = 0.2f;
    params.anchor_length     = 1.f;
    params.anchor_length_max = 2.f;
    Polylines out;
    Fill::connect_infill(std::move(infill), square, out, 0.4, params);

    double length = 0.;
    for (const Polyline &polyline : out)
        length += unscale<double>(polyline.length());
    // The lines and at most one anchor at each far end, not the 80 mm boundary.
    CHECK(length < lines_length + 2. * params.anchor_length + 0.1);
}
