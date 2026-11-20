#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "test_helpers.hpp"
#include "test_utils.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/NonplanarTop.hpp"
#include "libslic3r/NonplanarGantryGeometry.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/NonplanarTopSlice.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/SLA/IndexedMesh.hpp"
#include "libslic3r/Format/bbs_3mf.hpp"
#include "libslic3r/Format/ProjectStrategy.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/Semver.hpp"
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <limits>
#include <utility>
#include <memory>
#include <filesystem>
#include <cstddef>
#include <cmath>
#include <string>
#include <sstream>
#include <iomanip>
#include <locale>
#include <set>
#include <vector>
#include <tbb/global_control.h>

using namespace Slic3r;

TEST_CASE("A saved curved project retains collision-checked shell footprints", "[.NonplanarProject]")
{
    const char *path = std::getenv("ORCA_NONPLANAR_PROJECT");
    if (!path) SKIP("Set ORCA_NONPLANAR_PROJECT to a saved curved-top project");
    std::unique_ptr<tbb::global_control> serial_execution;
    if (std::getenv("ORCA_NONPLANAR_PROJECT_SERIAL"))
        serial_execution = std::make_unique<tbb::global_control>(tbb::global_control::max_allowed_parallelism, 1);
    ScopedSlic3rTemporaryDir temporary_dir("nonplanar_project");
    const auto previous_resources = resources_dir();
    set_resources_dir(std::string(TEST_DATA_DIR) + "/../../resources");
    const ScopeGuard restore_resources([&] { set_resources_dir(previous_resources); });
    if (std::getenv("ORCA_NONPLANAR_PROJECT_TRACE")) set_logging_level(3);
    if (const char *log = std::getenv("ORCA_NONPLANAR_PROJECT_LOG")) {
        set_logging_level(3);
        set_logging_file(log);
    }
    DynamicPrintConfig imported;
    ConfigSubstitutionContext substitutions{ForwardCompatibilitySubstitutionRule::Enable};
    PlateDataPtrs plates;
    std::vector<Preset *> presets;
    const ScopeGuard release_import([&] {
        release_PlateData_list(plates);
        for (Preset *preset : presets) delete preset;
    });
    bool is_bbl = false;
    Semver version;
    auto model = Model::read_from_file(path, &imported, &substitutions,
        LoadStrategy::LoadModel | LoadStrategy::LoadConfig | LoadStrategy::AddDefaultInstances,
        &plates, &presets, &is_bbl, &version, nullptr, nullptr, nullptr, 1);
    REQUIRE_FALSE(model.objects.empty());
    Preset::normalize(imported);
    PresetBundle bundle;
    bundle.load_config_model(path, imported, version);
    auto config = bundle.full_config(false);
    if (!plates.empty()) config.apply(plates.front()->config);
    if (const char *shrinkage = std::getenv("ORCA_NONPLANAR_PROJECT_SHRINKAGE_Z")) {
        config.set_deserialize_strict("filament_shrinkage_compensation_z", shrinkage);
        WARN("In-memory Z shrinkage experiment: " << shrinkage << "; saved project unchanged");
    }
    if (std::getenv("ORCA_NONPLANAR_PROJECT_PRECISE_HEAD")) {
        const auto registered = load_sequential_gantry_geometry(config);
        auto geometry = process_nonplanar_gantry_model(registered.model_path);
        REQUIRE(geometry.validation_error().empty());
        for (const auto &band : registered.slices)
            if (band.is_box) geometry.slices.push_back(band);
        std::ostringstream json;
        json.imbue(std::locale::classic());
        json << std::setprecision(17) << "{\"slices\":[";
        for (size_t i = 0; i < geometry.slices.size(); ++i) {
            const auto &band = geometry.slices[i];
            if (i) json << ',';
            json << "{\"height\":" << band.height << ",\"type\":\"" << (band.is_box ? "box" : "convex") << "\",\"polygons\":[";
            for (size_t p = 0; p < band.polygons.size(); ++p) {
                if (p) json << ',';
                json << '"';
                for (const Point &point : band.polygons[p].points)
                    json << unscale<double>(point.x()) << ',' << unscale<double>(point.y()) << ';';
                json << '"';
            }
            json << "]}";
        }
        json << "]}";
        config.set_key_value("sequential_print_gantry_geometry", new ConfigOptionString(json.str()));
        WARN("In-memory toolhead experiment uses exact STL plus registered rod/lid boxes; saved project unchanged");
    }
    if (const char *depth = std::getenv("ORCA_NONPLANAR_PROJECT_DEPTH")) {
        config.set_deserialize_strict("nonplanar_max_height", depth);
        WARN("In-memory curved depth experiment: " << depth << " mm; saved project unchanged");
    }
    if (const char *layers = std::getenv("ORCA_NONPLANAR_PROJECT_LAYERS")) {
        config.set_deserialize_strict("nonplanar_layer_count", layers);
        WARN("In-memory curved layer experiment: " << layers << "; saved project unchanged");
    }
    if (const char *angle = std::getenv("ORCA_NONPLANAR_PROJECT_ANGLE")) {
        config.set_deserialize_strict("nonplanar_max_angle", angle);
        WARN("In-memory curved angle experiment: " << angle << " degrees; saved project unchanged");
    }
    if (const char *mode = std::getenv("ORCA_NONPLANAR_PROJECT_WALL_MODE")) {
        config.set_deserialize_strict("perimeter_layering", mode);
        WARN("In-memory wall-layering experiment: " << mode << "; saved project unchanged");
    }
    Print print;
    print.set_status_silent();
    print.apply(model, config);
    REQUIRE(print.validate().string.empty());
    if (std::getenv("ORCA_NONPLANAR_PROJECT_BANDS")) {
        const auto gantry = load_nonplanar_gantry_geometry(print.config());
        for (size_t i = 0; i < gantry.slices.size(); ++i) {
            const auto &band = gantry.slices[i];
            if (band.height > 2.25) break;
            const BoundingBox bounds = get_extents(band.polygons);
            WARN("Effective gantry band " << i << " height " << band.height << " XY " <<
                 unscale<double>(bounds.min.x()) << "," << unscale<double>(bounds.min.y()) << " .. " <<
                 unscale<double>(bounds.max.x()) << "," << unscale<double>(bounds.max.y()));
        }
        return;
    }
    const char *object_name = std::getenv("ORCA_NONPLANAR_PROJECT_OBJECT");
    const char *planar_object = std::getenv("ORCA_NONPLANAR_PROJECT_PLANAR_OBJECT");
    bool matched_object = false;
    bool all_footprints = true;
    for (const PrintObject *object : print.objects()) {
        if (object_name && object->model_object()->name != object_name) continue;
        matched_object = true;
        CAPTURE(object->model_object()->name);
        const_cast<PrintObject *>(object)->slice();
        WARN("Generated object layers for " << object->model_object()->name << ": " << object->layers().size());
        const auto footprint = nonplanar_top_footprint(*object);
        if (planar_object && object->model_object()->name == planar_object) {
            CHECK(footprint == nullptr);
            CHECK(nonplanar_top_diagnostic(*object).failure == NonplanarTopFailure::SurfaceEligibility);
            continue;
        }
        if (!footprint) {
            all_footprints = false;
            const std::string reason = nonplanar_top_diagnostic(*object).detail;
            WARN("Curved candidate rejected: " << reason);
        } else {
            double area = 0.;
            for (const ExPolygon &polygon : *footprint)
                area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
            WARN("Accepted curved footprint for " << object->model_object()->name << ": " << area << " mm^2");
        }
        CHECK(footprint != nullptr);
    }
    REQUIRE(matched_object);
    if (std::getenv("ORCA_NONPLANAR_PROJECT_EXPORT")) {
        REQUIRE(object_name == nullptr);
        if (all_footprints) {
            WARN("Beginning full saved-plate process and export with unchanged printer scripts");
            set_logging_level(2);
            if (std::getenv("ORCA_NONPLANAR_PROJECT_PROGRESS")) print.set_status_default();
            print.process();
            const auto output = std::filesystem::path(temporary_dir.string()) / "curved.gcode";
            const std::string exported = print.export_gcode(output.string(), nullptr);
            REQUIRE_FALSE(exported.empty());
            CHECK(std::filesystem::file_size(exported) > 0);
            GCodeReader reader;
            reader.apply_config(config);
            size_t curved_moves = 0;
            REQUIRE(reader.parse_file(exported, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
                if (line.cmd_is("G1") && line.extruding(state) && line.dist_XY(state) > 0. &&
                    std::abs(line.dist_Z(state)) > 1e-4)
                    ++curved_moves;
            }));
            WARN("Exported coordinated XYZ extrusion moves: " << curved_moves);
            CHECK(curved_moves > 0);
        } else {
            WARN("Full export not attempted because an object has no accepted curved footprint");
        }
    }
}

namespace {
TriangleMesh shallow_top(float slope = 0.05f)
{
    TriangleMesh mesh = make_cube(20., 12., 4.);
    for (Vec3f &v : mesh.its.vertices)
        if (v.z() > 0.) v.z() = 2.f + v.x() * slope;
    return mesh;
}

DynamicPrintConfig curved_config(bool enabled, unsigned int filaments = 1)
{
    auto c = filaments == 1 ? DynamicPrintConfig::full_print_config() : Test::multifilament_config(filaments);
    c.set_deserialize_strict({
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"nonplanar_layers", enabled ? "1" : "0"},
        {"nonplanar_layer_count", "2"}, {"nonplanar_max_angle", "12"},
        {"nonplanar_max_height", "5"}, {"top_shell_layers", "2"},
        {"top_shell_thickness", "0"}, {"brim_type", "no_brim"},
        {"skirt_loops", "0"}, {"use_relative_e_distances", "1"},
        {"retraction_length", "0"}, {"wipe", "0"}, {"enable_arc_fitting", "disabled"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
            {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]},
            {"height":10,"type":"box","polygons":["-10,-10;10,-10;10,10;-10,10"]}]})"}
    });
    return c;
}

size_t shell_paths(const PrintObject &object)
{
    size_t count = 0;
    std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
            if (path->nonplanar_shell) ++count;
        } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
            for (const auto *child : collection->entities) visit(child);
    };
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions()) visit(&region->fills);
    return count;
}
}

TEST_CASE("Curved top option leaves disabled slicing planar", "[NonplanarTop]")
{
    Print print;
    Model model;
    Test::init_print({shallow_top()}, print, model, curved_config(false));
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) == 0);
}

TEST_CASE("Automatic curved depth leaves room for surface rise without reducing the solid shell", "[NonplanarTop]")
{
    Print print;
    Model model;
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "0"}, {"nonplanar_max_height", "1"},
                                  {"top_shell_layers", "5"}, {"top_shell_thickness", "0.7"}});
    Test::init_print({shallow_top()}, print, model, config);
    const PrintObject &object = *print.objects().front();
    const auto &region = object.printing_region(0).config();
    CHECK(nonplanar_layer_count(region, 0.2) == 1);
    CHECK(region.top_shell_layers.value == 5);
    CHECK(region.top_shell_thickness.value == 0.7);
    print.process();
    REQUIRE(shell_paths(object) > 0);
    size_t solid_foundation_layers = 0;
    std::string foundation_details;
    for (const Layer *layer : object.layers()) {
        // At the model center the top is Z=2.5 and its one curved bead starts
        // at Z=2.3. Four native solid courses therefore end at 1.6..2.2.
        if (layer->print_z < 1.6 - EPSILON || layer->print_z > 2.2 + EPSILON) continue;
        bool solid = false;
        for (const LayerRegion *layer_region : layer->regions())
            for (const Surface &surface : layer_region->fill_surfaces.surfaces)
                if (surface.expolygon.contains(Point(0, 0))) {
                    foundation_details += std::to_string(layer->print_z) + ":" +
                                          std::to_string(int(surface.surface_type)) + "; ";
                    solid |= surface.is_solid();
                }
        if (solid) ++solid_foundation_layers;
    }
    CAPTURE(foundation_details);
    CHECK(solid_foundation_layers == 4);
}

TEST_CASE("Explicit curved layer counts are not silently reduced to fit depth", "[NonplanarTop]")
{
    Print print;
    Model model;
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "5"}, {"nonplanar_max_height", "1"}});
    Test::init_print({shallow_top()}, print, model, config);
    PrintObject &object = *const_cast<PrintObject *>(print.objects().front());
    CHECK(nonplanar_layer_count(object.printing_region(0).config(), 0.2) == 5);
    object.slice();
    CHECK_FALSE(nonplanar_top_footprint(object));
    const auto diagnostic = nonplanar_top_diagnostic(object);
    CHECK(diagnostic.failure == NonplanarTopFailure::SurfaceEligibility);
    CHECK(diagnostic.detail.find("shell thickness plus one layer") != std::string::npos);
    CHECK(nonplanar_top_diagnostic(object).detail == diagnostic.detail);
    config.set_deserialize_strict("nonplanar_layers", "0");
    print.apply(model, config);
    const_cast<PrintObject *>(print.objects().front())->slice();
    const auto disabled = nonplanar_top_diagnostic(*print.objects().front());
    CHECK(disabled.failure == NonplanarTopFailure::None);
    CHECK(disabled.detail.empty());
}

TEST_CASE("Automatic curved candidates are certified against finite toolhead geometry", "[NonplanarTop]")
{
    const bool obstructed = GENERATE(false, true);
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_max_angle", "0"}, {"nonplanar_layer_count", "1"}});
    config.set_deserialize_strict("sequential_print_gantry_geometry", obstructed ? R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":0.01,"polygons":["-2,-2;2,-2;2,2;-2,2"]}]})" : R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":1,"polygons":["100,-2;101,-2;101,2;100,2"]}]})");
    TriangleMesh mesh = make_cube(4., 4., 3.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 2.f + 0.1f * vertex.x();
    Print print;
    Model model;
    Test::init_print({mesh}, print, model, config);
    print.process();
    const auto diagnostic = nonplanar_top_diagnostic(*print.objects().front());
    if (obstructed) {
        CHECK(shell_paths(*print.objects().front()) == 0);
        CHECK(diagnostic.failure == NonplanarTopFailure::Clearance);
        CHECK_FALSE(diagnostic.detail.empty());
        // Later segment failures and local-exclusion retries must not erase
        // the modeled-material and native-bead evidence from the first hit.
        INFO(diagnostic.detail);
        CHECK(diagnostic.detail.find("; obstruction ") != std::string::npos);
        CHECK(diagnostic.detail.find("native perimeter") != std::string::npos);
        const auto warnings = print.objects().front()->step_state_with_warnings(posSlice).warnings;
        const auto fallback = std::find_if(warnings.begin(), warnings.end(), [](const PrintStateBase::Warning &warning) {
            return warning.current && warning.message_id == PrintStateBase::SlicingNonplanarFallback;
        });
        REQUIRE(fallback != warnings.end());
        CHECK(fallback->level == PrintStateBase::WarningLevel::NON_CRITICAL);
    } else {
        CHECK(shell_paths(*print.objects().front()) > 0);
        CHECK(diagnostic.failure == NonplanarTopFailure::None);
        CHECK(diagnostic.detail.empty());
    }
}

TEST_CASE("A flat tip with a widening cone retains a connected gentle top", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["0.5,0;0,0.5;-0.5,0;0,-0.5"]},
        {"height":0.025,"polygons":["0.525,0;0,0.525;-0.525,0;0,-0.525"]},
        {"height":1,"polygons":["1.5,0;0,1.5;-1.5,0;0,-1.5"]}]})");
    TriangleMesh mesh = make_cube(30., 12., 3.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 2.f + .03f * vertex.x();
    Print print;
    Model model;
    Test::init_print({mesh}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    print.process();
    INFO(nonplanar_top_diagnostic(*print.objects().front()).detail);
    CHECK(shell_paths(*print.objects().front()) > 0);
    CHECK(nonplanar_top_diagnostic(*print.objects().front()).failure == NonplanarTopFailure::None);
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("Self-colliding curved courses emit height-banded extrusion", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["0.5,0;0,0.5;-0.5,0;0,-0.5"]},
        {"height":0.025,"polygons":["0.525,0;0,0.525;-0.525,0;0,-0.525"]},
        {"height":1,"polygons":["1.5,0;0,1.5;-1.5,0;0,-1.5"]}]})");
    TriangleMesh mesh = make_cube(20., 12., 4.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 2.f + .08f * vertex.x();
    Print print;
    Model model;
    Test::init_print({mesh}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    REQUIRE(nonplanar_top_footprint(object) != nullptr);
    REQUIRE(shell_paths(object) > 0);
    double lowest = std::numeric_limits<double>::max(), highest = std::numeric_limits<double>::lowest();
    std::function<void(const ExtrusionEntity *)> inspect = [&](const ExtrusionEntity *entity) {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
            if (!path->nonplanar_shell) return;
            double bottom = std::numeric_limits<double>::max(), top = std::numeric_limits<double>::lowest();
            for (const Point3 &point : path->polyline.points) {
                bottom = std::min(bottom, unscale<double>(point.z()));
                top = std::max(top, unscale<double>(point.z()));
            }
            // The 0.025mm band, minus writer/grid reserves, yields 0.023mm
            // fragments; the complete inclined course spans many such bands.
            CHECK(top - bottom <= .023002);
            lowest = std::min(lowest, bottom);
            highest = std::max(highest, top);
        } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
            for (const auto *child : collection->entities) inspect(child);
    };
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions()) inspect(&region->fills);
    CHECK(highest - lowest > .1);
    const std::string gcode = Test::gcode(print);
    REQUIRE_FALSE(gcode.empty());
    bool curved_extrusion = false;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("G1") && line.has_e() && line.e() > 0. && (line.has_x() || line.has_y()))
            curved_extrusion |= std::abs(line.dist_Z(state)) > 1e-4;
    });
    CHECK(curved_extrusion);
}

TEST_CASE("Monotone curved strokes reverse uphill with their exact segment flows", "[NonplanarTop][Regression]")
{
    ExtrusionPath path(erTopSolidInfill, .08, .4, .2);
    path.nonplanar_shell = true;
    path.z_contoured = true;
    path.polyline.points = {Point3(0., 0., scale_(3.)), Point3(scale_(1.), 0., scale_(2.)),
                            Point3(scale_(2.), 0., scale_(2.))};
    path.np_flow = {.75f, 1.25f};
    const auto original = path.polyline.points;
    const auto flows = path.np_flow;
    REQUIRE(orient_nonplanar_path_uphill(path));
    for (size_t i = 0; i < original.size(); ++i)
        CHECK(path.polyline.points[i] == original[original.size() - 1 - i]);
    CHECK(path.np_flow == std::vector<float>{flows[1], flows[0]});
    CHECK_THAT(path.mm3_per_mm, Catch::Matchers::WithinAbs(.08, 1e-12));
    CHECK_FALSE(orient_nonplanar_path_uphill(path));

    path.polyline.points = original;
    path.np_flow.clear();
    path.nonplanar_shell = false;
    CHECK_FALSE(orient_nonplanar_path_uphill(path));
    path.nonplanar_shell = true;
    path.np_flow = {1.f};
    CHECK_FALSE(orient_nonplanar_path_uphill(path));
    path.np_flow.clear();
    path.polyline.points.back().x() = 0; // Closed XY, even with distinct endpoint Z.
    CHECK_FALSE(orient_nonplanar_path_uphill(path));
    path.polyline.points = original;
    path.polyline.points[1].z() = scale_(4.); // Non-monotone, not a directional repair.
    CHECK_FALSE(orient_nonplanar_path_uphill(path));
}

TEST_CASE("Automatic curved clearance fallback preserves the explicit one-course solid foundation", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({{"top_shell_layers", "5"}, {"top_shell_thickness", "0.7"}});
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":0.1,"type":"box","polygons":["-0.5,-20;0.5,-20;0.5,20;-0.5,20"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    TriangleMesh mesh = make_cube(20., 12., 4.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 3.2f + .0325f * vertex.x();
    // The separate, already printed flat bar obstructs the lowest of five
    // curved courses, but the entire single finishing course clears it.
    // This exercises real foundation clearance, not a test hook.
    TriangleMesh bar = make_cube(20., 1., 3.1);
    bar.translate(Vec3f(0.f, 14.f, 0.f));
    mesh.merge(bar);
    std::vector<ExPolygons> one_course_solids;
    for (int count : {5, 1, 0}) {
        CAPTURE(count);
        config.set_deserialize_strict("nonplanar_layer_count", std::to_string(count));
        Print print;
        Model model;
        Test::init_print({mesh}, print, model, config);
        print.process();
        const PrintObject &object = *print.objects().front();
        CHECK(object.printing_region(0).config().nonplanar_layer_count.value == count);
        CHECK(object.printing_region(0).config().top_shell_layers.value == 5);
        if (count == 5) {
            REQUIRE(shell_paths(object) == 0);
            continue;
        }
        REQUIRE(shell_paths(object) > 0);
        std::vector<ExPolygons> solids;
        for (const Layer *layer : object.layers()) {
            ExPolygons layer_solids;
            for (const LayerRegion *region : layer->regions())
                for (const Surface &surface : region->fill_surfaces.surfaces)
                    if (surface.is_solid()) layer_solids.push_back(surface.expolygon);
            solids.push_back(union_ex(layer_solids));
        }
        const auto footprint = nonplanar_top_footprint(object);
        REQUIRE(footprint != nullptr);
        size_t foundation_layers = 0;
        for (size_t layer = 0; layer < solids.size(); ++layer)
            if (object.layers()[layer]->print_z > 1. && !intersection_ex(solids[layer], *footprint).empty())
                ++foundation_layers;
        CHECK(foundation_layers >= 4);
        if (count == 1) {
            one_course_solids = std::move(solids);
        } else {
            REQUIRE(solids.size() == one_course_solids.size());
            for (size_t layer = 0; layer < solids.size(); ++layer) {
                CAPTURE(layer);
                CHECK(diff_ex(one_course_solids[layer], solids[layer]).empty());
                CHECK(diff_ex(solids[layer], one_course_solids[layer]).empty());
            }
        }
    }
}

TEST_CASE("Automatic curved planning prefers wider coverage over a surviving deep patch", "[NonplanarTop][Regression]")
{
    const bool finishing_course_blocked = GENERATE(false, true);
    auto config = curved_config(true);
    config.set_deserialize_strict({{"top_shell_layers", "5"}, {"top_shell_thickness", "0.7"}});
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":0.1,"type":"box","polygons":["-0.5,-20;0.5,-20;0.5,20;-0.5,20"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    TriangleMesh mesh = make_cube(20., 12., 4.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 3.2f + .0325f * vertex.x();
    TriangleMesh clear_roof = mesh;
    clear_roof.translate(Vec3f(30.f, 0.f, 0.f));
    mesh.merge(clear_roof);
    // Only the first roof has an obstacle beside its lower curved courses.
    // The second still succeeds with five courses: a nonempty result alone
    // must not prevent Auto from evaluating wider one-course coverage.
    TriangleMesh bar = make_cube(20., 1., finishing_course_blocked ? 4. : 3.1);
    bar.translate(Vec3f(0.f, 14.f, 0.f));
    mesh.merge(bar);
    ExPolygons deep_footprint, one_course_footprint;
    std::vector<ExPolygons> selected_cuts;
    for (int count : {5, 1, 0}) {
        CAPTURE(count);
        config.set_deserialize_strict("nonplanar_layer_count", std::to_string(count));
        Print print;
        Model model;
        Test::init_print({mesh}, print, model, config);
        auto &object = *const_cast<PrintObject *>(print.objects().front());
        object.slice();
        CHECK(object.printing_region(0).config().nonplanar_layer_count.value == count);
        const auto footprint = nonplanar_top_footprint(object);
        REQUIRE(footprint);
        REQUIRE_FALSE(footprint->empty());
        if (count == (finishing_course_blocked ? 5 : 1)) {
            for (const Layer *layer : object.layers()) {
                const auto cut = nonplanar_top_layer_cut(*layer);
                selected_cuts.push_back(cut ? *cut : ExPolygons{});
            }
        }
        if (count == 5) deep_footprint = *footprint;
        else if (count == 1) {
            one_course_footprint = *footprint;
            if (finishing_course_blocked) {
                CHECK(diff_ex(one_course_footprint, deep_footprint).empty());
                CHECK(diff_ex(deep_footprint, one_course_footprint).empty());
            } else CHECK_FALSE(diff_ex(one_course_footprint, deep_footprint).empty());
        } else {
            CHECK(diff_ex(one_course_footprint, *footprint).empty());
            CHECK(diff_ex(*footprint, one_course_footprint).empty());
            REQUIRE(selected_cuts.size() == object.layers().size());
            for (size_t i = 0; i < selected_cuts.size(); ++i) {
                const auto cut = nonplanar_top_layer_cut(*object.layers()[i]);
                REQUIRE(cut);
                CHECK(diff_ex(selected_cuts[i], *cut).empty());
                CHECK(diff_ex(*cut, selected_cuts[i]).empty());
            }
        }
    }
}

TEST_CASE("An almost flat head envelope bounds its search to the candidate grid", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["0.05,0;0,0.05;-0.05,0;0,-0.05"]},
        {"height":0.001,"polygons":["100000000,0;0,100000000;-100000000,0;0,-100000000"]}]})");
    Print print;
    Model model;
    Test::init_print({shallow_top()}, print, model, config);
    print.process();
    CHECK(shell_paths(*print.objects().front()) == 0);
    CHECK(nonplanar_top_diagnostic(*print.objects().front()).failure != NonplanarTopFailure::None);
}

TEST_CASE("Curved top generates ordered shell paths on a shallow surface", "[NonplanarTop]")
{
    const int geometry_kind = GENERATE(0, 1, 2);
    struct ResourcesGuard {
        std::string original = resources_dir();
        ~ResourcesGuard() { set_resources_dir(original); }
    } resources_guard;
    Print print;
    Model model;
    auto config = curved_config(true);
    if (geometry_kind == 1)
        config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["0.2,0;0.141421,0.141421;0,0.2;-0.141421,0.141421;-0.2,0;-0.141421,-0.141421;0,-0.2;0.141421,-0.141421"]},
            {"height":0.2,"polygons":["-0.25,-0.25;0.25,-0.25;0.25,0.25;-0.25,0.25"]},
            {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]},
            {"height":10,"type":"box","polygons":["-10,-10;10,-10;10,10;-10,10"]}]})");
    if (geometry_kind == 2) {
        const auto resources = std::filesystem::path(__FILE__).parent_path().parent_path().parent_path() / "resources";
        if (!std::filesystem::exists(resources / "data/printer_gantries/prusa3d_coreone_indx_gantry.stl"))
            SKIP("Bundled INDX toolhead geometry is not available in this test package");
        set_resources_dir(resources.string());
        config.set_deserialize_strict("sequential_print_gantry_geometry", "");
        config.set_deserialize_strict("printer_notes", "SEQ_ARRANGE_MODEL_COREONE_INDX");
    }
    CAPTURE(geometry_kind);
    Test::init_print({shallow_top(geometry_kind == 2 ? 0.015f : 0.05f)}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    const_cast<PrintObject *>(print.objects().front())->slice();
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            const auto clipped = to_expolygons(region->slices.surfaces);
            REQUIRE(diff_ex(region->raw_slices, clipped).empty());
            REQUIRE(diff_ex(clipped, region->raw_slices).empty());
        }
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) > 0);
    const std::string gcode = Test::gcode(print);
    REQUIRE_FALSE(gcode.empty());
    bool curved_extrusion = false;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("G1") && line.has_e() && line.e() > 0. && (line.has_x() || line.has_y())) {
            CHECK(line.new_Z(state) >= 0.);
            CHECK(line.new_Z(state) <= 3.1);
            curved_extrusion |= std::abs(line.dist_Z(state)) > 1e-4;
        }
    });
    REQUIRE(curved_extrusion);
}

TEST_CASE("Curved top segment flow survives copying and reversal", "[NonplanarTop]")
{
    ExtrusionPath path(erTopSolidInfill, 0.08, 0.4f, 0.2f);
    path.nonplanar_shell = true;
    path.polyline.append(Point3(0, 0, 0));
    path.polyline.append(Point3(scale_(1.), 0., scale_(0.1)));
    path.polyline.append(Point3(scale_(3.), 0., scale_(0.3)));
    path.np_flow = {0.5f, 1.5f};
    ExtrusionPath copy(path);
    copy.reverse();
    REQUIRE(copy.np_flow.front() == 1.5f);
    REQUIRE_THAT(copy.total_volume(), Catch::Matchers::WithinAbs(0.28, 1e-7));
    REQUIRE_THAT(path.total_volume(), Catch::Matchers::WithinAbs(copy.total_volume(), 1e-7));
}

TEST_CASE("Curved top collision preserves the complete planar slices", "[NonplanarTop]")
{
    Print baseline, rejected;
    Model baseline_model, rejected_model;
    auto config = curved_config(false);
    TriangleMesh obstructed = shallow_top();
    TriangleMesh pillar = make_cube(1., 1., 10.);
    pillar.translate(Vec3f(25.f, 5.f, 0.f));
    obstructed.merge(pillar);
    Test::init_print({obstructed}, baseline, baseline_model, config);
    const_cast<PrintObject *>(baseline.objects().front())->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":0.1,"type":"box","polygons":["-30,-30;30,-30;30,30;-30,30"]}]})");
    Test::init_print({obstructed}, rejected, rejected_model, config);
    const_cast<PrintObject *>(rejected.objects().front())->slice();
    const auto &expected = baseline.objects().front()->layers();
    const auto &actual = rejected.objects().front()->layers();
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < expected.size(); ++i) {
        REQUIRE(actual[i]->lslices.size() == expected[i]->lslices.size());
        for (size_t j = 0; j < expected[i]->lslices.size(); ++j)
            REQUIRE(actual[i]->lslices[j].contour.points == expected[i]->lslices[j].contour.points);
    }
}

TEST_CASE("Curved boundary correction preserves lower tapered walls and first layer details", "[NonplanarTop][Regression]")
{
    TriangleMesh mesh = shallow_top();
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() == 0.f) {
            vertex.x() += vertex.x() < 10.f ? -2.f : 2.f;
            vertex.y() += vertex.y() < 6.f ? -2.f : 2.f;
        }
    TriangleMesh detail = make_cube(0.8, 2., 0.2);
    detail.translate(Vec3f(-4.f, 4.f, 0.f));
    mesh.merge(detail);
    auto config = curved_config(false);
    Print baseline, curved;
    Model model;
    Test::init_print({mesh}, baseline, model, config);
    baseline.get_object(0)->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    curved.apply(model, config);
    curved.get_object(0)->slice();
    REQUIRE(nonplanar_top_footprint(*curved.get_object(0)) != nullptr);
    const auto &expected = baseline.get_object(0)->layers();
    const auto &actual = curved.get_object(0)->layers();
    REQUIRE(actual.size() == expected.size());
    size_t unchanged_layers = 0;
    // The roof begins at Z=2; two 0.2mm curved courses cannot own Z<=1.
    for (size_t i = 0; i < actual.size() && expected[i]->print_z <= 1. + 1e-6; ++i) {
        CAPTURE(i);
        CHECK(diff_ex(actual[i]->lslices, expected[i]->lslices).empty());
        CHECK(diff_ex(expected[i]->lslices, actual[i]->lslices).empty());
        CHECK(diff_ex(actual[i]->regions().front()->raw_slices, expected[i]->regions().front()->raw_slices).empty());
        CHECK(diff_ex(expected[i]->regions().front()->raw_slices, actual[i]->regions().front()->raw_slices).empty());
        ++unchanged_layers;
    }
    CHECK(unchanged_layers == 5);
}

TEST_CASE("Curved boundary correction retains a neighboring layer aligned flat cap", "[NonplanarTop][Regression]")
{
    TriangleMesh mesh = shallow_top();
    TriangleMesh cap = make_cube(3., 12., 3.);
    cap.translate(Vec3f(20.f, 0.f, 0.f));
    mesh.merge(cap);
    auto config = curved_config(false);
    Print baseline, curved;
    Model model;
    Test::init_print({mesh}, baseline, model, config);
    baseline.get_object(0)->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    curved.apply(model, config);
    curved.get_object(0)->slice();
    // The cap meets the shallow roof at exactly Z=3, a 0.2mm layer boundary.
    // Include its near edge, where the transition corridor reaches the cap.
    Polygon cap_interior;
    for (const Vec3d &point : {Vec3d(20.01, 0.01, 3.), Vec3d(22.99, 0.01, 3.),
                              Vec3d(22.99, 11.99, 3.), Vec3d(20.01, 11.99, 3.)}) {
        const Vec3d transformed = curved.get_object(0)->object_to_slice() * point;
        cap_interior.points.push_back(Point::new_scale(transformed.x(), transformed.y()));
    }
    const ExPolygons mask{ExPolygon(cap_interior)};
    const auto &expected = baseline.get_object(0)->layers();
    const auto &actual = curved.get_object(0)->layers();
    REQUIRE(actual.size() == expected.size());
    REQUIRE_THAT(actual.back()->print_z, Catch::Matchers::WithinAbs(3., 1e-6));
    if (nonplanar_top_footprint(*curved.get_object(0)) == nullptr) {
        // A retained cap edge may obstruct a lower curved course. Rejecting
        // that candidate is safe only if the transaction restores the whole
        // planar object, not merely the visible cap or an empty shell cache.
        for (size_t i = 0; i < actual.size(); ++i) {
            CHECK(diff_ex(actual[i]->lslices, expected[i]->lslices).empty());
            CHECK(diff_ex(expected[i]->lslices, actual[i]->lslices).empty());
            REQUIRE(actual[i]->regions().size() == expected[i]->regions().size());
            for (size_t r = 0; r < actual[i]->regions().size(); ++r) {
                const auto *a = actual[i]->regions()[r];
                const auto *e = expected[i]->regions()[r];
                CHECK(diff_ex(a->raw_slices, e->raw_slices).empty());
                CHECK(diff_ex(e->raw_slices, a->raw_slices).empty());
                REQUIRE(a->slices.surfaces.size() == e->slices.surfaces.size());
                for (size_t s = 0; s < a->slices.surfaces.size(); ++s) {
                    CHECK(a->slices.surfaces[s].surface_type == e->slices.surfaces[s].surface_type);
                    CHECK(diff_ex(a->slices.surfaces[s].expolygon, e->slices.surfaces[s].expolygon).empty());
                    CHECK(diff_ex(e->slices.surfaces[s].expolygon, a->slices.surfaces[s].expolygon).empty());
                }
            }
        }
        return;
    }
    const auto expected_cap = intersection_ex(expected.back()->lslices, mask);
    REQUIRE_FALSE(expected_cap.empty());
    const auto replacement = diff_ex(expected_cap, actual.back()->lslices);
    const auto top_owned = nonplanar_top_footprint(*curved.get_object(0));
    REQUIRE(top_owned != nullptr);
    curved.process();
    // Lower curved courses may have different XY ownership from the top.
    // Keep unrelated modeled cap material unchanged at every height; exact
    // same-height replacement of the visible cap is checked separately below.
    Polygons all_course_beads;
    double course_spacing = 0.;
    for (const Layer *owner : curved.get_object(0)->layers())
        for (const LayerRegion *region : owner->regions()) {
            std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                    if (!path->nonplanar_shell) return;
                    append(all_course_beads, offset(Polylines{path->polyline.to_polyline()},
                        float(scale_(0.5 * path->width)), jtRound, DefaultLineMiterLimit, etOpenRound));
                    course_spacing = std::max(course_spacing,
                        double(region->flow(frTopSolidInfill, path->height).spacing()));
                } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
                    for (const ExtrusionEntity *child : collection->entities) visit(child);
                else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity))
                    for (const auto &child : multipath->paths) visit(&child);
                else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const auto &child : loop->paths) visit(&child);
            };
            visit(&region->fills);
        }
    const ExPolygons owned = closing_ex(all_course_beads, float(scale_(0.5 * course_spacing)));
    // This 23 x 12 mm fixture uses the minimum 0.25 mm height-field pitch.
    // Lower foundations may extend their replacement mask by half a cell;
    // the visible cap is separately checked against same-height beads below.
    constexpr double foundation_padding = 0.5 * 0.25;
    const ExPolygons unowned_cap = diff_ex(mask,
        offset_ex(owned, float(scale_(foundation_padding)) + 2.f, jtRound));
    REQUIRE_FALSE(unowned_cap.empty());
    for (size_t li = 0; li < actual.size(); ++li) {
        CAPTURE(li);
        const ExPolygons expected_material = intersection_ex(expected[li]->lslices, unowned_cap);
        const ExPolygons missing = diff_ex(expected_material, actual[li]->lslices);
        double missing_area = 0.;
        for (const ExPolygon &polygon : missing) missing_area += polygon.area();
        INFO("Unowned cap loss mm2 " << missing_area * SCALING_FACTOR * SCALING_FACTOR);
        CHECK(missing.empty());
    }
    const auto area_mm2 = [](const ExPolygons &polygons) {
        double area = 0.;
        for (const ExPolygon &polygon : polygons) area += polygon.area();
        return area * SCALING_FACTOR * SCALING_FACTOR;
    };
    INFO("Removed cap area outside top ownership (mm2): " << area_mm2(diff_ex(replacement, *top_owned)));
    // Intersections quantize boundary crossings to integer coordinates. Bound
    // the two clipping operations spatially by two grid units (0.000002 mm),
    // rather than accepting an area threshold that could hide a long missing strip.
    CHECK(diff_ex(replacement, offset_ex(*top_owned, 2.f, jtRound)).empty());
    // The connected flat cap may legitimately join the curved roof's top
    // course. Verify actual replacement beads at its original height, not
    // merely a projected footprint belonging to a lower curved course.
    Polygons cap_beads;
    // NonplanarTop's kCollinearTol permits a simplified segment to differ
    // from its sampled surface by 0.005mm. Test that documented geometric
    // error budget, including segments crossing the roof/cap junction.
    constexpr double cap_z_tolerance = 0.005;
    double maximum_spacing = 0.;
    for (const Layer *layer : curved.get_object(0)->layers())
        for (const LayerRegion *region : layer->regions()) {
            std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                    if (!path->nonplanar_shell) return;
                    Polylines cap_runs;
                    for (size_t i = 1; i < path->polyline.points.size(); ++i) {
                        const auto &a = path->polyline.points[i - 1];
                        const auto &b = path->polyline.points[i];
                        // A segment crossing from the sloped roof onto the
                        // cap still deposits its terminal portion at cap
                        // height. Clip that portion, rather than rejecting
                        // the whole segment because its other end is lower.
                        const double za = layer->print_z + unscale<double>(a.z());
                        const double zb = layer->print_z + unscale<double>(b.z());
                        double begin = 0., end = 1.;
                        if (std::abs(zb - za) < 1e-12) {
                            if (std::abs(za - 3.) > cap_z_tolerance) continue;
                        } else {
                            const double t0 = (3. - cap_z_tolerance - za) / (zb - za);
                            const double t1 = (3. + cap_z_tolerance - za) / (zb - za);
                            begin = std::max(0., std::min(t0, t1));
                            end = std::min(1., std::max(t0, t1));
                            if (begin >= end) continue;
                        }
                        const Vec2d start = unscale(a.to_point());
                        const Vec2d delta = unscale(b.to_point()) - start;
                        const Point first = Point::new_scale(start.x() + begin * delta.x(), start.y() + begin * delta.y());
                        const Point last = Point::new_scale(start.x() + end * delta.x(), start.y() + end * delta.y());
                        if (first == last) continue;
                        if (!cap_runs.empty() && cap_runs.back().points.back() == first)
                            cap_runs.back().points.push_back(last);
                        else
                            cap_runs.emplace_back(Points{first, last});
                        maximum_spacing = std::max(maximum_spacing, double(region->flow(frTopSolidInfill, path->height).spacing()));
                    }
                    // Match the swept-bead footprint used by the planner,
                    // including continuous joins and the bead's end radius.
                    append(cap_beads, offset(cap_runs, float(scale_(0.5 * path->width)),
                        jtRound, DefaultLineMiterLimit, etOpenRound));
                } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
                    for (const auto *child : collection->entities) visit(child);
                else if (const auto *multipath = dynamic_cast<const ExtrusionMultiPath *>(entity))
                    for (const auto &child : multipath->paths) visit(&child);
                else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                    for (const auto &child : loop->paths) visit(&child);
            };
            visit(&region->fills);
        }
    // Match the planner's bead-coverage closure, which bridges only ordinary
    // sub-spacing raster gaps, while requiring the entire removed cap area.
    const auto deposited_cap = closing_ex(cap_beads, float(scale_(0.5 * maximum_spacing)));
    INFO("Removed cap area without same-height beads (mm2): " << area_mm2(diff_ex(replacement, deposited_cap)));
    // kCollinearTol bounds 3D distance, not just vertical error. A clipped
    // segment's footprint may consequently differ in XY by that same
    // distance. Require all replacement material within this spatial budget;
    // an area threshold would incorrectly accept a long missing thin strip.
    const auto bounded_cap = offset_ex(deposited_cap, float(scale_(cap_z_tolerance)), jtRound);
    CHECK(diff_ex(replacement, bounded_cap).empty());
}

TEST_CASE("Height-band repair preserves both slopes of one connected curved top", "[NonplanarTop][Regression]")
{
    indexed_triangle_set shape;
    for (float z : {0.f, 1.f})
        for (float y : {0.f, 12.f})
            for (float x : {0.f, 20.f, 40.f})
                shape.vertices.emplace_back(x, y, z == 0.f ? 0.f :
                    2.f + 0.015f * std::min(x, 20.f) + 0.15f * std::max(0.f, x - 20.f));
    for (int i = 0; i < 2; ++i) {
        shape.indices.emplace_back(i, i + 4, i + 1);
        shape.indices.emplace_back(i, i + 3, i + 4);
        shape.indices.emplace_back(i + 6, i + 7, i + 10);
        shape.indices.emplace_back(i + 6, i + 10, i + 9);
        shape.indices.emplace_back(i, i + 1, i + 7);
        shape.indices.emplace_back(i, i + 7, i + 6);
        shape.indices.emplace_back(i + 3, i + 9, i + 10);
        shape.indices.emplace_back(i + 3, i + 10, i + 4);
    }
    shape.indices.emplace_back(0, 6, 9);
    shape.indices.emplace_back(0, 9, 3);
    shape.indices.emplace_back(2, 5, 11);
    shape.indices.emplace_back(2, 11, 8);
    auto config = curved_config(true);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.65,-0.65;0.65,-0.65;0.65,0.65;-0.65,0.65"]},
        {"height":0.2,"polygons":["-0.35,-0.35;0.35,-0.35;0.35,0.35;-0.35,0.35"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    Print print;
    Model model;
    Test::init_print({TriangleMesh(shape)}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    const auto cover = nonplanar_top_footprint(object);
    INFO(nonplanar_top_diagnostic(object).detail);
    REQUIRE(cover != nullptr);
    const Vec3d safe = object.object_to_slice() * Vec3d(10., 6., 0.);
    CHECK(std::any_of(cover->begin(), cover->end(), [&](const ExPolygon &polygon) {
        return polygon.contains(Point::new_scale(safe.x(), safe.y()));
    }));
    const Vec3d obstructed = object.object_to_slice() * Vec3d(30., 6., 0.);
    CHECK(std::any_of(cover->begin(), cover->end(), [&](const ExPolygon &polygon) {
        return polygon.contains(Point::new_scale(obstructed.x(), obstructed.y()));
    }));
    CHECK(shell_paths(object) > 0);
    const std::string gcode = Test::gcode(print);
    CHECK_FALSE(gcode.empty());
    bool curved_extrusion = false;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("G1") && line.has_e() && line.e() > 0. && (line.has_x() || line.has_y()))
            curved_extrusion |= std::abs(line.dist_Z(state)) > 1e-4;
    });
    CHECK(curved_extrusion);
}

TEST_CASE("Rejecting an obstructed curved patch preserves a separated safe patch", "[NonplanarTop][Regression]")
{
    if (std::getenv("ORCA_NONPLANAR_PROJECT_TRACE")) set_logging_level(3);
    const int obstructed_count = GENERATE(1, 10);
    const bool matching_top_height = GENERATE(false, true);
    CAPTURE(obstructed_count);
    CAPTURE(matching_top_height);
    TriangleMesh mesh = shallow_top(0.015f);
    // Collections from distinct patches may merge at a common owner layer.
    // Their path provenance must survive those owning-pointer transfers.
    if (matching_top_height)
        for (Vec3f &vertex : mesh.its.vertices)
            if (vertex.z() > 0.) vertex.z() += 2.8f;
    const TriangleMesh safe_mesh = mesh;
    for (int i = 0; i < obstructed_count; ++i) {
        TriangleMesh obstructed = shallow_top(0.15f);
        if (matching_top_height)
            for (Vec3f &vertex : obstructed.its.vertices)
                if (vertex.z() > 0.) vertex.z() += .1f;
        obstructed.translate(Vec3f(35.f + 30.f * i, 0.f, 0.f));
        mesh.merge(obstructed);
        // A tall planar neighbor remains a real upper-head obstruction even
        // when the inclined patch's own beads are reordered safely.
        TriangleMesh pillar = make_cube(20., 1., 12.);
        pillar.translate(Vec3f(35.f + 30.f * i, 14.f, 0.f));
        mesh.merge(pillar);
    }
    auto config = curved_config(false);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.3,-0.3;0.3,-0.3;0.3,0.3;-0.3,0.3"]},
        {"height":0.1,"type":"box","polygons":["-1,-20;1,-20;1,20;-1,20"]},
        {"height":0.2,"polygons":["-0.35,-0.35;0.35,-0.35;0.35,0.35;-0.35,0.35"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    if (matching_top_height) {
        auto safe_config = config;
        safe_config.set_deserialize_strict("nonplanar_layers", "1");
        Print safe;
        Model safe_model;
        Test::init_print({safe_mesh}, safe, safe_model, safe_config);
        safe.get_object(0)->slice();
        REQUIRE(nonplanar_top_footprint(*safe.get_object(0)) != nullptr);
    }
    Print baseline, curved;
    Model model;
    Test::init_print({mesh}, baseline, model, config);
    baseline.get_object(0)->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    curved.apply(model, config);
    curved.get_object(0)->slice();
    const auto cover = nonplanar_top_footprint(*curved.get_object(0));
    REQUIRE(cover != nullptr);
    REQUIRE_FALSE(cover->empty());
    Polygon rejected_region;
    const double rejected_end = 56. + 30. * (obstructed_count - 1);
    for (const Vec3d &point : {Vec3d(34., -1., 0.), Vec3d(rejected_end, -1., 0.),
                              Vec3d(rejected_end, 13., 0.), Vec3d(34., 13., 0.)}) {
        const Vec3d transformed = curved.get_object(0)->object_to_slice() * point;
        rejected_region.points.push_back(Point::new_scale(transformed.x(), transformed.y()));
    }
    const ExPolygons mask{ExPolygon(rejected_region)};
    CHECK(intersection_ex(*cover, mask).empty());
    const auto &expected = baseline.get_object(0)->layers();
    const auto &actual = curved.get_object(0)->layers();
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < actual.size(); ++i) {
        CAPTURE(i);
        const auto retained = intersection_ex(expected[i]->lslices, mask);
        const auto missing = diff_ex(retained, actual[i]->lslices);
        for (const ExPolygon &polygon : missing) {
            const BoundingBox box = polygon.contour.bounding_box();
            INFO("Missing mm2 " << polygon.area() * SCALING_FACTOR * SCALING_FACTOR <<
                " bounds " << unscale<double>(box.min.x()) << ',' << unscale<double>(box.min.y()) <<
                " to " << unscale<double>(box.max.x()) << ',' << unscale<double>(box.max.y()));
            CHECK(polygon.empty());
        }
        CHECK(diff_ex(intersection_ex(actual[i]->lslices, mask), retained).empty());
        CHECK(diff_ex(actual[i]->regions().front()->raw_slices, to_expolygons(actual[i]->regions().front()->slices.surfaces)).empty());
    }
}

TEST_CASE("Disabling curved tops regenerates the planar slicing state", "[NonplanarTop]")
{
    Print print;
    Model model;
    auto config = curved_config(true);
    Test::init_print({shallow_top()}, print, model, config);
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) > 0);
    config.set_deserialize_strict("nonplanar_layers", "0");
    print.apply(model, config);
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) == 0);
    Print baseline;
    Model baseline_model;
    Test::init_print({shallow_top()}, baseline, baseline_model, config);
    baseline.process();
    const auto &actual = print.objects().front()->layers();
    const auto &expected = baseline.objects().front()->layers();
    REQUIRE(actual.size() == expected.size());
    for (size_t i = 0; i < actual.size(); ++i) {
        REQUIRE(diff_ex(actual[i]->lslices, expected[i]->lslices).empty());
        REQUIRE(diff_ex(expected[i]->lslices, actual[i]->lslices).empty());
    }
}

TEST_CASE("Finite nozzle tips export repaired curved courses within their contact allowance", "[NonplanarTop]")
{
    Print print;
    Model model;
    auto config = curved_config(true);
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.2,-0.2;0.2,-0.2;0.2,0.2;-0.2,0.2"]},
        {"height":0.2,"polygons":["-0.25,-0.25;0.25,-0.25;0.25,0.25;-0.25,0.25"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    Test::init_print({shallow_top(0.1f)}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) > 0);
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("Separated curved patches retain their owning material regions", "[NonplanarTop][Multifilament]")
{
    auto config = curved_config(true, 2);
    Print print;
    Model model;
    Test::init_print({shallow_top()}, print, model, config);
    auto *object = model.objects.front();
    object->volumes.front()->config.set("extruder", 1);
    auto *second = object->add_volume(shallow_top());
    second->config.set("extruder", 2);
    second->set_offset(second->get_offset() + Vec3d(30., 0., 0.));
    REQUIRE(second->id() != object->volumes.front()->id());
    print.apply(model, config);
    REQUIRE(print.objects().front()->num_printing_regions() == 2);
    print.process();
    std::set<int> curved_materials;
    for (const Layer *layer : print.objects().front()->layers())
        for (const LayerRegion *region : layer->regions()) {
            std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
                if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
                    if (path->nonplanar_shell)
                        curved_materials.insert(region->region().config().top_surface_filament_id.value);
                } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
                    for (const auto *child : collection->entities) visit(child);
            };
            visit(&region->fills);
        }
    const std::set<int> expected_materials{1, 2};
    REQUIRE(curved_materials == expected_materials);
}

TEST_CASE("Curved shells preserve brick walls and contour only retained surfaces", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({{"perimeter_layering", "brick"}, {"staggered_perimeters", "1"},
        {"wall_loops", "3"}, {"seam_slope_type", "all"}, {"seam_slope_conditional", "0"},
        {"before_layer_change_gcode", ""}, {"layer_change_gcode", "G92 E0"},
        {"top_surface_z_mode", "disabled"}, {"zaa_enabled", "0"}});
    Print baseline;
    Model model;
    Test::init_print({shallow_top()}, baseline, model, config);
    auto *second = model.objects.front()->add_volume(shallow_top(0.5f));
    second->set_offset(Vec3d(35., 0., 0.));
    model.objects.front()->instances.front()->set_offset(Vec3d(60., 60., 0.));
    baseline.apply(model, config);
    baseline.process();
    config.set_deserialize_strict({{"top_surface_z_mode", "z_contouring"}, {"zaa_enabled", "1"}});
    Print contoured;
    contoured.apply(model, config);
    INFO(contoured.validate().string);
    REQUIRE(contoured.validate().string.empty());
    contoured.process();
    struct Paths { std::vector<Points3> shells; size_t brick = 0; size_t contour = 0; };
    const auto collect = [](const Print &print) {
        Paths paths;
        const auto visit_path = [&](const ExtrusionPath &path) {
            if (path.nonplanar_shell) paths.shells.push_back(path.polyline.points);
            if (path.staggered_perimeter) ++paths.brick;
            if (path.contour_z_generated && !path.nonplanar_shell) ++paths.contour;
        };
        std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
            if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) visit_path(*path);
            else if (const auto *loop = dynamic_cast<const ExtrusionLoop *>(entity))
                for (const auto &path : loop->paths) visit_path(path);
            else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
                for (const auto *child : collection->entities) visit(child);
        };
        for (const Layer *layer : print.objects().front()->layers())
            for (const LayerRegion *region : layer->regions()) {
                visit(&region->fills);
                visit(&region->perimeters);
            }
        return paths;
    };
    const auto before = collect(baseline);
    const auto after = collect(contoured);
    REQUIRE_FALSE(before.shells.empty());
    CHECK(after.shells == before.shells);
    CHECK(after.brick > 0);
    CHECK(after.contour > 0);
    CHECK(before.contour == 0);
    CHECK(contoured.objects().front()->printing_region(0).config().seam_slope_type.value == SeamScarfType::All);
    GCodeProcessorResult result;
    REQUIRE_FALSE(Test::gcode(contoured, &result).empty());
    CHECK(result.print_statistics.total_seam_scarf_distance > 0.);
}

TEST_CASE("Curved patches crossing material boundaries retain each planar region", "[NonplanarTop][Multifilament]")
{
    const bool disabled_neighbor = GENERATE(false, true);
    auto config = curved_config(false, 2);
    Print baseline;
    Model model;
    Test::init_print({shallow_top()}, baseline, model, config);
    auto *object = model.objects.front();
    object->volumes.front()->config.set("extruder", 1);
    auto *second = object->add_volume(shallow_top());
    second->config.set("extruder", 2);
    if (disabled_neighbor)
        second->config.set("nonplanar_layers", false);
    second->set_offset(second->get_offset() + Vec3d(20., 0., 0.));
    REQUIRE(second->id() != object->volumes.front()->id());
    baseline.apply(model, config);
    REQUIRE(baseline.get_object(0)->num_printing_regions() == 2);
    baseline.get_object(0)->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    Print curved;
    curved.apply(model, config);
    curved.get_object(0)->slice();
    const auto &actual = curved.get_object(0)->layers();
    const auto &expected = baseline.get_object(0)->layers();
    REQUIRE(actual.size() == expected.size());
    const std::string reason = nonplanar_top_clip_slices(*curved.get_object(0));
    CHECK(reason.find("material or modifier boundary") != std::string::npos);
    for (size_t l = 0; l < actual.size(); ++l) {
        REQUIRE(actual[l]->regions().size() == expected[l]->regions().size());
        for (size_t r = 0; r < actual[l]->regions().size(); ++r) {
            const auto a = to_expolygons(actual[l]->regions()[r]->slices.surfaces);
            const auto e = to_expolygons(expected[l]->regions()[r]->slices.surfaces);
            CHECK(diff_ex(a, e).empty());
            CHECK(diff_ex(e, a).empty());
        }
    }
}

TEST_CASE("Elevated curved gantry clearance preserves a separated foreign region", "[NonplanarTop][Multifilament][Regression]")
{
    auto config = curved_config(false, 2);
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":0.2,"type":"box","polygons":["-2.5,-2.5;2.5,-2.5;2.5,2.5;-2.5,2.5"]}]})");
    Print baseline, curved;
    Model model;
    Test::init_print({shallow_top()}, baseline, model, config);
    auto *object = model.objects.front();
    object->volumes.front()->config.set("extruder", 1);
    auto *neighbor = object->add_volume(shallow_top());
    neighbor->config.set("extruder", 2);
    neighbor->config.set("nonplanar_layers", false);
    // The 1mm gap is beyond the tip ownership margin but within the elevated
    // band's 2.5mm reach. The neighbor's high edge faces the source's low end.
    neighbor->set_offset(neighbor->get_offset() + Vec3d(-21., 0., 0.));
    baseline.apply(model, config);
    baseline.get_object(0)->slice();
    config.set_deserialize_strict("nonplanar_layers", "1");
    curved.apply(model, config);
    curved.get_object(0)->slice();
    const auto &actual = curved.get_object(0)->layers();
    const auto &expected = baseline.get_object(0)->layers();
    REQUIRE(actual.size() == expected.size());
    size_t checked = 0;
    for (size_t l = 0; l < actual.size(); ++l) {
        REQUIRE(actual[l]->regions().size() == expected[l]->regions().size());
        for (size_t r = 0; r < actual[l]->regions().size(); ++r) {
            const LayerRegion *a = actual[l]->regions()[r];
            const LayerRegion *e = expected[l]->regions()[r];
            if (a->region().config().top_surface_filament_id.value != 2) continue;
            const auto actual_slices = to_expolygons(a->slices.surfaces);
            const auto expected_slices = to_expolygons(e->slices.surfaces);
            CHECK(diff_ex(actual_slices, expected_slices).empty());
            CHECK(diff_ex(expected_slices, actual_slices).empty());
            CHECK(diff_ex(a->raw_slices, e->raw_slices).empty());
            CHECK(diff_ex(e->raw_slices, a->raw_slices).empty());
            ++checked;
        }
    }
    // Both a collision-checked source shell and transactional planar fallback
    // are permitted; neither may edit the foreign material's staircase.
    REQUIRE(checked > 0);
}

TEST_CASE("Unsafe ordinary contours export completely at verified planar height", "[NonplanarTop][Regression]")
{
    auto config = curved_config(false);
    config.set_deserialize_strict({{"machine_start_gcode", "G90\nM83\nG1 X10 Y10 Z5"},
        {"machine_end_gcode", ""}, {"before_layer_change_gcode", ""}, {"layer_change_gcode", ""},
        {"z_hop", "0"}, {"top_surface_z_mode", "z_contouring"}, {"zaa_enabled", "1"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.01,-0.01;0.01,-0.01;0.01,0.01;-0.01,0.01"]},
            {"height":0.02,"type":"box","polygons":["-0.3,-0.3;0.3,-0.3;0.3,0.3;-0.3,0.3"]}]})"}});
    Print print;
    Model model;
    Test::init_print({Test::cube(1.)}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    const auto &layers = print.get_object(0)->layers();
    REQUIRE(layers.size() >= 3);
    // A known deposited shell at Z=.5 obstructs the upper band of the
    // ordinary contour at Z=.47; its original nominal layer Z=.6 is clear.
    // The .03mm tip contact is allowed, but the elevated band still collides.
    ExtrusionPath shell(erTopSolidInfill, 0.08, 0.4, 0.2);
    shell.nonplanar_shell = true;
    shell.z_contoured = true;
    shell.polyline.points = {Point3(coord_t(scale_(10.)), coord_t(0), coord_t(scale_(0.3))),
                            Point3(coord_t(scale_(11.)), coord_t(0), coord_t(scale_(0.3)))};
    ExtrusionEntityCollection first_course;
    first_course.no_sort = true;
    first_course.append(shell);
    layers.front()->regions().front()->fills.append(first_course);
    ExtrusionPath contour(erTopSolidInfill, 0.08, 0.4, 0.2);
    contour.z_contoured = true;
    contour.contour_z_generated = true;
    contour.polyline.points = {Point3(coord_t(scale_(10.)), coord_t(0), coord_t(scale_(-0.13))),
                              Point3(coord_t(scale_(11.)), coord_t(0), coord_t(scale_(-0.13)))};
    ExtrusionEntityCollection last_course;
    last_course.no_sort = true;
    last_course.append(contour);
    layers[2]->regions().front()->fills.append(last_course);
    const std::string gcode = Test::gcode(print);
    const auto marker = gcode.find("; Ordinary Z contour restored to planar height for toolhead clearance");
    REQUIRE(marker != std::string::npos);
    bool saw_complete_path = false;
    bool after_marker = false;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.raw().find("Ordinary Z contour restored to planar height") != std::string::npos) after_marker = true;
        if (!after_marker || saw_complete_path || !line.cmd_is("G1") || !line.has(E) || line.e() <= 0. || line.dist_XY(state) <= 0.) return;
        CHECK_THAT(line.new_Z(state), Catch::Matchers::WithinAbs(0.6, 1e-5));
        CHECK_THAT(line.dist_XY(state), Catch::Matchers::WithinAbs(1., 1e-5));
        saw_complete_path = true;
    });
    REQUIRE(saw_complete_path);
    CHECK(print.get_object(0)->printing_region(0).config().zaa_enabled.value);
    const auto *stored_course = dynamic_cast<const ExtrusionEntityCollection *>(layers[2]->regions().front()->fills.entities.back());
    REQUIRE(stored_course != nullptr);
    const auto *stored = dynamic_cast<const ExtrusionPath *>(stored_course->entities.front());
    REQUIRE(stored != nullptr);
    CHECK(stored->contour_z_generated);
    CHECK(stored->z_contoured);
    CHECK(stored->polyline.points == contour.polyline.points);
}

TEST_CASE("Curved-job contour transactions restore native paths before conflicting raised skin is emitted", "[NonplanarTop][Regression]")
{
    const bool varying_widths = GENERATE(false, true);
    auto config = curved_config(true);
    config.set_deserialize_strict({{"top_surface_z_mode", "z_contouring"}, {"zaa_enabled", "1"},
        {"zaa_min_z", "0.05"}, {"wall_loops", "3"}});
    Print print;
    Model model;
    Test::init_print({shallow_top()}, print, model, config);
    auto *steep = model.objects.front()->add_volume(shallow_top(0.5f));
    steep->set_offset(Vec3d(35., 0., 0.));
    print.apply(model, config);
    print.process();
    REQUIRE(shell_paths(*print.get_object(0)) > 0);
    const auto &layers = print.get_object(0)->layers();
    const auto found = std::find_if(layers.begin(), layers.end(), [](const Layer *layer) {
        return std::abs(layer->print_z - 2.4) < 1e-6;
    });
    REQUIRE(found != layers.end());
    Layer *layer = *found;
    ExtrusionPath wall(erPerimeter, 0.08, 0.4, 0.2);
    wall.polyline.points = {Point3(coord_t(scale_(50.)), coord_t(0), coord_t(0)),
                           Point3(coord_t(scale_(51.)), coord_t(0), coord_t(0))};
    layer->regions().front()->perimeters.append(wall);
    ExtrusionPath skin(erTopSolidInfill, 0.08, 0.4, 0.2);
    skin.polyline.points = {Point3(coord_t(scale_(50.)), coord_t(scale_(0.2)), coord_t(0)),
                           Point3(coord_t(scale_(51.)), coord_t(scale_(0.2)), coord_t(0))};
    layer->regions().front()->fills.append(skin);
    if (varying_widths) {
        // Exercise both reused footprint widths and the bounded cache's
        // uncached overflow without changing the contour rollback contract.
        for (int i = 0; i < 12; ++i) {
            ExtrusionPath additional = wall;
            additional.width = 0.35f + 0.01f * i;
            layer->regions().front()->perimeters.append(additional);
            layer->regions().front()->perimeters.append(additional);
        }
    }
    std::vector<ExtrusionPath *> paths;
    std::function<void(ExtrusionEntity *)> visit = [&](ExtrusionEntity *entity) {
        if (auto *path = dynamic_cast<ExtrusionPath *>(entity)) paths.push_back(path);
        else if (auto *loop = dynamic_cast<ExtrusionLoop *>(entity))
            for (auto &path : loop->paths) paths.push_back(&path);
        else if (auto *collection = dynamic_cast<ExtrusionEntityCollection *>(entity))
            for (auto *child : collection->entities) visit(child);
    };
    for (LayerRegion *region : layer->regions()) {
        visit(&region->fills);
        visit(&region->perimeters);
    }
    std::vector<ExtrusionPath> original;
    size_t eligible = 0;
    for (const ExtrusionPath *path : paths) {
        original.push_back(*path);
        if (path->role() == erTopSolidInfill && !path->z_contoured && !path->nonplanar_shell)
            ++eligible;
    }
    REQUIRE(eligible > 0);
    // Deliberately request a raised finishing skin over otherwise unchanged
    // native walls. A per-path writer fallback would be too late once that
    // skin printed; the layer transaction must restore every changed path.
    TriangleMesh raised = make_cube(200., 200., layer->print_z + 0.05);
    raised.translate(Vec3f(-100.f, -100.f, 0.f));
    sla::IndexedMesh surface(raised);
    layer->make_contour_z(surface);
    REQUIRE(paths.size() == original.size());
    for (size_t i = 0; i < paths.size(); ++i) {
        CHECK(paths[i]->polyline.points == original[i].polyline.points);
        CHECK(paths[i]->z_contoured == original[i].z_contoured);
        CHECK(paths[i]->contour_z_generated == original[i].contour_z_generated);
        CHECK(paths[i]->height == original[i].height);
        CHECK(paths[i]->mm3_per_mm == original[i].mm3_per_mm);
    }
    CHECK(print.get_object(0)->printing_region(0).config().zaa_enabled.value);
}

TEST_CASE("Final path optimization preserves curved clearance boundaries only where needed", "[NonplanarTop][Regression]")
{
    const char *arc_fitting = GENERATE("disabled", "enabled");
    auto config = curved_config(true);
    config.set_deserialize_strict("resolution", "0.01");
    config.set_deserialize_strict("enable_arc_fitting", arc_fitting);
    Print print;
    Model model;
    Test::init_print({shallow_top()}, print, model, config);
    print.process();
    Layer *affected = nullptr;
    std::shared_ptr<const ExPolygons> cut;
    for (Layer *layer : print.get_object(0)->layers()) {
        cut = nonplanar_top_layer_cut(*layer);
        if (cut && !cut->empty()) { affected = layer; break; }
    }
    REQUIRE(affected != nullptr);
    const Point anchor = cut->front().contour.points.front();
    const coord_t unit = scale_(1.), jog = scale_(0.001);
    ExtrusionPath near(erTopSolidInfill, 0.08, 0.4, 0.2);
    near.polyline.points = {Point3(anchor.x(), anchor.y(), coord_t(0)),
        Point3(anchor.x() + unit, anchor.y() + jog, coord_t(0)),
        Point3(anchor.x() + 2 * unit, anchor.y(), coord_t(0))};
    ExtrusionPath far = near;
    for (Point3 &point : far.polyline.points) {
        point.x() += scale_(1000.);
        point.y() += scale_(1000.);
    }
    LayerRegion *region = affected->regions().front();
    region->fills.append(near);
    auto *near_stored = dynamic_cast<ExtrusionPath *>(region->fills.entities.back());
    region->fills.append(far);
    auto *far_stored = dynamic_cast<ExtrusionPath *>(region->fills.entities.back());
    REQUIRE(near_stored != nullptr);
    REQUIRE(far_stored != nullptr);
    region->simplify_infill_extrusion_entity();
    CHECK(near_stored->polyline.points == near.polyline.points);
    CHECK(near_stored->polyline.fitting_result.empty());
    CHECK(far_stored->polyline.points.size() == 2);
}
