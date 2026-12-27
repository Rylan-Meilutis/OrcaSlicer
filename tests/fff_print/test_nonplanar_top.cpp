#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "test_helpers.hpp"
#include "test_utils.hpp"
#include "libslic3r/Arrange.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCode/NonplanarService.hpp"
#include "libslic3r/GCode/ToolOrdering.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/ModelArrange.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/NonplanarTop.hpp"
#include "libslic3r/NonplanarGantryGeometry.hpp"
#include "libslic3r/SequentialGantryGeometry.hpp"
#include "libslic3r/SlicesToTriangleMesh.hpp"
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
#include <array>
#include <algorithm>
#include <functional>
#include <limits>
#include <utility>
#include <memory>
#include <filesystem>
#include <cstddef>
#include <cmath>
#include <string>
#include <chrono>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <locale>
#include <set>
#include <vector>
#include <tbb/global_control.h>

using namespace Slic3r;

namespace {
size_t shell_paths(const PrintObject &object);
}

TEST_CASE("A saved curved project retains collision-checked shell footprints", "[.NonplanarProject]")
{
    const char *path = std::getenv("ORCA_NONPLANAR_PROJECT");
    if (!path) SKIP("Set ORCA_NONPLANAR_PROJECT to a saved curved-top project");
    std::unique_ptr<tbb::global_control> execution_limit;
    if (std::getenv("ORCA_NONPLANAR_PROJECT_SERIAL"))
        execution_limit = std::make_unique<tbb::global_control>(tbb::global_control::max_allowed_parallelism, 1);
    else if (const char *threads = std::getenv("ORCA_NONPLANAR_PROJECT_THREADS"))
        execution_limit = std::make_unique<tbb::global_control>(
            tbb::global_control::max_allowed_parallelism, std::clamp(std::atoi(threads), 1, 4));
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
    if (const char *budget = std::getenv("ORCA_NONPLANAR_PROJECT_SERVICE_Z_DROP")) {
        config.set_deserialize_strict("nonplanar_service_z_drop", budget);
        WARN("In-memory service excursion experiment: " << budget << " mm; saved project unchanged");
    }
    if (const char *mode = std::getenv("ORCA_NONPLANAR_PROJECT_WALL_MODE")) {
        config.set_deserialize_strict("perimeter_layering", mode);
        WARN("In-memory wall-layering experiment: " << mode << "; saved project unchanged");
    }
    if (const auto *arrange = std::getenv("ORCA_NONPLANAR_PROJECT_ARRANGE")) {
        arrangement::ArrangePolygons parts, fixed;
        for (ModelObject *object : model.objects)
            for (ModelInstance *instance : object->instances)
                if (instance->printable) parts.emplace_back(get_instance_arrange_poly(instance, config));
        REQUIRE(parts.size() >= 2);
        arrangement::ArrangeParams params;
        arrangement::update_arrange_items(parts, fixed, &config, params);
        REQUIRE_FALSE(params.curved_bands.empty());
        const auto bed = arrangement::get_shrink_bedpts(&config, params);
        const auto before = parts;
        if (std::string(arrange) == "nest")
            arrangement::arrange(parts, fixed, bed, params);
        else
            arrangement::space_curved_roofs(parts, fixed, bed, params);
        for (size_t i = 0; i < parts.size(); ++i) {
            WARN("Curved roof placement " << parts[i].name << " at Z " << parts[i].curved_floor
                 << " depth " << parts[i].curved_depth << ", motion mm " <<
                 (parts[i].translation - before[i].translation).cast<double>().transpose() * SCALING_FACTOR);
            CHECK(parts[i].bed_idx == before[i].bed_idx);
            CHECK_THAT(parts[i].rotation, Catch::Matchers::WithinAbs(before[i].rotation, EPSILON));
            parts[i].setter(parts[i]);
        }
        if (std::getenv("ORCA_NONPLANAR_PROJECT_ARRANGE_ONLY")) return;
    }
    Print print;
    if (std::getenv("ORCA_NONPLANAR_PROJECT_PROGRESS")) {
        print.set_status_callback([start = std::chrono::steady_clock::now()](const PrintBase::SlicingStatus &status) {
            if (status.percent < 0) return;
            const auto elapsed = std::chrono::steady_clock::now() - start;
            std::clog << "Slice progress: " << std::chrono::duration_cast<std::chrono::milliseconds>(elapsed).count()
                      << " ms " << status.percent << "% " << status.text << '\n';
        });
    } else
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
    for (const PrintObject *object : print.objects()) {
        if (object_name && object->model_object()->name != object_name) continue;
        matched_object = true;
        CAPTURE(object->model_object()->name);
        const_cast<PrintObject *>(object)->slice();
        WARN("Generated object layers for " << object->model_object()->name << ": " << object->layers().size());
        const auto footprint = nonplanar_top_footprint(*object);
        if (planar_object && object->model_object()->name == planar_object) {
            CHECK(footprint == nullptr);
            const auto reason = std::getenv("ORCA_NONPLANAR_PROJECT_SUPPORT_LIMITED") ? NonplanarTopFailure::SupportToolChange :
                std::getenv("ORCA_NONPLANAR_PROJECT_CLEARANCE_LIMITED") ? NonplanarTopFailure::Clearance :
                NonplanarTopFailure::SurfaceEligibility;
            CHECK(nonplanar_top_diagnostic(*object).failure == reason);
            continue;
        }
        if (!footprint) {
            const std::string reason = nonplanar_top_diagnostic(*object).detail;
            WARN("Curved candidate rejected: " << reason);
        } else {
            double area = 0.;
            // Curved hosts on different layers may overlap in projection.
            // Report the actual XY union, matching the candidate comparison.
            for (const ExPolygon &polygon : union_ex(*footprint))
                area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
            WARN("Accepted curved footprint for " << object->model_object()->name << ": " << area << " mm^2");
            if (const char *minimum = std::getenv("ORCA_NONPLANAR_PROJECT_MIN_AREA"))
                CHECK(area >= std::stod(minimum));
        }
        CHECK(footprint != nullptr);
    }
    REQUIRE(matched_object);
    if (std::getenv("ORCA_NONPLANAR_PROJECT_TOOLPATHS")) {
        print.process();
        for (const PrintObject *object : print.objects())
            WARN("Generated curved shell paths for " << object->model_object()->name << ": " << shell_paths(*object));
    }
    if (std::getenv("ORCA_NONPLANAR_PROJECT_EXPORT")) {
        REQUIRE(object_name == nullptr);
        // A plate may legitimately mix curved and planar objects. A fallback
        // must not hide an export-time conflict on the rest of the plate.
        WARN("Beginning full saved-plate process and export with unchanged printer scripts");
        set_logging_level(2);
        print.process();
        for (const PrintObject *object : print.objects()) {
            WARN("Final scheduled curved shell paths for " << object->model_object()->name << ": " << shell_paths(*object));
            const double handoff = nonplanar_service_handoff_z(*object, print.tool_ordering());
            if (handoff > 0.)
                WARN("Earliest ordinary layer handoff for " << object->model_object()->name << ": Z >= " << handoff);
        }
        const auto output = std::filesystem::path(temporary_dir.string()) / "curved.gcode";
        GCodeProcessorResult preview;
        const std::string exported = print.export_gcode(output.string(), &preview);
        REQUIRE_FALSE(exported.empty());
        CHECK(std::filesystem::file_size(exported) > 0);
        REQUIRE(preview.plate_mass.curved_top_length > 0.);
        double shell_length = 0., contour_length = 0.;
        for (const auto &object : preview.object_masses) {
            WARN("Preview path lengths for " << object.name << " instance " << object.instance + 1
                 << ": shell " << object.curved_top_length << " mm, Z-contoured top "
                 << object.contoured_top_length << " mm");
            shell_length += object.curved_top_length;
            contour_length += object.contoured_top_length;
        }
        CHECK_THAT(shell_length, Catch::Matchers::WithinAbs(preview.plate_mass.curved_top_length, 1e-4));
        CHECK_THAT(contour_length, Catch::Matchers::WithinAbs(preview.plate_mass.contoured_top_length, 1e-4));
        GCodeReader reader;
        reader.apply_config(config);
        const std::string role_tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
        bool curved = false;
        size_t curved_moves = 0;
        size_t lifted_service_changes = 0;
        // Shells may be emitted outside the ordinary object comment ranges.
        // Use their physical XY locations, not those optional markers.
        const auto *copies = std::getenv("ORCA_NONPLANAR_PROJECT_EQUAL_COPIES");
        std::vector<BoundingBox> locations;
        if (copies)
            for (const PrintObject *object : print.objects())
                for (const auto &instance : object->instances()) {
                    BoundingBox box = object->bounding_box();
                    box.translate(instance.shift);
                    locations.push_back(box);
                }
        std::vector<size_t> curved_by_copy(locations.size(), 0);
        REQUIRE(reader.parse_file(exported, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
            if (line.comment().rfind(role_tag, 0) == 0)
                curved = line.comment().substr(role_tag.size()) == ExtrusionEntity::role_to_string(erNonplanarSurface);
            if (curved && line.cmd_is("G1") && line.extruding(state) && line.dist_XY(state) > 0. &&
                std::abs(line.dist_Z(state)) > 1e-4) {
                ++curved_moves;
                for (size_t i = 0; i < locations.size(); ++i)
                    if (locations[i].contains(Point::new_scale(line.new_X(state), line.new_Y(state)))) ++curved_by_copy[i];
            }
            if (curved_moves > 0 && line.cmd_is("G27")) ++lifted_service_changes;
        }));
        WARN("Exported coordinated curved-surface XYZ extrusion moves: " << curved_moves);
        WARN("Park commands after curved deposition: " << lifted_service_changes);
        CHECK(curved_moves > 0);
        if (const char *minimum = std::getenv("ORCA_NONPLANAR_PROJECT_MIN_MOVES"))
            CHECK(curved_moves >= std::stoull(minimum));
        if (copies) {
            REQUIRE(curved_by_copy.size() == std::stoull(copies));
            REQUIRE_FALSE(curved_by_copy.empty());
            for (size_t i = 0; i < curved_by_copy.size(); ++i) {
                CAPTURE(i, curved_by_copy[i]);
                CHECK(curved_by_copy[i] * curved_by_copy.size() == curved_moves);
            }
        }
        if (std::getenv("ORCA_NONPLANAR_PROJECT_SUPPORT_LIMITED"))
            CHECK(lifted_service_changes == 0);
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

size_t shell_paths(const Layer &layer)
{
    size_t count = 0;
    std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *entity) {
        if (const auto *path = dynamic_cast<const ExtrusionPath *>(entity)) {
            if (path->nonplanar_shell) ++count;
        } else if (const auto *collection = dynamic_cast<const ExtrusionEntityCollection *>(entity))
            for (const auto *child : collection->entities) visit(child);
    };
    for (const LayerRegion *region : layer.regions()) visit(&region->fills);
    return count;
}

size_t shell_paths(const PrintObject &object)
{
    size_t count = 0;
    for (const Layer *layer : object.layers()) count += shell_paths(*layer);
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

TEST_CASE("L seam leaves the emitted curved courses unchanged", "[NonplanarTop][Seam][Regression]")
{
    const auto curved_moves = [](bool internal) {
        auto config = curved_config(true);
        config.set_deserialize_strict("seam_start_on_inner_wall", internal ? "1" : "0");
        config.set_deserialize_strict("seam_gap", "0");
        Print print;
        Model model;
        Test::init_print({shallow_top()}, print, model, config);
        Vec3d offset = model.objects.front()->instances.front()->get_offset();
        offset.x() = offset.y() = 50.;
        model.objects.front()->instances.front()->set_offset(offset);
        print.apply(model, config);
        const auto output = Test::gcode(print);
        const std::string role = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
        const std::string curved = role + ExtrusionEntity::role_to_string(erNonplanarSurface);
        bool on_shell = false;
        std::vector<std::array<double, 7>> moves;
        GCodeReader reader;
        reader.apply_config(config);
        reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
            if (line.comment().rfind(role, 0) == 0) on_shell = line.comment() == curved;
            if (on_shell && line.extruding(state) && line.dist_XY(state) > 0.)
                moves.push_back({state.x(), state.y(), state.z(), line.new_X(state), line.new_Y(state),
                                 line.new_Z(state), line.dist_E(state)});
        });
        return moves;
    };
    const auto baseline = curved_moves(false);
    REQUIRE_FALSE(baseline.empty());
    CHECK(curved_moves(true) == baseline);
}

TEST_CASE("Translated instances retain identical curved paths and preview roles", "[NonplanarTop][Regression]")
{
    const size_t copies = GENERATE(size_t(1), size_t(3));
    auto config = curved_config(true);
    Print print;
    Model model;
    Test::init_print(std::vector<TriangleMesh>{shallow_top()}, print, model, config,
                     nullptr, false, copies);
    for (size_t i = 0; i < copies; ++i) {
        Vec3d placement = model.objects.front()->instances[i]->get_offset();
        placement.x() = 50. + 60. * i;
        placement.y() = 50.;
        model.objects.front()->instances[i]->set_offset(placement);
    }
    print.apply(model, config);
    GCodeProcessorResult preview;
    const std::string output = Test::gcode(print, &preview);
    REQUIRE(shell_paths(*print.objects().front()) > 0);
    REQUIRE(preview.object_masses.size() == copies);
    REQUIRE(preview.plate_mass.curved_top_length > 0.);
    double total = 0.;
    for (const auto &instance : preview.object_masses) {
        CHECK_THAT(instance.curved_top_length, Catch::Matchers::WithinAbs(preview.plate_mass.curved_top_length / copies, 0.01));
        total += instance.curved_top_length;
    }
    CHECK_THAT(total, Catch::Matchers::WithinAbs(preview.plate_mass.curved_top_length, 1e-4));
    std::array<std::set<std::array<long, 3>>, 3> curved_points;
    std::array<size_t, 3> curved_roles{};
    std::array<std::set<size_t>, 3> curved_layers;
    size_t preview_layer = 0;
    std::string role;
    const std::string role_tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
    GCodeReader reader;
    reader.apply_config(config);
    reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        const std::string comment(line.comment());
        if (comment == GCodeProcessor::Nonplanar_Transition_Layer_Tag ||
            comment == GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Layer_Change, false)) ++preview_layer;
        if (comment.rfind(role_tag, 0) == 0) role = comment.substr(role_tag.size());
        if (!line.cmd_is("G1") || !line.extruding(state) || line.dist_XY(state) <= 0.) return;
        const int copy = std::clamp(int(std::lround((line.new_X(state) - 50.) / 60.)), 0, 2);
        if (role == ExtrusionEntity::role_to_string(erNonplanarSurface)) {
            ++curved_roles[copy];
            curved_layers[copy].insert(preview_layer);
        }
        if (std::abs(line.dist_Z(state)) > 1e-4)
            curved_points[copy].insert({std::lround((line.new_X(state) - 60. * copy) * 1000.),
                std::lround(line.new_Y(state) * 1000.), std::lround(line.new_Z(state) * 1000.)});
    });
    REQUIRE_FALSE(curved_points[0].empty());
    REQUIRE(curved_roles[0] > 0);
    // A single instance still exposes its individual finishing courses.
    // Multiple copies share one finishing-pass entry, without reordering them.
    CHECK(curved_layers[0].size() == (copies == 1 ? 2 : 1));
    for (size_t i = 1; i < copies; ++i) {
        CAPTURE(i);
        CHECK(curved_points[i] == curved_points[0]);
        CHECK(curved_roles[i] == curved_roles[0]);
        CHECK(curved_layers[i] == curved_layers[0]);
    }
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

TEST_CASE("Flat tops retain planar layers without a curved fallback warning", "[NonplanarTop][Regression]")
{
    Print print;
    Model model;
    Test::init_print({make_cube(20., 20., 5.)}, print, model, curved_config(true));
    auto &object = *const_cast<PrintObject *>(print.objects().front());
    object.slice();
    CHECK_FALSE(nonplanar_top_footprint(object));
    CHECK(nonplanar_top_diagnostic(object).failure == NonplanarTopFailure::None);
    const auto warnings = object.step_state_with_warnings(posSlice).warnings;
    CHECK(std::none_of(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.current && PrintStateBase::is_nonplanar_notice(warning.message_id);
    }));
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
        REQUIRE(diagnostic.witness != nullptr);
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

TEST_CASE("Automatic curved roofs retain coverage beside a native terrace at a shifted layer height", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({{"initial_layer_print_height", "0.15"}, {"nonplanar_max_angle", "0"},
        {"nonplanar_layer_count", "3"}, {"top_shell_layers", "5"}, {"nozzle_diameter", "0.4"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["0.54,0;0,0.54;-0.54,0;0,-0.54"]},
            {"height":0.025,"polygons":["0.565,0;0,0.565;-0.565,0;0,-0.565"]},
            {"height":1,"polygons":["1.54,0;0,1.54;-1.54,0;0,-1.54"]}]})"}});
    TriangleMesh roof = shallow_top();
    // The cap stands within reach of the nozzle face along the 20 mm
    // edge. Its top is an actual layer plane, not a multiple of 0.2 mm.
    TriangleMesh cap = make_cube(20., 1., 2.55);
    cap.translate(Vec3f(0.f, 12.1f, 0.f));
    roof.merge(cap);
    Print print;
    Model model;
    Test::init_print({roof}, print, model, config);
    auto &object = *print.get_object(0);
    object.slice();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto footprint = nonplanar_top_footprint(object);
    REQUIRE(footprint);
    double area = 0.;
    for (const ExPolygon &polygon : union_ex(*footprint))
        area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
    // Keep most of the 20 x 12 mm ramp, without cutting the separate cap.
    CHECK(area > 0.75 * 20. * 12.);
    const BoundingBox bounds = get_extents(object.layers().front()->lslices);
    const Point cap_center(bounds.center().x(), bounds.max.y() - coord_t(scale_(0.5)));
    bool cap_present = false;
    for (const Layer *layer : object.layers())
        if (std::abs(layer->print_z - 2.55) < EPSILON)
            for (const ExPolygon &island : layer->lslices)
                cap_present |= island.contains(cap_center);
    CHECK(cap_present);
}

TEST_CASE("Curved finishing bands reach a ramp between retained native walls", "[NonplanarTop][Regression][EarlyBand]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "1"},
        {"perimeter_layering", "standard"}, {"top_surface_z_mode", "disabled"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.54,-0.54;0.54,-0.54;0.54,0.54;-0.54,0.54"]},
            {"height":0.025,"polygons":["-0.565,-0.565;0.565,-0.565;0.565,0.565;-0.565,0.565"]}]})"}});
    enum class Trial { Solid, NoSolidFoundation, TooTall };
    const auto trial = GENERATE(Trial::Solid, Trial::NoSolidFoundation, Trial::TooTall);
    if (trial == Trial::NoSolidFoundation) config.set_deserialize_strict("top_shell_layers", "1");
    if (trial == Trial::TooTall) config.set_deserialize_strict("max_layer_height", "0.25");
    TriangleMesh ramp = make_cube(20., 1., 2.2);
    for (Vec3f &vertex : ramp.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 1.8f + 0.02f * vertex.x();
    TriangleMesh wall = make_cube(20., 1., 2.2);
    wall.translate(Vec3f(0., -1., 0.));
    ramp.merge(wall);
    wall.translate(Vec3f(0., 2., 0.));
    ramp.merge(wall);
    Print print;
    Model model;
    Test::init_print({ramp}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 50.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    // Every low ramp path is within nozzle reach of a native wall. Printing
    // the entire ramp after its highest owner layer is therefore too late;
    // nominal-height bands must precede their matching wall layer instead.
    if (trial != Trial::Solid) {
        CHECK(nonplanar_top_footprint(object) == nullptr);
        CHECK(shell_paths(object) == 0);
        CHECK_FALSE(Test::gcode(print).empty());
        return;
    }
    REQUIRE(nonplanar_top_footprint(object) != nullptr);
    CHECK(nonplanar_top_diagnostic(object).failure == NonplanarTopFailure::None);

    // The ramp's narrow U-turn must not become two overlapping roads.
    // Check its actual bearing on the previously generated walls and solid
    // fill using the flat portion of each rounded extrusion cross-section.
    double length = 0.;
    std::vector<Polygons> bearings(object.layers().size());
    for (size_t i = 0; i < object.layers().size(); ++i) {
        const Layer &layer = *object.layers()[i];
        const auto inspect = [&](const ExtrusionPath &p) {
            if (p.is_force_no_extrusion()) return;
            if (!p.nonplanar_shell) {
                if (p.width > p.height)
                    append(bearings[i], offset(Polylines{p.polyline.to_polyline()},
                        float(scale_(.5 * (p.width - p.height))), jtRound, DefaultLineMiterLimit, etOpenRound));
                return;
            }
            const auto &points = p.polyline.points;
            REQUIRE(p.np_flow.size() + 1 == points.size());
            for (size_t j = 1; j < points.size(); ++j) {
                const auto &a = points[j - 1], &b = points[j];
                if (a.y() != 0 || b.y() != 0) continue;
                REQUIRE(layer.print_z < 2.2 - EPSILON);
                const double za = layer.print_z + unscale<double>(a.z());
                const double zb = layer.print_z + unscale<double>(b.z());
                CHECK(std::min(za, zb) >= layer.print_z - EPSILON);
                CHECK(std::max(za, zb) <= layer.print_z + .2 + EPSILON);
                const size_t base = size_t(std::lround((za + zb) / .4)) - 2;
                REQUIRE(base <= i);
                const double gap = .5 * (za + zb) - object.layers()[base]->print_z;
                const double area = gap * (p.width - gap * (1. - PI * .25));
                CHECK_THAT(p.mm3_per_mm * p.np_flow[j - 1], Catch::Matchers::WithinAbs(area, .004));
                const float contact = float(scale_(.5 * (p.width - std::max(za, zb) + object.layers()[base]->print_z)));
                const Polylines line{Polyline(Points{a.to_point(), b.to_point()})};
                CHECK(diff_pl(line, offset(union_(bearings[base]), contact)).empty());
                length += std::abs(unscale<double>(b.x() - a.x()));
            }
        };
        for (auto *region : layer.regions()) {
            for_each_extrusion_path(region->perimeters, inspect);
            for_each_extrusion_path(region->fills, inspect);
        }
    }
    CHECK(length > 12.);
    CHECK(length < 16.);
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
    const bool automatic_angle = GENERATE(false, true);
    const int skins = GENERATE(5, 6);
    CAPTURE(automatic_angle, skins);
    auto config = curved_config(true);
    if (automatic_angle) config.set_deserialize_strict("nonplanar_max_angle", "0");
    config.set_deserialize_strict({{"top_shell_layers", std::to_string(skins)}, {"top_shell_thickness", "0.7"}});
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":)" + std::string(automatic_angle ? "0.3" : "0.1") + R"(,"type":"box","polygons":["-0.5,-20;0.5,-20;0.5,20;-0.5,20"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    TriangleMesh mesh = make_cube(20., 12., 4.);
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.) vertex.z() = 3.2f + .0325f * vertex.x();
    // The separate, already printed flat bar obstructs the lowest of five
    // curved courses, but the entire single finishing course clears it.
    // With both settings automatic the intermediate depth can leave
    // several disconnected slivers. Keep the intact one-course surface.
    TriangleMesh bar = make_cube(20., 1., automatic_angle ? 3.2 : 3.1);
    bar.translate(Vec3f(0.f, 14.f, 0.f));
    mesh.merge(bar);
    std::vector<ExPolygons> one_course_solids;
    for (int count : {1, 5, 0}) {
        CAPTURE(count);
        config.set_deserialize_strict("nonplanar_layer_count", std::to_string(count));
        Print print;
        Model model;
        Test::init_print({mesh}, print, model, config);
        print.process();
        const PrintObject &object = *print.objects().front();
        CHECK(object.printing_region(0).config().nonplanar_layer_count.value == count);
        CHECK(object.printing_region(0).config().top_shell_layers.value == skins);
        // An explicit full stack, or a manually selected slope, stays
        // planar on failure. Only a mixed skin with Auto angle can move
        // the four obstructed courses back to its planar foundation.
        if (count == 5 && (skins == 5 || !automatic_angle)) {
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
        CHECK(foundation_layers >= size_t(skins - 1));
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
    const bool automatic_angle = GENERATE(false, true);
    auto config = curved_config(true);
    config.set_deserialize_strict({{"top_shell_layers", "5"}, {"top_shell_thickness", "0.7"}});
    if (automatic_angle) config.set_deserialize_strict("nonplanar_max_angle", "0");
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
        // Auto angle can taper the first roof over a planar foundation,
        // preserving both its finishing surface and the second roof's depth.
        if (count == (finishing_course_blocked || automatic_angle ? 5 : 1)) {
            for (const Layer *layer : object.layers()) {
                const auto cut = nonplanar_top_layer_cut(*layer);
                selected_cuts.push_back(cut ? *cut : ExPolygons{});
            }
        }
        if (count == 5) deep_footprint = *footprint;
        else if (count == 1) {
            one_course_footprint = *footprint;
            if (automatic_angle && !finishing_course_blocked)
                CHECK(one_course_footprint.size() == 2);
            if (finishing_course_blocked || automatic_angle) {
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

TEST_CASE("A broad toolhead shoulder splits a rising roof before the adjacent wall blocks it", "[NonplanarTop][Regression]")
{
    // The roof rises 2.1 mm. Its low end cannot wait until the entire
    // roof is finished: the 2 mm shoulder would strike the adjacent bar.
    // No hold-back or thinner shell is needed if the low band prints first.
    // The identical head with its shoulder at 6 mm needs no such split.
    const int shoulder = GENERATE(2, 6);
    CAPTURE(shoulder);
    auto config = curved_config(true);
    const std::string geometry = R"({"slices":[
        {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
        {"height":)" + std::to_string(shoulder) + R"(,"polygons":["-20,-20;20,-20;20,20;-20,20"]}]})";
    config.set_deserialize_strict({
        {"nonplanar_max_angle", "0"}, {"nonplanar_layer_count", "3"},
        {"nonplanar_hold_back", "0"}, {"top_shell_layers", "5"},
        {"sequential_print_gantry_geometry", geometry}
    });
    TriangleMesh roof = shallow_top(.105f);
    TriangleMesh wall = make_cube(20., 1., 5.);
    wall.translate(Vec3f(0.f, 14.f, 0.f));
    roof.merge(wall);
    Print print;
    Model model;
    Test::init_print({roof}, print, model, config);
    auto *instance = model.objects.front()->instances.front();
    Vec3d placement = instance->get_offset();
    placement.x() = placement.y() = 50.;
    instance->set_offset(placement);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto cover = nonplanar_top_footprint(object);
    REQUIRE(cover);
    for (double x : {2., 18.}) {
        CAPTURE(x);
        const Vec3d sample = object.object_to_slice() * Vec3d(x, 6., 0.);
        CHECK(std::any_of(cover->begin(), cover->end(), [&](const ExPolygon &polygon) {
            return polygon.contains(Point::new_scale(sample.x(), sample.y()));
        }));
    }
    const auto hosts = std::count_if(object.layers().begin(), object.layers().end(),
        [](const Layer *layer) { return shell_paths(*layer) > 0; });
    if (shoulder == 2)
        CHECK(hosts > 1);
    else
        CHECK(hosts == 1);
    CHECK_FALSE(Test::gcode(print).empty());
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

static TriangleMesh swept_roof(const std::vector<float> &x, const std::vector<float> &height, float span)
{
    REQUIRE(x.size() == height.size());
    const int n = int(x.size());
    indexed_triangle_set shape;
    for (float z : {0.f, 1.f})
        for (float y : {0.f, span})
            for (size_t i = 0; i < x.size(); ++i)
                shape.vertices.emplace_back(x[i], y, z * height[i]);
    for (int i = 0; i + 1 < n; ++i) {
        const int a = i, b = i + n, c = i + 2 * n, d = i + 3 * n;
        shape.indices.emplace_back(a, b + 1, a + 1);
        shape.indices.emplace_back(a, b, b + 1);
        shape.indices.emplace_back(c, c + 1, d + 1);
        shape.indices.emplace_back(c, d + 1, d);
        shape.indices.emplace_back(a, a + 1, c + 1);
        shape.indices.emplace_back(a, c + 1, c);
        shape.indices.emplace_back(b, d, d + 1);
        shape.indices.emplace_back(b, d + 1, b + 1);
    }
    shape.indices.emplace_back(0, 2 * n, 3 * n);
    shape.indices.emplace_back(0, 3 * n, n);
    shape.indices.emplace_back(n - 1, 2 * n - 1, 4 * n - 1);
    shape.indices.emplace_back(n - 1, 4 * n - 1, 3 * n - 1);
    return TriangleMesh(shape);
}

TEST_CASE("Curved walls follow a diagonal shoulder without raster teeth", "[NonplanarTop][Regression][DiagonalShell]")
{
    // Only the 9 mm wide gentle upper face is eligible. The seam against
    // the steep face is an interior edge, not a sliced exterior contour.
    auto config = curved_config(true);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    const auto [rotation, explicit_direction] = GENERATE(table<double, bool>({
        {43.65, false}, {-30., false}, {43.65, true}
    }));
    config.set_deserialize_strict({
        {"nonplanar_top_surface_direction_enable", explicit_direction ? "1" : "0"},
        {"nonplanar_top_surface_direction", "45"},
        {"top_surface_pattern", "monotonicline"}, {"top_layer_direction", "-1"},
        {"solid_infill_direction", "45"}, {"wall_loops", "3"},
        {"top_surface_line_width", "0.45"}, {"outer_wall_line_width", "0.45"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.38,-0.38;0.38,-0.38;0.38,0.38;-0.38,0.38"]},
            {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})"}
    });
    CAPTURE(rotation, explicit_direction);
    Print print;
    Model model;
    Test::init_print({swept_roof({0.f, 3.f, 12.f}, {1.f, 2.2f, 3.f}, 58.f)}, print, model, config);
    auto *instance = model.objects.front()->instances.front();
    instance->set_rotation(Vec3d(0., 0., rotation * PI / 180.));
    instance->set_offset(Vec3d(80., 80., instance->get_offset().z()));
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    REQUIRE(nonplanar_top_footprint(object));

    const auto to_local = object.object_to_slice().inverse();
    double length = 0., cross_travel = 0., height_error = 0., fill_along = 0., fill_across = 0.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (!path.nonplanar_shell) return;
                const auto local = [&](const Point3 &p) -> Vec3d {
                    return to_local * Vec3d(unscale<double>(p.x()), unscale<double>(p.y()),
                                             layer->print_z + unscale<double>(p.z()));
                };
                const auto &points = path.polyline.points;
                for (size_t i = 1; i < points.size(); ++i) {
                    const Vec3d a = local(points[i - 1]), b = local(points[i]);
                    const Vec3d mid = .5 * (a + b);
                    if (path.role() == erTopSolidInfill) {
                        fill_along += std::abs(b.y() - a.y());
                        fill_across += std::abs(b.x() - a.x());
                    }
                    if (path.role() != erExternalPerimeter || mid.x() > 4.5 || mid.y() < 5. || mid.y() > 53.) continue;
                    length += std::abs(b.y() - a.y());
                    cross_travel += std::abs(b.x() - a.x());
                    height_error = std::max(height_error, std::abs(mid.z() - (2.2 + (mid.x() - 3.) * .8 / 9.)));
                }
            });
    CAPTURE(length, cross_travel, height_error, fill_along, fill_across);
    CHECK(length > 40.);
    CHECK(cross_travel < .08 * length);
    CHECK(height_error < .015);
    // The automatic finishing pass tracks the level span. An explicitly
    // requested 45-degree fill still crosses the slope instead.
    CHECK(fill_across + fill_along > 100.);
    if (explicit_direction)
        CHECK(fill_along < .1 * fill_across);
    else
        CHECK(fill_across < .1 * fill_along);
}

TEST_CASE("A swept crest rises gradually from flat material to the model surface",
          "[NonplanarTop][Regression][GradedCrown]")
{
    const auto [angle, count, ramp] = GENERATE(table<double, int, bool>({
        {0., 3, false}, {37., 3, false}, {-29., 2, false},
        // Coincident backing edges round differently on x86 and ARM.
        {17., 3, true}, {-29., 3, true}
    }));
    CAPTURE(angle, count, ramp);
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"nonplanar_layer_count", std::to_string(count)}, {"nonplanar_max_angle", "0"},
        {"top_shell_layers", "5"}, {"top_surface_pattern", "monotonicline"}, {"wall_loops", "2"},
        {"min_layer_height", "0.07"}, {"max_layer_height", "0.30"}
    });
    if (ramp)
        config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.32,-0.32;0.32,-0.32;0.32,0.32;-0.32,0.32"]},
            {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    Print print;
    Model model;
    Test::init_print({ramp ? swept_roof({0.f, 8.f}, {1.8f, 2.4f}, 90.f) :
                             swept_roof({0.f, 8.f, 16.f}, {1.8f, 2.4f, 1.8f}, 90.f)}, print, model, config);
    auto *instance = model.objects.front()->instances.front();
    instance->set_rotation(Vec3d(0., 0., angle * PI / 180.));
    instance->set_offset(Vec3d(90., 90., instance->get_offset().z()));
    print.apply(model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto local = object.object_to_slice().inverse();
    std::array<size_t, 3> hits{};
    std::array<double, 3> min_z{3., 3., 3.}, max_z{};
    double max_error = 0., low = 1., high = 1.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (!path.nonplanar_shell) return;
                const auto &points = path.polyline.points;
                REQUIRE(path.np_flow.size() + 1 == points.size());
                for (float ratio : path.np_flow) {
                    low = std::min(low, double(ratio));
                    high = std::max(high, double(ratio));
                }
                for (const Point3 &v : points) {
                    const Vec3d q = local * Vec3d(unscale<double>(v.x()), unscale<double>(v.y()),
                                                  layer->print_z + unscale<double>(v.z()));
                    if (q.y() < 5. || q.y() > 85.) continue;
                    const double surface = 2.4 - .075 * std::abs(q.x() - 8.);
                    const int depth = q.z() < surface - .25 ? 2 : q.z() < surface - .06 ? 1 : 0;
                    const double target = depth == 0 ? surface :
                        depth == 1 ? 2.2 + .4 * (surface - 2.3) : 2. + .2 * (surface - 2.3);
                    max_error = std::max(max_error, std::abs(target - q.z()));
                    min_z[depth] = std::min(min_z[depth], q.z());
                    max_z[depth] = std::max(max_z[depth], q.z());
                    ++hits[depth];
                }
            });
    CAPTURE(hits[0], hits[1], hits[2], max_error, low, high);
    CHECK(hits[0] > 0);
    CHECK(hits[1] > 0);
    CHECK((hits[2] > 0) == (count == 3));
    CAPTURE(min_z, max_z);
    CHECK(max_z[0] - min_z[0] > .20);
    CHECK(max_z[1] - min_z[1] > .01);
    if (count == 3)
        CHECK(max_z[2] - min_z[2] > .005);
    CHECK(max_error < .01);
    CHECK(low > .45);
    CHECK(low < .9);
    CHECK(high > 1.);
    CHECK(high < 1.6);
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("Curved crests respect the printer's layer range and manual angle", "[NonplanarTop][GradedCrown]")
{
    const auto [angle, minimum, maximum] = GENERATE(table<int, double, double>({
        {12, .07, .30}, {0, .15, .30}, {0, .07, .25}
    }));
    CAPTURE(angle, minimum, maximum);
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"nonplanar_layer_count", "3"}, {"nonplanar_max_angle", std::to_string(angle)},
        {"top_shell_layers", "5"}, {"wall_loops", "2"},
        {"min_layer_height", std::to_string(minimum)}, {"max_layer_height", std::to_string(maximum)}
    });
    Print print;
    Model model;
    Test::init_print({swept_roof({0.f, 8.f, 16.f}, {1.8f, 2.4f, 1.8f}, 90.f)}, print, model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    // The existing parallel shell remains printable. It must not have
    // the ramp's deliberately varying gap or its metered extrusion.
    REQUIRE(shell_paths(object) > 0);
    double max_variation = 0.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (path.nonplanar_shell)
                    for (float ratio : path.np_flow)
                        max_variation = std::max(max_variation, std::abs(double(ratio) - 1.));
            });
    CHECK(max_variation < .001);
}

TEST_CASE("Automatic finishing passes cross the short axis of a rotated crown", "[NonplanarTop][Regression][DiagonalShell]")
{
    const auto [rotation, manual] = GENERATE(table<double, bool>({{0., false}, {-27., false}, {43., true}}));
    CAPTURE(rotation, manual);
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"nonplanar_layer_count", "1"}, {"top_surface_pattern", "monotonicline"},
        {"top_layer_direction", "-1"}, {"solid_infill_direction", "45"},
        {"nonplanar_top_surface_direction_enable", manual ? "1" : "0"},
        {"nonplanar_top_surface_direction", "133"}, {"wall_loops", "2"}
    });
    Print print;
    Model model;
    Test::init_print({swept_roof({0.f, 5.f, 10.f}, {2.f, 2.6f, 2.f}, 60.f)}, print, model, config);
    auto *instance = model.objects.front()->instances.front();
    instance->set_rotation(Vec3d(0., 0., rotation * PI / 180.));
    instance->set_offset(Vec3d(80., 80., instance->get_offset().z()));
    print.apply(model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto to_local = object.object_to_slice().inverse();
    double span = 0., chord = 0., edge_length = 0., edge_drift = 0., max_error = 0.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (!path.nonplanar_shell) return;
                const auto &points = path.polyline.points;
                for (size_t i = 1; i < points.size(); ++i) {
                    const Vec3d delta = to_local.linear() * (points[i] - points[i - 1]).cast<double>() * SCALING_FACTOR;
                    const Point3 &p = points[i];
                    const Vec3d end = to_local * Vec3d(unscale<double>(p.x()), unscale<double>(p.y()),
                                                        layer->print_z + unscale<double>(p.z()));
                    const Vec3d mid = end - .5 * delta;
                    const double roof = 2.6 - .12 * std::abs(mid.x() - 5.);
                    max_error = std::max(max_error, std::abs(mid.z() - roof));
                    if (path.role() == erTopSolidInfill) {
                        chord += std::abs(delta.x());
                        span += std::abs(delta.y());
                    } else if (path.role() == erExternalPerimeter && mid.y() > 4. && mid.y() < 56.) {
                        edge_length += std::abs(delta.y());
                        edge_drift += std::abs(delta.x());
                    }
                }
            });
    CAPTURE(span, chord, edge_length, edge_drift, max_error);
    CHECK(edge_length > 90.);
    CHECK(edge_drift < .02 * edge_length);
    CHECK(max_error < .02);
    REQUIRE(span + chord > 100.);
    if (manual)
        CHECK(chord < .1 * span);
    else
        CHECK(span < .1 * chord);
}

TEST_CASE("Automatic curved finishing keeps a continuous roof but leaves isolated specks planar",
          "[NonplanarTop][Regression][CurvedCoverage]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "1"}, {"nonplanar_max_angle", "0"},
                                   {"wall_loops", "1"}});
    TriangleMesh mesh = swept_roof({0.f, 6.f, 12.f}, {2.f, 2.35f, 2.7f}, 12.f);
    // This second patch clears the initial raster area and rise thresholds,
    // but only a few bead widths survive. The slicer must keep its native
    // material rather than omitting its tiny paths after cutting the roof.
    auto small = swept_roof({0.f, 1.5f, 3.f}, {2.f, 2.15f, 2.3f}, 2.f);
    small.translate(Vec3f(20.f, 0.f, 0.f));
    mesh.merge(small);
    Print print;
    Model model;
    Test::init_print({mesh}, print, model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto local = object.object_to_slice().inverse();
    bool skin = false, planar = false;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                const Point &point = path.first_point();
                const Vec3d p = local * Vec3d(unscale<double>(point.x()), unscale<double>(point.y()), layer->print_z);
                if (path.nonplanar_shell) {
                    skin = true;
                    CHECK(p.x() < 15.);
                } else if (path.role() == erTopSolidInfill && p.x() > 15. && layer->print_z >= 2.)
                    planar = true;
            });
    CHECK(skin);
    CHECK(planar);
}

TEST_CASE("Curved skins do not join a detached outer loop by gap fill", "[NonplanarTop][Regression][CurvedCoverage]")
{
    // The crest is connected, but a 0.3 mm neck cannot hold its 0.45 mm
    // wall. Replacing the tiny lobe must not carve out its planar surface.
    Polygon outline{{Point::new_scale(0., 0.), Point::new_scale(24., 0.), Point::new_scale(24., 5.8),
                     Point::new_scale(25.3, 5.8), Point::new_scale(25.3, 5.), Point::new_scale(27., 5.),
                     Point::new_scale(27., 7.), Point::new_scale(25.3, 7.), Point::new_scale(25.3, 6.1),
                     Point::new_scale(24., 6.1), Point::new_scale(24., 12.), Point::new_scale(0., 12.)}};
    auto shape = slices_to_mesh({{ExPolygon(outline)}}, 0., 2., 2.);
    for (Vec3f &p : shape.vertices)
        if (p.z() > 0.) p.z() += .03f * p.x();
    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "1"}, {"nonplanar_max_angle", "0"},
                                   {"wall_loops", "2"}, {"outer_wall_line_width", "0.45"}});
    Print print;
    Model model;
    Test::init_print({TriangleMesh(shape)}, print, model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto local = object.object_to_slice().inverse();
    bool skin = false, retained = false;
    double right = 0.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions()) {
            const auto inspect = [&](const ExtrusionPath &path) {
                for (const Point3 &point : path.polyline.points) {
                    const Vec3d pos = local * Vec3d(unscale<double>(point.x()), unscale<double>(point.y()), layer->print_z);
                    if (path.nonplanar_shell) {
                        skin = true;
                        right = std::max(right, pos.x());
                    } else if (path.role() == erExternalPerimeter && pos.x() > 25.5 && pos.z() > 2.6)
                        retained = true;
                }
            };
            for_each_extrusion_path(region->perimeters, inspect);
            for_each_extrusion_path(region->fills, inspect);
        }
    CHECK(skin);
    CHECK(right < 25.);
    CHECK(retained);
}

TEST_CASE("Curved fill traverses the gentle side of a crest continuously despite steep-side bands",
          "[NonplanarTop][Regression][DiagonalShell]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"nonplanar_layer_count", "1"}, {"nonplanar_max_angle", "0"}, {"wall_loops", "2"},
        {"top_surface_pattern", "monotonicline"}, {"top_surface_line_width", "0.42"},
        {"top_layer_direction", "-1"}, {"solid_infill_direction", "45"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.4,-0.4;0.4,-0.4;0.4,0.4;-0.4,0.4"]},
            {"height":0.025,"polygons":["-0.43,-0.43;0.43,-0.43;0.43,0.43;-0.43,0.43"]}]})"}
    });
    Print print;
    Model model;
    Test::init_print({swept_roof({0.f, 10.f, 20.f}, {2.8f, 3.f, 1.8f}, 90.f)}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto local = object.object_to_slice().inverse();
    double gentle = 0., steep = 0., longest = 0.;
    bool valid_flow = true;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (!path.nonplanar_shell || path.role() != erTopSolidInfill) return;
                const auto &pts = path.polyline.points;
                valid_flow &= path.np_flow.empty() || path.np_flow.size() + 1 == pts.size();
                const auto x = [&](const Point3 &v) { return (local * (v.cast<double>() * SCALING_FACTOR)).x(); };
                const auto a = x(pts.front()), b = x(pts.back());
                const double low = std::min(a, b), high = std::max(a, b);
                longest = std::max(longest, high - low);
                gentle += std::max(0., std::min(10., high) - low);
                steep += std::max(0., high - std::max(10., low));
            });
    CAPTURE(gentle, steep, longest);
    CHECK(valid_flow);
    CHECK(gentle > 500.);
    CHECK(steep > 500.);
    // The conservative band height is below .025 mm and would split a
    // .02 slope at least every 1.25 mm, even though it clears locally.
    CHECK(longest > 5.);
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("A shallow crown can use the interior wall band but retains real side walls",
          "[NonplanarTop][Regression][DiagonalShell]")
{
    // A 10 mm crown fits the machine's 6° cap. If present, 8.5° flanks
    // provide a planar shoulder between the crest and the real side walls.
    const auto [flanks, manual, asymmetric] = GENERATE(table<bool, bool, bool>({
        {false, false, false}, {true, false, false}, {true, true, false}, {true, false, true}
    }));
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"nonplanar_layer_count", "1"}, {"nonplanar_max_angle", "0"}, {"wall_loops", "3"},
        {"nonplanar_virtual_max_angle", "6"},
        {"nonplanar_top_surface_direction_enable", manual ? "1" : "0"},
        {"nonplanar_top_surface_direction", "0"},
        {"top_surface_pattern", "monotonicline"}, {"top_layer_direction", "-1"},
        {"solid_infill_direction", "45"}, {"outer_wall_line_width", "0.45"},
        {"inner_wall_line_width", "0.45"}, {"top_surface_line_width", "0.42"}
    });
    if (asymmetric)
        config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.24,-0.24;0.24,-0.24;0.24,0.24;-0.24,0.24"]},
            {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    const std::vector<float> heights = asymmetric ? std::vector<float>{2.3f, 2.6f, 2.9f, 2.4f, 2.1f} :
                                                  std::vector<float>{2.3f, 2.6f, 3.f, 2.6f, 2.3f};
    auto roof = flanks ? swept_roof({0.f, 2.f, 7.f, 12.f, 14.f}, heights, 62.f) :
                         swept_roof({2.f, 7.f, 12.f}, {2.6f, 3.f, 2.6f}, 62.f);
    Print print;
    Model model;
    Test::init_print({roof}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto local = object.object_to_slice().inverse();
    double cross = 0., outside = 0., left = 0., right = 0., ends = 0.;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions())
            for_each_extrusion_path(region->fills, [&](const ExtrusionPath &path) {
                if (!path.nonplanar_shell) return;
                const auto &pts = path.polyline.points;
                for (size_t i = 1; i < pts.size(); ++i) {
                    const Vec3d delta = local.linear() * (pts[i] - pts[i - 1]).cast<double>() * SCALING_FACTOR;
                    const Vec3d mid = local * (pts[i].cast<double>() * SCALING_FACTOR) - .5 * delta;
                    if (mid.y() < 4. || mid.y() > 58.) {
                        if (path.role() == erPerimeter) ends += std::abs(delta.x());
                    } else if (path.role() == erExternalPerimeter) outside += std::abs(delta.y());
                    else if (path.role() == erPerimeter) (mid.x() < 7. ? left : right) += std::abs(delta.y());
                    else if (path.role() == erTopSolidInfill) cross += std::abs(delta.x());
                }
            });
    CAPTURE(flanks, manual, asymmetric, cross, outside, left, right, ends);
    CHECK(outside > 100.);
    CHECK(ends > 22.);
    if (asymmetric) {
        CHECK(left > 45.);
        CHECK(right > 2. * left);
        CHECK(left + right > 200.);
    } else if (flanks && !manual) {
        CHECK(left + right < 3.);
        CHECK(cross > 1100.);
    } else {
        CHECK(left + right > 200.);
        CHECK(cross < 1100.);
    }
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("A serrated finishing strip needs room for an unbroken skin", "[NonplanarTop][Regression][CurvedCoverage]")
{
    // Nearly the same projected area and rise can describe a clean strip or
    // narrow teeth. The latter fit isolated wall turns but no solid core.
    const auto [width, teeth] = GENERATE(table<double, bool>({{2.5, false}, {2.5, true}, {8., true}}));
    CAPTURE(width, teeth);
    Polygon outline({Point::new_scale(0., 0.), Point::new_scale(18., 0.)});
    for (int x = 18; x >= 0; --x)
        outline.points.emplace_back(Point::new_scale(x, width + (teeth && x % 2 ? 1.6 : 0.)));
    auto shape = slices_to_mesh({{ExPolygon(outline)}}, 0., 2., 2.);
    for (Vec3f &v : shape.vertices)
        if (v.z() > 0.) v.z() += .05f * v.x();

    auto config = curved_config(true);
    config.set_deserialize_strict({{"nonplanar_layer_count", "1"}, {"nonplanar_max_angle", "0"}, {"wall_loops", "3"}});
    Model model;
    Print print;
    Test::init_print({TriangleMesh(shape)}, print, model, config);
    print.process();
    const auto &object = *print.objects().front();
    INFO(nonplanar_top_diagnostic(object).detail);
    const auto to_local = object.object_to_slice().inverse();
    double edges = 0., lateral = 0.;
    bool kept_planar = false;
    for (const Layer *layer : object.layers())
        for (const LayerRegion *region : layer->regions()) {
            const auto inspect = [&](const ExtrusionPath &path) {
                if (path.role() != erExternalPerimeter) return;
                if (!path.nonplanar_shell) {
                    kept_planar |= layer->print_z > 2.5;
                    return;
                }
                const auto &pts = path.polyline.points;
                for (size_t i = 1; i < pts.size(); ++i) {
                    const Vec3d a = to_local * (pts[i - 1].cast<double>() * SCALING_FACTOR);
                    const Vec3d b = to_local * (pts[i].cast<double>() * SCALING_FACTOR);
                    const double dx = std::abs(b.x() - a.x());
                    const double span = std::min(16., std::max(a.x(), b.x())) - std::max(2., std::min(a.x(), b.x()));
                    if (span < 0.) continue;
                    edges += span;
                    lateral += std::abs(b.y() - a.y()) * (dx == 0. ? 1. : span / dx);
                }
            };
            for_each_extrusion_path(region->perimeters, inspect);
            for_each_extrusion_path(region->fills, inspect);
        }
    CAPTURE(edges, lateral);
    if (width < 3. && teeth) {
        CHECK(shell_paths(object) == 0);
        CHECK(kept_planar);
    } else {
        CHECK(edges > 15.);
        CHECK(lateral < .03 * edges);
    }
}

TEST_CASE("Height-band repair preserves both slopes of one connected curved top", "[NonplanarTop][Regression]")
{
    auto config = curved_config(true);
    config.set_deserialize_strict("nonplanar_layer_count", "1");
    config.set_deserialize_strict("sequential_print_gantry_geometry", R"({"slices":[
        {"height":0,"polygons":["-0.65,-0.65;0.65,-0.65;0.65,0.65;-0.65,0.65"]},
        {"height":0.2,"polygons":["-0.35,-0.35;0.35,-0.35;0.35,0.35;-0.35,0.35"]},
        {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})");
    Print print;
    Model model;
    Test::init_print({swept_roof({0.f, 20.f, 40.f}, {2.f, 2.3f, 5.3f}, 12.f)}, print, model, config);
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
    const auto notices = curved.get_object(0)->step_state_with_warnings(posSlice).warnings;
    CHECK(std::any_of(notices.begin(), notices.end(), [](const auto &notice) {
        return notice.current && notice.message_id == PrintStateBase::SlicingNonplanarPartial;
    }));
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

TEST_CASE("A curved roof and stabilizing fins on native walls export together", "[NonplanarTop][SupportFin]")
{
    const bool brick = GENERATE(false, true);
    CAPTURE(brick);
    auto config = curved_config(true);
    config.set_deserialize_strict({
        {"perimeter_layering", brick ? "brick" : "standard"},
        {"staggered_perimeters", brick ? "1" : "0"}, {"wall_loops", "3"},
        {"support_stabilizing_fins", "1"}, {"enable_support", "0"},
        {"support_filament", "1"}, {"support_interface_filament", "1"},
        {"enable_prime_tower", "0"}, {"independent_support_layer_height", "0"},
        {"support_fin_gap", "0.3"}, {"support_fin_tab_spacing", "2"},
        {"support_fin_tab_height", "0.2"}, {"support_fin_thickness", "0.6"},
        {"support_fin_tab_width", "0.45"}, {"support_fin_spacing", "30"},
        {"support_fin_length", "8"}
    });
    TriangleMesh mesh = shallow_top();
    for (Vec3f &vertex : mesh.its.vertices)
        if (vertex.z() > 0.f) vertex.z() += 6.f;
    Print print;
    Model model;
    Test::init_print({mesh}, print, model, config);
    Vec3d placement = model.objects.front()->instances.front()->get_offset();
    placement.x() = placement.y() = 60.;
    model.objects.front()->instances.front()->set_offset(placement);
    print.apply(model, config);
    REQUIRE_NOTHROW(print.process());
    const auto &object = *print.objects().front();
    REQUIRE(shell_paths(object) > 0);
    REQUIRE_FALSE(object.support_layers().empty());
    const auto output = Test::gcode(print);
    GCodeReader reader;
    reader.apply_config(config);
    const std::string role_tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
    std::string role;
    bool saw_fin = false, saw_brick = false, saw_curved_z_move = false;
    reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.comment().rfind(role_tag, 0) == 0)
            role = line.comment().substr(role_tag.size());
        if (!line.extruding(state) || line.dist_XY(state) <= 0.) return;
        // Ordinary supports are off: these support beads can only be fins.
        saw_fin |= role == ExtrusionEntity::role_to_string(erSupportMaterial);
        saw_brick |= role == ExtrusionEntity::role_to_string(erStaggeredPerimeter);
        saw_curved_z_move |= role == ExtrusionEntity::role_to_string(erNonplanarSurface) &&
                             std::abs(line.dist_Z(state)) > 1e-4;
    });
    CHECK(saw_fin);
    CHECK(saw_brick == brick);
    CHECK(saw_curved_z_move);
}

TEST_CASE("Explicit Klipper XY tool changes use an Orca Z lift after curved printing", "[NonplanarShell]")
{
    auto config = curved_config(true, 2);
    config.set_deserialize_strict({
        {"gcode_flavor", "klipper"}, {"nozzle_diameter", "0.4,0.4"},
        {"single_extruder_multi_material", "0"}, {"enable_prime_tower", "0"},
        {"gcode_comments", "1"}, {"machine_start_gcode", "G90\nM83\nG1 X20 Y20 Z5 F6000\n"},
        {"change_filament_gcode",
            "G1 X75 Y70 F6000\n{if next_nozzle_id == 0}ACTIVATE_EXTRUDER EXTRUDER=extruder\n"
            "{else}ACTIVATE_EXTRUDER EXTRUDER=extruder1\n{endif}"}
    });
    Test::size_flush_to_nozzles(config);
    Print print;
    Model model;
    Test::init_print({shallow_top(), make_cube(10., 10., 4.)}, print, model, config);
    for (size_t i = 0; i < model.objects.size(); ++i) {
        Vec3d place = model.objects[i]->instances.front()->get_offset();
        place.x() = 50. + 50. * i;
        place.y() = 50.;
        model.objects[i]->instances.front()->set_offset(place);
        model.objects[i]->config.set("extruder", int(i + 1));
    }
    print.apply(model, config);
    print.process();
    REQUIRE(shell_paths(*print.objects().front()) > 0);
    const std::string output = Test::gcode(print);
    REQUIRE(output.find("ACTIVATE_EXTRUDER EXTRUDER=extruder1") != std::string::npos);
    REQUIRE(output.find("curved tool change clearance") != std::string::npos);
    CHECK(output.find("\nT1\n") == std::string::npos);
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
    enum class ShellLayer { Earlier, Same, Later };
    const bool self_collision = GENERATE(false, true);
    const auto shell_layer = GENERATE(ShellLayer::Earlier, ShellLayer::Same, ShellLayer::Later);
    CAPTURE(self_collision, shell_layer);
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
    // On a shared layer the independently scheduled shell follows the
    // ordinary fill. The contour must be checked *before* the shell starts.
    const auto *host = shell_layer == ShellLayer::Earlier ? layers.front() :
                       shell_layer == ShellLayer::Same ? layers[2] : layers.back();
    host->regions().front()->fills.append(first_course);
    ExtrusionPath contour(erTopSolidInfill, 0.08, 0.4, 0.2);
    contour.z_contoured = true;
    contour.contour_z_generated = true;
    contour.polyline.points = {Point3(coord_t(scale_(10.)), coord_t(0), coord_t(scale_(-0.13))),
                              Point3(coord_t(scale_(11.)), coord_t(0), coord_t(scale_(-0.13)))};
    if (self_collision) {
        // This contour clears the previous shell but its short descending
        // section encounters its own higher bead. Restoring the complete path
        // to its native Z=.6 avoids both collisions without dropping material.
        contour.polyline.points = {
            Point3(coord_t(scale_(10.)), coord_t(0), coord_t(scale_(0.1))),
            Point3(coord_t(scale_(10.1)), coord_t(0), coord_t(scale_(0.1))),
            Point3(coord_t(scale_(10.2)), coord_t(0), coord_t(0)),
            Point3(coord_t(scale_(11.)), coord_t(0), coord_t(0))};
        const auto gantry = load_nonplanar_gantry_geometry(print.config());
        REQUIRE(check_toolpath_self_clearance({Vec3d(10., 0., 0.7), Vec3d(10.1, 0., 0.7),
            Vec3d(10.2, 0., 0.6), Vec3d(11., 0., 0.6)}, contour.width, gantry, contour.height));
    }
    ExtrusionEntityCollection last_course;
    last_course.no_sort = true;
    last_course.append(contour);
    layers[2]->regions().front()->fills.append(last_course);
    const std::string gcode = Test::gcode(print);
    const auto marker = gcode.find("; Ordinary Z contour restored to planar height for toolhead clearance");
    if (shell_layer == ShellLayer::Later || (shell_layer == ShellLayer::Same && !self_collision)) {
        // A shell deposited several layers later must not change what the
        // native contour writer does before it. A safe contour on the
        // shell's own layer must likewise retain its original extrusion.
        CHECK(marker == std::string::npos);
        bool saw_contour = false;
        GCodeReader reader;
        reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
            if (line.cmd_is("G1") && line.has(E) && line.e() > 0. && line.dist_XY(state) > 0. &&
                std::abs(line.new_Z(state) - (self_collision ? 0.7 : 0.47)) < 1e-5)
                saw_contour = true;
        });
        REQUIRE(saw_contour);
        return;
    }
    REQUIRE(marker != std::string::npos);
    bool saw_complete_path = false;
    bool after_marker = false;
    double restored_length = 0.;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.raw().find("Ordinary Z contour restored to planar height") != std::string::npos) after_marker = true;
        if (!after_marker || saw_complete_path || !line.cmd_is("G1") || !line.has(E) || line.e() <= 0. || line.dist_XY(state) <= 0.) return;
        CHECK_THAT(line.new_Z(state), Catch::Matchers::WithinAbs(0.6, 1e-5));
        restored_length += line.dist_XY(state);
        saw_complete_path = restored_length >= 1. - 1e-5;
    });
    REQUIRE(saw_complete_path);
    CHECK_THAT(restored_length, Catch::Matchers::WithinAbs(1., 1e-5));
    CHECK(print.get_object(0)->printing_region(0).config().zaa_enabled.value);
    const auto *stored_course = dynamic_cast<const ExtrusionEntityCollection *>(layers[2]->regions().front()->fills.entities.back());
    REQUIRE(stored_course != nullptr);
    const auto *stored = dynamic_cast<const ExtrusionPath *>(stored_course->entities.front());
    REQUIRE(stored != nullptr);
    CHECK(stored->contour_z_generated);
    CHECK(stored->z_contoured);
    CHECK(stored->polyline.points == contour.polyline.points);
}

TEST_CASE("A blocked scarf approach emits a complete conventional wall before starting its lap", "[NonplanarTop][Regression]")
{
    auto config = curved_config(false);
    config.set_deserialize_strict({{"machine_start_gcode", "G90\nM83\nG1 X10 Y10 Z5"},
        {"machine_end_gcode", ""}, {"before_layer_change_gcode", ""}, {"layer_change_gcode", ""},
        {"wall_loops", "2"}, {"wall_sequence", "inner wall/outer wall"},
        {"seam_gap", "0"}, {"seam_slope_type", "all"}, {"seam_slope_conditional", "0"},
        {"seam_slope_inner_walls", "0"}, {"seam_slope_start_height", "10%"}, {"seam_start_on_inner_wall", "0"},
        {"z_hop", "0"}, {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.01,-0.01;0.01,-0.01;0.01,0.01;-0.01,0.01"]},
            {"height":0.04,"type":"box","polygons":["-1,-1;1,-1;1,1;-1,1"]}]})"}});
    Print print;
    Model model;
    Test::init_print({make_cube(4., 4., 1.)}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    // An already emitted shell turns on strict physical clearance. It is
    // well outside the cube: the same-layer inner wall is the obstacle.
    ExtrusionPath shell(erTopSolidInfill, 0.08, 0.4, 0.2);
    shell.nonplanar_shell = shell.z_contoured = true;
    shell.polyline.points = {Point3(coord_t(scale_(10.)), coord_t(0), coord_t(scale_(0.05))),
                             Point3(coord_t(scale_(11.)), coord_t(0), coord_t(scale_(0.05)))};
    ExtrusionEntityCollection course;
    course.no_sort = true;
    course.append(shell);
    print.get_object(0)->layers().front()->regions().front()->fills.append(course);
    const std::string gcode = Test::gcode(print);
    const auto marker = gcode.find("; Scarf seam replaced by conventional seam");
    REQUIRE(marker != std::string::npos);
    Vec2d first = Vec2d::Zero(), last = Vec2d::Zero();
    double z = 0., length = 0.;
    bool in_wall = false, finished = false;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (finished) return;
        if (line.raw().find("Scarf seam replaced by conventional seam") != std::string::npos) in_wall = true;
        if (!in_wall || (!line.cmd_is("G1") && !line.cmd_is("G0")) || line.dist_XY(state) == 0.) return;
        if (!line.has(E) || line.e() <= 0.) {
            finished = length > 0.;
            return;
        }
        if (length == 0.) {
            first = Vec2d(state.x(), state.y());
            z = state.z();
        }
        CHECK_THAT(line.new_Z(state), Catch::Matchers::WithinAbs(z, 1e-5));
        last = Vec2d(line.new_X(state), line.new_Y(state));
        length += line.dist_XY(state);
    });
    CHECK(length > 12.);
    CHECK((last - first).norm() < 0.01);
}

TEST_CASE("Non-planar clearance travel honours short arc and shell retraction limits", "[NonplanarTop][ArcOverhang][Regression]")
{
    const bool always_retract = GENERATE(false, true);
    const bool curved = GENERATE(false, true);
    CAPTURE(always_retract, curved);
    auto config = curved_config(false);
    config.set_deserialize_strict({{"machine_start_gcode", "G90\nM83\nG1 X10 Y10 Z5"}, {"machine_end_gcode", ""},
        {"before_layer_change_gcode", ""}, {"layer_change_gcode", ""}, {"z_hop", "0"}, {"wall_loops", "1"},
        {"gcode_comments", "1"}, {"retraction_length", "0.7"}, {"retraction_minimum_travel", always_retract ? "0" : "1.5"}});
    Print print;
    Model model;
    Test::init_print({Test::cube(1.)}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    const auto &layers = print.get_object(0)->layers();
    const auto stroke = [](ExtrusionRole role, double from, double to, double y, double dz) {
        ExtrusionPath path(role, 0.08, 0.45, 0.2);
        path.polyline.points = {Point3(coord_t(scale_(from)), coord_t(scale_(y)), coord_t(scale_(dz))),
                                Point3(coord_t(scale_(to)), coord_t(scale_(y)), coord_t(scale_(dz)))};
        path.z_contoured = path.nonplanar_shell = dz != 0.;
        return path;
    };
    // A curved course activates ordered clearance travel on the next layer.
    ExtrusionEntityCollection skin, arcs;
    skin.no_sort = arcs.no_sort = true;
    skin.append(stroke(erTopSolidInfill, -10., -9., 0., 0.05));
    if (curved) {
        skin.append(stroke(erTopSolidInfill, -9., -10., 0.42, 0.05));
        skin.append(stroke(erTopSolidInfill, -10., -9., 3., 0.05));
    }
    layers[0]->regions().front()->fills.append(skin);
    arcs.append(stroke(erArcOverhang, 10., 11., 0., 0.));
    arcs.append(stroke(erArcOverhang, 11., 10., 0.34, 0.));
    arcs.append(stroke(erArcOverhang, 10., 11., 3., 0.));
    layers[1]->regions().front()->fills.append(arcs);
    const std::string gcode = Test::gcode(print);
    const auto start = gcode.find(curved ? ";TYPE:Non-planar top surface" : ";TYPE:Arc overhang");
    REQUIRE(start != std::string::npos);
    const auto moves = gcode.substr(start, gcode.find(";TYPE:", start + 1) - start);
    INFO(moves);
    CHECK(moves.find("non-planar traverse") != std::string::npos);
    GCodeReader reader;
    std::vector<int> retractions;
    int count = 0;
    reader.parse_buffer(moves, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (!line.cmd_is("G1") || !line.has(E)) return;
        if (line.e() < 0.) ++count;
        if (line.e() > 0. && (line.has(X) || line.has(Y))) {
            retractions.push_back(count);
            count = 0;
        }
    });
    const std::vector<int> expected = {0, always_retract ? 1 : 0, 1};
    CHECK(retractions == expected);
}

TEST_CASE("Only obstructed native courses precede raised brick walls on curved jobs", "[NonplanarTop][Regression]")
{
    const bool adjacent = GENERATE(false, true);
    const auto role = GENERATE(erSolidInfill, erInternalInfill, erPerimeter, erTopSolidInfill);
    const bool dense = GENERATE(false, true);
    const bool special_course = GENERATE(false, true);
    auto config = curved_config(false);
    config.set_deserialize_strict({{"machine_start_gcode", "G90\nM83\nG1 X10 Y10 Z5"},
        {"machine_end_gcode", ""}, {"before_layer_change_gcode", ""}, {"layer_change_gcode", ""},
        {"z_hop", "0"}, {"wall_loops", "1"}, {"perimeter_layering", "brick"}, {"is_infill_first", "0"},
        {"sequential_print_gantry_geometry", R"({"slices":[
            {"height":0,"polygons":["-0.01,-0.01;0.01,-0.01;0.01,0.01;-0.01,0.01"]},
            {"height":0.04,"type":"box","polygons":["-1,-1;1,-1;1,1;-1,1"]}]})"}});
    Print print;
    Model model;
    Test::init_print({Test::cube(1.)}, print, model, config);
    model.objects.front()->instances.front()->set_offset(Vec3d(50., 50., 0.));
    print.apply(model, config);
    print.process();
    const auto &layers = print.get_object(0)->layers();
    const auto stroke = [](ExtrusionRole role, double x, double y, double dz, double length = 1.) {
        ExtrusionPath path(role, 0.08, 0.4, 0.2);
        path.polyline.points = {Point3(coord_t(scale_(x)), coord_t(scale_(y)), coord_t(scale_(dz))),
                                Point3(coord_t(scale_(x + length)), coord_t(scale_(y)), coord_t(scale_(dz)))};
        path.z_contoured = dz != 0.;
        return path;
    };
    auto shell = stroke(erTopSolidInfill, -10., 0., 0.05);
    shell.nonplanar_shell = true;
    // In the dense fixture neither endpoint of this long wall is in the
    // fill's grid cells: the index must cover its entire inflated centerline.
    auto brick = stroke(erPerimeter, dense ? 4. : 10., 0., 0.1, dense ? 16. : 1.);
    brick.staggered_perimeter = true;
    auto fill = stroke(role, 10., adjacent ? 0.65 : 3., 0.);
    if (role == erInternalInfill) fill.height = 0.4f; // Combined sparse courses retain their height.
    if (role == erPerimeter) {
        fill.staggered_transition = true;
        fill.height = 0.1f; // Nominal closing course above a previously raised inner wall.
        fill.inset_idx = 2;
    }
    if (special_course) {
        fill.z_contoured = true; // Endpoints coincide with the nominal plane.
        if (role == erPerimeter) fill.nonplanar_interlocking_wall = true;
        else if (role == erInternalInfill) fill.nonplanar_infill = true;
        else fill.np_flow = {1.f};
    }
    const auto append = [](ExtrusionEntityCollection &to, const ExtrusionPath &path) {
        ExtrusionEntityCollection course;
        course.no_sort = true;
        course.append(path);
        to.append(course);
    };
    append(layers[0]->regions().front()->fills, shell);
    std::vector<PrintedToolpathObstacle> exhaustive;
    auto add_brick = [&](const ExtrusionPath &wall) {
        append(layers[1]->regions().front()->perimeters, wall);
        const Vec2d from = unscale(wall.first_point()), to = unscale(wall.last_point());
        exhaustive.push_back(make_printed_toolpath_obstacle({Vec3d(from.x(), from.y(), 0.5),
                                                              Vec3d(to.x(), to.y(), 0.5)}, wall.width));
    };
    if (dense)
        for (size_t i = 0; i < 24; ++i) {
            auto distant = stroke(erPerimeter, 4., 12. + 0.65 * i, 0.1, 16.);
            distant.staggered_perimeter = true;
            add_brick(distant);
        }
    add_brick(brick);
    auto *region = layers[1]->regions().front();
    if (role == erTopSolidInfill) {
        // A lowered section must not prevent a neighbouring nominal line
        // in the same top fill group from being printed ahead of a brick.
        auto skin = stroke(role, 6., 3., -0.01);
        skin.contour_z_generated = true;
        ExtrusionEntityCollection group;
        group.no_sort = true;
        group.append(fill);
        group.append(skin);
        region->fills.append(group);
    } else
        append(role == erPerimeter ? region->perimeters : region->fills, fill);
    const double y = adjacent ? 0.65 : 3.;
    const bool must_move = bool(check_nonplanar_deposition_clearance(Vec3d(10., y, 0.4), Vec3d(11., y, 0.4),
        load_nonplanar_gantry_geometry(print.config()), exhaustive, fill.height));
    REQUIRE(must_move == adjacent);
    if (special_course && must_move) {
        // A native-order repair cannot silently promote an independently
        // generated course. At the original order the physical check rejects
        // it; a false promotion would make this otherwise valid slice pass.
        REQUIRE_THROWS_AS(Test::gcode(print), SlicingError);
        return;
    }
    const auto gcode = Test::gcode(print);
    if (role == erTopSolidInfill)
        CHECK(gcode.find(";TYPE:Z-contoured top surface") != std::string::npos);
    std::vector<int> ordered_heights_um;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("G1") && line.has(E) && line.e() > 0. && line.dist_XY(state) > 0. &&
            std::max(state.x(), line.new_X(state)) > 59. && state.y() < 56. && line.new_Y(state) < 56.)
            ordered_heights_um.push_back(int(std::lround(line.new_Z(state) * 1000.)));
    });
    const std::vector<int> expected = must_move ? std::vector<int>{400, 500} : std::vector<int>{500, 400};
    CHECK(ordered_heights_um == expected);
    CHECK((gcode.find("; Infill before raised brick wall") != std::string::npos) == (adjacent && role != erPerimeter));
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
        // Enough work to split this layer across fitting workers.
        for (int i = 0; i < 264; ++i) {
            ExtrusionPath additional = wall;
            additional.width = 0.35f + 0.01f * (i % 12);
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
    if (varying_widths) {
        REQUIRE_THROWS_AS(layer->make_contour_z(surface, false, [](Layer::ContourStage, size_t, size_t) {
            throw CanceledException();
        }), CanceledException);
        for (size_t i = 0; i < paths.size(); ++i) {
            REQUIRE(paths[i]->polyline.points == original[i].polyline.points);
            REQUIRE(paths[i]->contour_z_generated == original[i].contour_z_generated);
        }
    }
    // Callbacks can arrive on worker threads. Collect the values here and
    // assert on the test thread once the transaction has joined.
    std::vector<size_t> fitted;
    size_t fit_total = 0;
    layer->make_contour_z(surface, false, [&](Layer::ContourStage stage, size_t done, size_t total) {
        if (stage == Layer::ContourStage::Fit) {
            fitted.push_back(done);
            fit_total = total;
        }
    });
    REQUIRE_FALSE(fitted.empty());
    CHECK(std::is_sorted(fitted.begin(), fitted.end()));
    CHECK(fitted.back() == fit_total);
    if (varying_widths) CHECK(fit_total >= 528);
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

TEST_CASE("Surface path progress follows layers across objects without restarting", "[NonplanarTop][Progress]")
{
    Print print;
    Model model;
    Test::init_print({shallow_top(), shallow_top(.04f)}, print, model, curved_config(true));
    std::vector<int> progress;
    std::vector<std::string> layers;
    print.set_status_callback([&](const PrintBase::SlicingStatus &status) {
        if (status.text.find("Fitting surface paths and checking clearance: layer ") == 0)
            layers.push_back(status.text);
        if (status.percent >= 40 && status.percent < 50)
            progress.push_back(status.percent);
    });
    print.process();
    REQUIRE(layers.size() >= 2);
    REQUIRE_FALSE(progress.empty());
    CHECK(std::is_sorted(progress.begin(), progress.end()));
    CHECK(progress.front() < progress.back());
    for (const PrintObject *object : print.objects()) {
        const std::string suffix = " of " + std::to_string(object->layer_count()) +
                                   " (" + object->model_object()->name + ")";
        CHECK(std::any_of(layers.begin(), layers.end(), [&](const std::string &s) {
            return s.find(suffix) != std::string::npos;
        }));
    }
}

TEST_CASE("Parallel curved objects advance a single monotonic mesh preparation percentage", "[NonplanarShell][Progress]")
{
    Print print;
    Model model;
    auto config = curved_config(true);
    Test::init_print({shallow_top(), shallow_top(.04f)}, print, model, config);
    std::vector<int> planner_percent;
    print.set_status_callback([&](const PrintBase::SlicingStatus &status) {
        if (status.text.find("Curved tops, pass ") != std::string::npos)
            planner_percent.push_back(status.percent);
    });
    print.process();
    REQUIRE(planner_percent.size() > 2);
    CHECK(std::is_sorted(planner_percent.begin(), planner_percent.end()));
    CHECK(planner_percent.front() < planner_percent.back());
}

namespace {
const std::string service_script =
    "G1 E-.7 F2700\nG1 F21000\nM204 S7000\nG27 W3 Z0.2 P2 R8 V45 A1\nT[next_extruder] S1 L0 D0\n"
    "M104 S240\nG12 S90\nG12 S1\nG12 S30 F1\nM106 S10\nM109 S240\nM906 P1\nM83\n"
    "G1 E8 F1200\nM400\nM201 E149.747\nG1 E3.4 F52.4113\nG91\nM83\nG1 E5.82348 F69.8817\n"
    "G1 Y-1.5 E4.36761 F69.8817\nG1 Y1.5 E4.36761 F199.662\nG90\nM83\nM400\nM201 E5000\n"
    "M906 P0\nG1 E-1.05 F2700\nG1 F21000\nG12 S1\nG12 S91\nG0 Z3.1 ; retain clearance\nG1 F21000\n";
}

TEST_CASE("Bounded service validates startup calibration and the complete motion sequence", "[NonplanarShell][Service]")
{
    const std::string start = "G90\nG427 T0,2 R2 P3 ; calibration\n";
    const std::set<unsigned> expected{0, 2};
    CHECK(nonplanar_calibrated_tools(start) == expected);
    CHECK(nonplanar_calibrated_tools(start + "M218 T2 Z1\n").empty());
    CHECK(nonplanar_calibrated_tools(start + "n17 m0218t2z1\n").empty());
    CHECK(nonplanar_calibrated_tools(start + "g427 T2 R2 P3\n").empty());
    CHECK(nonplanar_calibrated_tools(start + ";M218 T2 Z1\n") == expected);
    CHECK(nonplanar_service_calibration_changed("; change\rM218 T2 Z1\n"));
    CHECK_FALSE(nonplanar_service_calibration_changed("; change\r\nM204 S7000\n"));
    CHECK(nonplanar_calibrated_tools("G427 T0,2, R2 P3").empty());
    CHECK(nonplanar_calibrated_tools("G427 T0,2,8 R2 P3").empty());
    CHECK(nonplanar_calibrated_tools("G427 T0,02 R2 P3").empty());
    CHECK(nonplanar_calibrated_tools("; G427 T0,2 R2 P3").empty());
    CHECK(nonplanar_calibrated_tools(start + start).empty());
    std::string script = service_script;
    script.replace(script.find("[next_extruder]"), std::string("[next_extruder]").size(), "2");
    const auto service = nonplanar_bounded_service(script, 2);
    REQUIRE(service);
    CHECK_THAT(service->park_lift, Catch::Matchers::WithinAbs(.2, 1e-6));
    CHECK(script.substr(service->restore_offset, service->restore_length) == "G0 Z3.1");
    CHECK_FALSE(nonplanar_bounded_service(script, 1));
    const auto asa = script + "M572 S0.02 ; Filament gcode\nM142 S40 ; set heatbreak target temp\n";
    CHECK(nonplanar_bounded_service(asa, 2));
    CHECK_FALSE(nonplanar_bounded_service(asa + "M142 S40\n", 2));
    CHECK_FALSE(nonplanar_bounded_service(asa + "G0 Z0.1\n", 2));
    for (const char *malformed : {"M142", "M142 S", "M142 S40 T1", "M142 S40 Z0", "M142 S40 S20",
                                 "M142 S4.0.0", "M142 S-1", "M142 S101", "M142 S40 G28"}) {
        CAPTURE(malformed);
        CHECK_FALSE(nonplanar_bounded_service(script + malformed, 2));
    }
    auto park_first = script;
    park_first.insert(park_first.find("T2 S1"), "P0 S1 L0 D0\n");
    park_first.replace(park_first.find("G12 S30 F1"), 10, "M400\nG12 S30");
    park_first.insert(park_first.find("G12 S91"), "G12 S30\n");
    CHECK(nonplanar_bounded_service(park_first, 2));
    for (const auto &[from, to] : std::vector<std::pair<std::string, std::string>> {
             {"G27 W3", "G27 W2"}, {"Z0.2", "Z-0.2"}, {"Z0.2", "Z0.2 Z0.2"}, {"L0 D0", "L1 D0"},
             {"P2 R8", "P2.0 R8"}, {"Z0.2", "Z0.2.1"}, {"Z0.2", "Z90"}, {"R8", "R1000"},
             {"V45", "V1000"}, {"A1", "A90"}, {"G1 E8", "G1 E8 F1200\nG1 E8"},
             {"M109 S240", "M109 S240\nM218 T2 Z1"}, {"M109 S240", "M109 S240\nM906 Z2"},
             {"M906 P1", ""}, {"M906 P0", ""}, {"M906 P1", "M906 P1\nM906 P1"},
             {"G12 S90", "G12 S90\nG28"}, {"G12 S91", ""}, {"G12 S1", "G12 S1 X0"},
             {"G12 S91", "G12 S91\nM142 S40"},
             {"Y-1.5", "Y-2.5"}, {"Y1.5", "Y1.4"}, {"G90", "G91"}, {"G91\nM83", "G91"},
             {"G0 Z3.1", "G0 X10 Z3.1"}, {"G0 Z3.1", "G0 Z3.1\nM600"}, {"E-.7", "E.7"}}) {
        CAPTURE(from, to);
        std::string altered = script;
        altered.replace(altered.find(from), from.size(), to);
        CHECK_FALSE(nonplanar_bounded_service(altered, 2));
    }
}

TEST_CASE("A local curved window requires every host and a completed higher model layer", "[NonplanarShell][Regression]")
{
    ToolOrdering order;
    auto &layers = order.layer_tools();
    for (double z : {0.2, 0.4, 1., 1.2, 1.4, 2., 3.}) {
        layers.emplace_back(z);
        layers.back().extruders = {0};
        layers.back().has_object = true;
    }
    layers.front().extruders = {1};
    layers.back().extruders = {1};
    const auto clear = [&] { return nonplanar_service_window_clear(order, 0, {1., 1.4}, 2.); };
    REQUIRE(clear());
    CHECK_FALSE(nonplanar_service_window_clear(order, 0, {1., 1.4}, 2.01));
    CHECK_FALSE(nonplanar_service_window_clear(order, 0, {1., 1.4, 2.2}, 2.));
    CHECK_FALSE(nonplanar_service_window_clear(order, 0, {1.4, 1.}, 2.));
    CHECK_FALSE(nonplanar_service_window_clear(order, 0, {1., 1.3}, 2.));
    CHECK_FALSE(nonplanar_service_window_clear(order, 0, {1., 1.4}, std::numeric_limits<double>::quiet_NaN()));
    SECTION("No prior return to the body tool") { layers[1].extruders = {1}; CHECK_FALSE(clear()); }
    SECTION("Temporary switch before the final host") { layers[3].extruders = {0, 1, 0}; CHECK_FALSE(clear()); }
    SECTION("Pending tool change on the handoff layer") { layers[5].extruders = {0, 1}; CHECK_FALSE(clear()); }
    SECTION("Missing ordinary layer") { layers[5].has_object = false; CHECK_FALSE(clear()); }
    SECTION("Missing final host") { layers[4].has_object = false; CHECK_FALSE(clear()); }
    SECTION("Stale layer heights after the apparent handoff") { layers[6].print_z = 1.6; CHECK_FALSE(clear()); }
    SECTION("Tool override inside the window") { layers[4].extruder_override = 2; CHECK_FALSE(clear()); }
    SECTION("Mixed filament resolution") { layers[3].mixed_filament_resolution[0] = 1; CHECK_FALSE(clear()); }
}

TEST_CASE("Opaque support changes preserve early planar roofs and later curved roofs", "[NonplanarShell][Regression]")
{
    enum class ServiceTest { Unknown, Bounded, TooTall, Premature, Distant, DistantStation, UnsupportedStation, UnsafeReturn,
                             DeepSkin, MixedSkin };
    const auto mode = GENERATE(ServiceTest::Unknown, ServiceTest::Bounded, ServiceTest::TooTall, ServiceTest::Premature, ServiceTest::Distant,
                               ServiceTest::DistantStation, ServiceTest::UnsupportedStation, ServiceTest::UnsafeReturn,
                               ServiceTest::DeepSkin, ServiceTest::MixedSkin);
    const bool bounded = mode == ServiceTest::Bounded || mode == ServiceTest::TooTall;
    const bool high_restore = mode == ServiceTest::DistantStation || mode == ServiceTest::UnsupportedStation;
    const bool partial = mode == ServiceTest::DeepSkin || mode == ServiceTest::MixedSkin;
    const bool distant = mode == ServiceTest::Distant || high_restore || mode == ServiceTest::UnsafeReturn || partial;
    const float service_height = distant ? 10.f : mode == ServiceTest::Premature ? 8.f : 4.f;
    auto config = curved_config(true, 2);
    config.set_deserialize_strict({
        {"change_filament_gcode", "G27\nT[next_extruder]\n"}, {"gcode_flavor", "marlin"},
        {"single_extruder_multi_material", "0"}, {"nozzle_diameter", "0.4,0.4"},
        {"enable_prime_tower", "0"}, {"enable_support", "1"}, {"support_type", "normal(manual)"},
        {"support_filament", "1"}, {"support_interface_filament", "2"}, {"support_interface_top_layers", "2"},
        {"support_interface_bottom_layers", "0"}, {"support_on_build_plate_only", "1"}
    });
    if (bounded || high_restore || mode == ServiceTest::UnsafeReturn) {
        std::string station = service_script;
        if (high_restore)
            station.replace(station.find("G0 Z3.1"), 7, "G0 Z10.5");
        config.set_deserialize_strict({
            {"machine_start_gcode", "G90\nG427 T0,1 R2 P3\n"}, {"gcode_flavor", "marlin2"},
            {"nonplanar_service_z_drop", bounded ? "3" : "-1"}, {"change_filament_gcode", station}
        });
        config.set_key_value("filament_start_gcode", new ConfigOptionStrings({
            "M572 S0.02 ; Filament gcode\nM142 S40 ; set heatbreak target temp", "; Filament gcode\n"}));
        if (mode == ServiceTest::TooTall)
            config.set_deserialize_strict("printable_height", "8.5");
        if (mode == ServiceTest::UnsupportedStation)
            config.set_deserialize_strict("gcode_flavor", "marlin");
    }
    constexpr double roof_width = 2.4;
    TriangleMesh low_roof = shallow_top();
    if (partial) {
        // The high support interface forces a service-window retry. The
        // shoulder can reach one of two roofs on its deeper courses, but
        // clears both on a single finishing course. Narrow wall-only
        // roofs exercise native clearance, not the dense-fill preflight.
        config.set_deserialize_strict({
            {"nonplanar_max_angle", "0"}, {"nonplanar_layer_count", "5"},
            {"wall_loops", "3"}, {"top_layer_direction", "0"},
            {"top_shell_layers", mode == ServiceTest::MixedSkin ? "6" : "5"},
            {"sequential_print_gantry_geometry", R"({"slices":[
                {"height":0,"polygons":["-0.05,-0.05;0.05,-0.05;0.05,0.05;-0.05,0.05"]},
                {"height":0.3,"type":"box","polygons":["-0.5,-20;0.5,-20;0.5,20;-0.5,20"]},
                {"height":1,"polygons":["-0.5,-0.5;0.5,-0.5;0.5,0.5;-0.5,0.5"]}]})"}
        });
        low_roof = make_cube(20., roof_width, 4.);
        for (Vec3f &v : low_roof.its.vertices)
            if (v.z() > 0.) v.z() = 3.2f + .0325f * v.x();
        TriangleMesh second = low_roof;
        second.translate(30.f, 0.f, 0.f);
        low_roof.merge(second);
        TriangleMesh bar = make_cube(20., 1., 3.2);
        bar.translate(0.f, float(roof_width + 2.), 0.f);
        low_roof.merge(bar);
    }
    Test::size_flush_to_nozzles(config);
    TriangleMesh high = shallow_top();
    for (Vec3f &vertex : high.its.vertices)
        if (vertex.z() > 0.) vertex.z() += service_height + 1.f;
    TriangleMesh second_low = shallow_top();
    second_low.translate(0.f, 30.f, 0.f);
    high.merge(second_low);
    TriangleMesh pedestal = make_cube(4., 4., service_height);
    TriangleMesh shelf = make_cube(12., 12., 1.);
    shelf.translate(-4.f, -4.f, service_height);
    pedestal.merge(shelf);
    Print print;
    Model model;
    Test::init_print({low_roof, high, pedestal}, print, model, config);
    ModelVolume &volume = *model.objects.back()->volumes.front();
    const auto &mesh = volume.mesh().its;
    TriangleSelector paint(volume.mesh());
    const double underside = volume.mesh().bounding_box().max.z() - 1.;
    for (size_t i = 0; i < mesh.indices.size(); ++i) {
        const auto &face = mesh.indices[i];
        const auto &a = mesh.vertices[face[0]], &b = mesh.vertices[face[1]], &c = mesh.vertices[face[2]];
        if (std::abs(a.z() - underside) < 1e-5 && (b - a).cross(c - a).z() < 0.)
            paint.set_facet(int(i), EnforcerBlockerType::ENFORCER);
    }
    REQUIRE(volume.supported_facets.set(paint));
    for (size_t i = 0; i < model.objects.size(); ++i) {
        auto *instance = model.objects[i]->instances.front();
        Vec3d place = instance->get_offset();
        place.x() = 35. + 55. * i;
        place.y() = 50.;
        instance->set_offset(place);
    }
    print.apply(model, config);
    CAPTURE(bounded, distant);
    if (bounded) REQUIRE(print.nonplanar_support_tool_floor() == 0.);
    else REQUIRE(print.nonplanar_support_tool_floor() > service_height);
    REQUIRE(print.nonplanar_support_tool_floor() < service_height + 3.);
    if (partial) {
        auto &low = *print.get_object(0);
        low.slice();
        const auto cover = nonplanar_top_footprint(low);
        INFO(nonplanar_top_diagnostic(low).detail);
        REQUIRE(cover != nullptr);
        const double coverage = area(union_ex(*cover)) * sqr(SCALING_FACTOR);
        CAPTURE(coverage);
        // An explicitly all-curved skin must keep its requested depth.
        // A mixed one can exchange obstructed courses for planar backing.
        CHECK(coverage > .9 * 20. * roof_width);
        if (mode == ServiceTest::MixedSkin)
            CHECK(coverage > .9 * 2. * 20. * roof_width);
        else
            CHECK(coverage < 1.1 * 20. * roof_width);
        return;
    }
    if (mode == ServiceTest::Premature) {
        // Paint reaches high enough to attempt the roof, but the two real
        // interface courses begin below the handoff. Replan the low object
        // conservatively, keeping its neighbour's later curved courses.
        auto &low = *print.get_object(0);
        low.slice();
        REQUIRE(nonplanar_top_footprint(low));
        REQUIRE(nonplanar_fin_service_floor(low) < print.nonplanar_support_tool_floor());
    }
    print.process();
    CHECK((shell_paths(*print.get_object(0)) > 0) == (bounded || distant));
    if (distant) {
        CHECK(nonplanar_service_handoff_z(*print.get_object(0), print.tool_ordering()) > 7.);
        CHECK(nonplanar_service_handoff_z(*print.get_object(1), print.tool_ordering()) == 0.);
    } else if (!bounded)
        CHECK(nonplanar_top_diagnostic(*print.get_object(0)).failure == NonplanarTopFailure::SupportToolChange);
    CHECK(shell_paths(*print.get_object(1)) > 0);
    if (mode == ServiceTest::TooTall || mode == ServiceTest::UnsafeReturn || mode == ServiceTest::UnsupportedStation) {
        // A lift exceeding the machine limit, a low return or an unsupported
        // station dialect must fail even if the layer schedule is valid.
        REQUIRE_THROWS_AS(Test::gcode(print), SlicingError);
        return;
    }
    const std::string output = Test::gcode(print);
    GCodeReader reader;
    reader.apply_config(config);
    const std::string role_tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
    std::string role;
    size_t index = 0, first_curved = 0, last_park = 0;
    bool interface_tool_used = false, low_curved = false, high_curved = false;
    size_t lifted_changes = 0, explicit_returns = 0;
    bool in_service = false, expect_z = false, expect_xy = false;
    double deposited = 0., depart_x = 0., depart_y = 0., safe_z = 0.;
    reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        ++index;
        if ((expect_z || expect_xy) && (line.cmd_is("G0") || line.cmd_is("G1")) &&
            (line.has_x() || line.has_y() || line.has_z())) {
            CHECK_FALSE(state.relative_xyz());
            CHECK_FALSE(line.has_e());
            if (expect_z) {
                CHECK(line.has_z());
                CHECK_FALSE(line.has_x());
                CHECK_FALSE(line.has_y());
                CHECK_THAT(line.new_Z(state), Catch::Matchers::WithinAbs(safe_z, .001));
                expect_z = false;
                expect_xy = true;
            } else {
                CHECK_FALSE(line.has_z());
                CHECK(line.has_x());
                CHECK(line.has_y());
                CHECK_THAT(line.new_X(state), Catch::Matchers::WithinAbs(depart_x, .001));
                CHECK_THAT(line.new_Y(state), Catch::Matchers::WithinAbs(depart_y, .001));
                expect_xy = false;
                ++explicit_returns;
            }
        }
        if (line.cmd_is("G27")) {
            last_park = index;
            in_service = true;
            if (bounded && first_curved) {
                CHECK(state.z() > deposited + 3.);
                depart_x = state.x();
                depart_y = state.y();
                safe_z = state.z();
                ++lifted_changes;
            }
        }
        if (line.cmd_is("G12") && line.raw().find("S91") != std::string::npos) {
            in_service = false;
            expect_z = first_curved && bounded;
        }
        if (!bounded && (line.cmd_is("T0") || line.cmd_is("T1"))) in_service = false;
        if (line.cmd_is("T1")) interface_tool_used = true;
        if (line.comment().rfind(role_tag, 0) == 0) role = line.comment().substr(role_tag.size());
        if (!in_service && line.extruding(state) && line.dist_XY(state) > 0.) {
            deposited = std::max(deposited, double(line.new_Z(state)));
            if (role == ExtrusionEntity::role_to_string(erNonplanarSurface)) {
                if (first_curved == 0) first_curved = index;
                low_curved |= line.new_Z(state) < 3.1;
                high_curved |= line.new_Z(state) > 6.;
            }
        }
    });
    REQUIRE(interface_tool_used);
    REQUIRE(last_park > 0);
    if (mode != ServiceTest::Premature) CHECK(low_curved);
    CHECK(high_curved);
    if (bounded) {
        CHECK(first_curved < last_park);
        CHECK(lifted_changes > 0);
        CHECK(explicit_returns == lifted_changes);
    } else if (distant) {
        CHECK(first_curved < last_park);
        CHECK(lifted_changes == 0);
    } else
        CHECK(first_curved > last_park);

    // Changing paint on the third object must invalidate its unrelated
    // neighbour's now-eligible roof, even when that neighbour is untouched.
    volume.supported_facets.reset();
    print.apply(model, config);
    CHECK_THAT(print.nonplanar_support_tool_floor(), Catch::Matchers::WithinAbs(0., 1e-6));
    print.process();
    CHECK(shell_paths(*print.get_object(0)) > 0);
}
