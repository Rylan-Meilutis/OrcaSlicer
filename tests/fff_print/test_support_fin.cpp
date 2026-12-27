#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <cmath>
#include <algorithm>
#include <cstddef>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "test_helpers.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Exception.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCode/ToolOrdering.hpp"
#include "libslic3r/NonplanarTopSlice.hpp"
#include "libslic3r/Support/SupportFin.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Layer.hpp"
#include "libslic3r/MachineTopology.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintBase.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/SlicesToTriangleMesh.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;

namespace {
class FinTestPrint : public Print {
public:
    using Print::invalidate_step;
};
DynamicPrintConfig fin_config(bool enabled, unsigned int filaments = 1)
{
    auto config = Test::multifilament_config(filaments, {
        {"enable_support", "0"}, {"support_stabilizing_fins", enabled ? "1" : "0"},
        {"support_fin_thickness", "0.6"}, {"support_fin_tab_width", "0.45"},
        {"support_fin_base_width", "0"}, {"support_fin_bridge_height", "0"},
        {"support_fin_tab_height", "0.2"}, {"support_fin_tab_spacing", "2"},
        {"support_fin_spacing", "30"}, {"support_fin_length", "8"}, {"support_fin_gap", "0.3"},
        {"layer_height", "0.2"}, {"initial_layer_print_height", "0.2"},
        {"nozzle_diameter", "0.4"}, {"brim_type", "no_brim"}, {"skirt_loops", "0"},
        {"perimeter_layering", "standard"}, {"nonplanar_layers", "0"}, {"top_surface_z_mode", "disabled"},
        {"independent_support_layer_height", "0"}, {"support_filament", "1"},
        {"support_interface_filament", "1"}, {"flush_into_support", "0"}});
    config.set_deserialize_strict("enable_prime_tower", "0");
    return config;
}

void prepare(Print &print, Model &model, const DynamicPrintConfig &config, TriangleMesh mesh = make_cube(10., 10., 6.))
{
    Test::init_print({mesh}, print, model, config);
    Vec3d offset = model.objects.front()->instances.front()->get_offset();
    const Vec3d center = model.objects.front()->instance_bounding_box(0).center();
    offset.x() += 60. - center.x();
    offset.y() += 60. - center.y();
    model.objects.front()->instances.front()->set_offset(offset);
    print.apply(model, config);
}

void prepare_underside_fin(Print &print, Model &model, const DynamicPrintConfig &config, double slope, bool process = true)
{
    TriangleMesh mesh = make_cube(4., 8., 6.);
    TriangleMesh roof = make_cube(30., 8., 1.);
    roof.translate(Vec3f(0., 0., 6.));
    mesh.merge(roof);
    if (slope != 0.) {
        Transform3d shear = Transform3d::Identity();
        shear.linear()(2, 0) = slope;
        mesh.transform(shear);
    }
    prepare(print, model, config, mesh);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    const auto &geometry = volume.mesh().its;
    const double min_z = volume.mesh().bounding_box().min.z();
    for (size_t i = 0; i < geometry.indices.size(); ++i)
        if (its_face_normal(geometry, i).z() < -.85f &&
            geometry.vertices[geometry.indices[i][0]].z() > min_z + 5.)
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
    REQUIRE(volume.supported_facets.set(selector));
    print.apply(model, config);
    if (process) print.process();
}

// Count a change in width along one continuous road as a single line.
std::vector<const ExtrusionEntity *> fin_roads(const SupportLayer &layer, bool contacts_only = false)
{
    std::vector<const ExtrusionEntity *> result;
    for (const auto *group : layer.support_fills.entities) {
        if (contacts_only ? !is_support_fin_contact(*group) : !is_support_fin_collection(*group)) continue;
        REQUIRE(group->role() == erSupportMaterial);
        for (const auto *road : static_cast<const ExtrusionEntityCollection &>(*group).entities) {
            if (const auto *multi = dynamic_cast<const ExtrusionMultiPath *>(road)) {
                REQUIRE_FALSE(multi->empty());
                for (size_t i = 1; i < multi->paths.size(); ++i)
                    REQUIRE(multi->paths[i - 1].last_point() == multi->paths[i].first_point());
            }
            result.push_back(road);
        }
    }
    return result;
}

double support_volume(const PrintObject &object)
{
    double result = 0.;
    for (const SupportLayer *layer : object.support_layers()) result += layer->support_fills.total_volume();
    return result;
}
}

TEST_CASE("Stabilizing fins are bed anchored and touch the model only in narrow tab bands", "[SupportFin]")
{
    Print print;
    Model model;
    auto config = fin_config(true);
    prepare(print, model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    REQUIRE_FALSE(object.has_support());
    REQUIRE(object.has_support_material());
    REQUIRE(object.support_layers().size() == object.layers().size());
    double previous = 0.;
    size_t contacts = 0;
    for (const SupportLayer *layer : object.support_layers()) {
        CHECK_THAT(layer->print_z - layer->height, Catch::Matchers::WithinAbs(previous, 1e-5));
        previous = layer->print_z;
        const Layer *model_layer = object.layers()[layer->id()];
        const ExPolygons touching = intersection_ex(layer->support_islands, model_layer->lslices);
        if (!touching.empty()) {
            ++contacts;
            CHECK_THAT(std::remainder(layer->print_z, 2.), Catch::Matchers::WithinAbs(0., 1e-5));
            double area = 0.;
            for (const auto &polygon : touching) area += polygon.area() * SCALING_FACTOR * SCALING_FACTOR;
            CHECK(area < 4. * 0.45 * 0.1);
        }
    }
    CHECK(contacts == 3);
    CHECK(support_volume(object) > 0.);
    CHECK(support_volume(object) < 4. * 9. * 0.6 * 6.);
    const std::string output = Test::gcode(print);
    GCodeReader reader;
    reader.apply_config(config);
    double emitted_volume = 0.;
    bool support_role = false;
    reader.parse_buffer(output, [&](GCodeReader &self, const GCodeReader::GCodeLine &line) {
        const std::string_view comment = line.comment();
        if (comment.find("TYPE:") != std::string_view::npos)
            support_role = comment.find("TYPE:Support") != std::string_view::npos;
        if (support_role && line.extruding(self) && line.dist_XY(self) > 0.)
            emitted_volume += line.dist_E(self) * 0.25 * PI * 1.75 * 1.75;
    });
    CHECK_THAT(emitted_volume, Catch::Matchers::WithinAbs(support_volume(object), 0.05));
}

TEST_CASE("Disabling stabilizing fins removes derived geometry without changing the model", "[SupportFin][Regression]")
{
    Print print;
    Model model;
    auto config = fin_config(true);
    prepare(print, model, config);
    const auto source = model.objects.front()->volumes.front()->mesh().its.vertices;
    print.process();
    REQUIRE(support_volume(*print.objects().front()) > 0.);
    const double volume = support_volume(*print.objects().front());
    print.process();
    CHECK_THAT(support_volume(*print.objects().front()), Catch::Matchers::WithinAbs(volume, 1e-8));
    config.set_deserialize_strict("support_stabilizing_fins", "0");
    print.apply(model, config);
    print.process();
    CHECK(print.objects().front()->support_layers().empty());
    CHECK(model.objects.front()->volumes.front()->mesh().its.vertices == source);
}

TEST_CASE("Stabilizing fins do not enable overhang support generation", "[SupportFin]")
{
    const bool fin_only_type = GENERATE(false, true);
    const bool fins = GENERATE(false, true);
    TriangleMesh mesh = make_cube(10., 10., 6.);
    TriangleMesh roof = make_cube(18., 10., 1.);
    roof.translate(Vec3f(-4., 0., 6.));
    mesh.merge(roof);
    Print print;
    Model model;
    auto config = fin_config(!fin_only_type && fins);
    if (fin_only_type) {
        config.set_deserialize_strict("enable_support", fins ? "1" : "0");
        config.set_deserialize_strict("support_type", "fin(auto)");
        config.set_deserialize_strict("enforce_support_layers", "2");
    }
    prepare(print, model, config, mesh);
    print.process();
    REQUIRE_FALSE(print.objects().front()->has_support());
    if (!fins) CHECK(print.objects().front()->support_layers().empty());
    else {
        // Candidate strips are outside the complete model projection, never
        // beneath the overhanging roof. Tabs alone may enter its outer edge.
        REQUIRE_FALSE(print.objects().front()->support_layers().empty());
        for (const SupportLayer *layer : print.objects().front()->support_layers())
            for (const ExtrusionEntity *paths : layer->support_fills.entities)
                CHECK(paths->role() == erSupportMaterial);
    }
}

TEST_CASE("Stabilizing fins reject incompatible geometry and material ownership", "[SupportFin]")
{
    const std::string option = GENERATE("spiral_mode", "independent_support_layer_height", "enable_prime_tower");
    CAPTURE(option);
    auto config = fin_config(true);
    config.set_deserialize_strict(option, "1");
    if (option == "enable_prime_tower") config.set_deserialize_strict("enable_wrapping_detection", "1");
    if (option == "independent_support_layer_height") config.set_deserialize_strict("enable_support", "1");
    Print print;
    Model model;
    prepare(print, model, config);
    if (option == "enable_prime_tower") REQUIRE(print.config().enable_prime_tower.value);
    CHECK_THROWS_AS(print.process(), SlicingError);
}

TEST_CASE("Curved top layers do not block fins on a planar wall", "[SupportFin]")
{
    auto config = fin_config(true);
    const std::string option = GENERATE("nonplanar_layers", "nonplanar_infill");
    config.set_deserialize_strict(option, "1");
    Print print;
    Model model;
    prepare(print, model, config);
    REQUIRE_NOTHROW(print.process());
    CHECK(support_volume(*print.objects().front()) > 0.);
}

TEST_CASE("Side fins avoid raised and lowered roads without discarding distant fins", "[SupportFin][Regression]")
{
    const bool raised = GENERATE(false, true);
    auto config = fin_config(true);
    FinTestPrint print;
    Model model;
    prepare(print, model, config);
    print.process();
    PrintObject &object = *print.get_object(size_t(0));
    REQUIRE_FALSE(object.support_layers().empty());
    const SupportLayer *first = object.support_layers().front();
    const auto &fin = dynamic_cast<const ExtrusionEntityCollection &>(*first->support_fills.entities.front());
    const auto &body = dynamic_cast<const ExtrusionPath &>(*fin.entities.front());
    const Point center = body.first_point() + (body.last_point() - body.first_point()) * 0.5;
    const Point offset = Point::new_scale(0.2, 0.);
    const Polyline obstruction(center - offset, center + offset);
    // A road which lies outside the nominal model slice and crosses the
    // fin on a different physical layer. The other three fins are unaffected.
    ExtrusionPath road(erInternalInfill, 0.08, 0.45f, 0.2f);
    road.polyline = Polyline3(obstruction);
    road.z_contoured = true;
    for (Point3 &p : road.polyline.points) p.z() = scaled<coord_t>(raised ? 0.4 : -0.4);
    ExtrusionEntityCollection island;
    island.append(std::move(road));
    object.layers().at(5)->regions().front()->fills.append(std::move(island));
    print.invalidate_step(psWipeTower);
    print.process();
    REQUIRE_FALSE(object.support_layers().empty());
    const size_t collision_layer = raised ? 7 : 3;
    const SupportLayer *level = object.get_support_layer_at_printz(object.layers()[collision_layer]->print_z, EPSILON);
    REQUIRE(level != nullptr);
    for (const ExPolygon &fin_area : level->support_islands)
        CHECK_FALSE(fin_area.contains(center));
}

TEST_CASE("An unverified scheduled course omits fins with one warning instead of aborting slicing", "[SupportFin][Regression]")
{
    FinTestPrint print;
    Model model;
    prepare(print, model, fin_config(true));
    print.process();
    PrintObject &object = *print.get_object(size_t(0));
    REQUIRE_FALSE(object.support_layers().empty());
    ExtrusionPath course(erSolidInfill, 0.08, 0.45f, 0.2f);
    course.polyline = Polyline3(Polyline(Point(0, 0), Point::new_scale(2., 0.)));
    course.nonplanar_schedule_owned = true;
    ExtrusionEntityCollection island;
    island.append(std::move(course));
    object.layers().back()->regions().front()->fills.append(std::move(island));
    print.invalidate_step(psWipeTower);
    REQUIRE_NOTHROW(print.process());
    CHECK(object.support_layers().empty());
    const auto warnings = print.step_state_with_warnings(psWipeTower).warnings;
    CHECK(std::count_if(warnings.begin(), warnings.end(), [](const auto &w) {
        return w.current && w.message.find("separately scheduled path") != std::string::npos;
    }) == 1);
}

TEST_CASE("Stabilizing fins retain ordinary support generation when enabled independently", "[SupportFin]")
{
    const std::string type = GENERATE("normal(auto)", "tree(auto)");
    auto config = fin_config(true);
    config.set_deserialize_strict({{"enable_support", "1"}, {"support_type", type}, {"flush_into_support", "1"},
                                  {"support_style", type == "tree(auto)" ? "organic" : "snug"}});
    TriangleMesh mesh = make_cube(10., 10., 6.);
    TriangleMesh roof = make_cube(18., 10., 1.);
    roof.translate(Vec3f(-4., 0., 6.));
    mesh.merge(roof);
    FinTestPrint print;
    Model model;
    prepare(print, model, config, mesh);
    print.process();
    const double combined = support_volume(*print.objects().front());
    REQUIRE(combined > 0.);
    std::vector<ExPolygons> original_islands;
    for (const SupportLayer *layer : print.objects().front()->support_layers())
        original_islands.push_back(layer->support_islands);
    print.invalidate_step(psWipeTower);
    print.process();
    REQUIRE(print.objects().front()->support_layers().size() == original_islands.size());
    for (size_t i = 0; i < original_islands.size(); ++i) {
        const auto &regenerated = print.objects().front()->support_layers()[i]->support_islands;
        CHECK(diff_ex(original_islands[i], regenerated).empty());
        CHECK(diff_ex(regenerated, original_islands[i]).empty());
    }
    config.set_deserialize_strict("support_stabilizing_fins", "0");
    print.apply(model, config);
    print.process();
    const double ordinary = support_volume(*print.objects().front());
    REQUIRE(ordinary > 0.);
    CHECK(combined > ordinary);
    CHECK_FALSE(Test::gcode(print).empty());
}

TEST_CASE("Fins that follow the support base never request the interface tool", "[SupportFin][Materials]")
{
    auto config = fin_config(true, 2);
    const int base = GENERATE(0, 1, 2);
    const int interface = base == 2 ? 1 : 2;
    CAPTURE(base, interface);
    config.set_deserialize_strict({
        {"filament_type", "ASA;HIPS"}, {"gcode_flavor", "marlin"}, {"change_filament_gcode", "T[next_extruder]"},
        {"single_extruder_multi_material", "0"}, {"nozzle_diameter", "0.4,0.4"}, {"filament_map", "1,2"},
        {"support_fin_filament", "0"}, {"support_filament", std::to_string(base)}, {"support_interface_filament", std::to_string(interface)},
        {"support_interface_not_for_body", "1"}, {"support_interface_top_layers", "3"}
    });
    Test::size_flush_to_nozzles(config);
    Print print;
    Model model;
    prepare(print, model, config);
    print.process();
    const std::string output = Test::gcode(print);
    const auto &tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
    const std::string base_role = ExtrusionEntity::role_to_string(erSupportMaterial);
    const std::string interface_role = ExtrusionEntity::role_to_string(erSupportMaterialInterface);
    GCodeReader reader;
    reader.apply_config(config);
    int active = 0;
    std::string role;
    std::set<int> base_tools, interface_tools;
    const unsigned expected = std::max(1, base) - 1;
    CHECK(print.support_material_extruders() == std::vector<unsigned>{expected});
    CHECK(print.objects().front()->printing_extruders() ==
          (base == 2 ? std::vector<unsigned>{0, 1} : std::vector<unsigned>{0}));
    reader.parse_buffer(output, [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("T0")) active = 0;
        if (line.cmd_is("T1")) active = 1;
        if (line.comment().rfind(tag, 0) == 0) role = line.comment().substr(tag.size());
        if (line.extruding(state) && line.dist_XY(state) > 0.) {
            if (role == base_role) base_tools.insert(active);
            if (role == interface_role) interface_tools.insert(active);
        }
    });
    CHECK(base_tools == std::set<int>{std::max(1, base) - 1});
    CHECK(interface_tools.empty());
}

TEST_CASE("One filament prints the entire fin independently of ordinary support", "[SupportFin][Materials][ProjectFilamentBindings]")
{
    const int slot = GENERATE(-1, 0, 1, 2, 3);
    const bool project_override = slot == -1 && GENERATE(false, true);
    const int expected = project_override ? 3 : std::max(1, slot);
    CAPTURE(slot, project_override);
    auto config = fin_config(true, 3);
    config.set_deserialize_strict({
        {"enable_support", "1"}, {"support_type", "normal(auto)"}, {"support_style", "snug"},
        {"filament_type", "ASA;HIPS;ASA"}, {"gcode_flavor", "marlin"}, {"change_filament_gcode", "T[next_extruder]"},
        {"single_extruder_multi_material", "0"}, {"nozzle_diameter", "0.4,0.4,0.4"}, {"filament_map", "1,2,3"},
        {"support_filament", "1"}, {"support_interface_filament", "2"}, {"support_fin_filament", std::to_string(slot)},
        {"support_interface_top_layers", "2"}, {"support_fin_base_width", "1.2"}, {"gcode_comments", "1"}
    });
    if (project_override)
        config.set_key_value("project_filament_bindings", new ConfigOptionInts{0, 0, 0, 0, 0, 0, 0, 0, 3});
    Test::size_flush_to_nozzles(config);
    TriangleMesh mesh = make_cube(10., 10., 6.);
    TriangleMesh roof = make_cube(18., 10., 1.);
    roof.translate(Vec3f(-4., 0., 6.));
    mesh.merge(roof);
    Print print;
    Model model;
    prepare(print, model, config, mesh);
    print.process();
    const auto &object = *print.objects().front();
    REQUIRE(object.selected_fin_filament() == (slot == 0 ? 0 : expected));
    const auto &tag = GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Role, false);
    const std::string base_role = ExtrusionEntity::role_to_string(erSupportMaterial);
    const std::string interface_role = ExtrusionEntity::role_to_string(erSupportMaterialInterface);
    GCodeReader reader;
    reader.apply_config(config);
    bool fin = false;
    int tool = 0;
    std::string role;
    double emitted = 0.;
    std::set<int> body, caps, base, interface;
    reader.parse_buffer(Test::gcode(print), [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.cmd_is("T0")) tool = 0;
        if (line.cmd_is("T1")) tool = 1;
        if (line.cmd_is("T2")) tool = 2;
        if (line.comment() == "STABILIZING_FIN_BEGIN") fin = true;
        if (line.comment() == "STABILIZING_FIN_END") fin = false;
        if (line.comment().rfind(tag, 0) == 0) role = line.comment().substr(tag.size());
        if (!line.extruding(state) || line.dist_XY(state) <= 0.) return;
        if (role == base_role) (fin ? body : base).insert(tool);
        if (role == interface_role) (fin ? caps : interface).insert(tool);
        if (fin || role == base_role || role == interface_role)
            emitted += line.dist_E(state) * 0.25 * PI * 1.75 * 1.75;
    });
    CHECK_FALSE(fin);
    CHECK(body == std::set<int>{expected - 1});
    CHECK(caps.empty());
    CHECK(base == std::set<int>{0});
    CHECK(interface == std::set<int>{1});
    CHECK_THAT(emitted, Catch::Matchers::WithinAbs(support_volume(object), 0.1));
}

TEST_CASE("Fin contact width is checked against the fin nozzle and not the interface nozzle", "[SupportFin][Materials]")
{
    auto config = fin_config(true, 2);
    config.set_deserialize_strict({{"single_extruder_multi_material", "0"}, {"nozzle_diameter", "0.4,0.6"},
        {"filament_map", "1,2"}, {"support_fin_filament", "0"}, {"support_interface_filament", "2"}, {"support_fin_thickness", "0.8"}});
    Print print;
    Model model;
    const bool remap = GENERATE(false, true);
    if (remap) {
        // The fin now uses filament 1 on the larger tool of a non-Bambu
        // printer. Treating filament 1 as tool 1 would accept a narrow tab.
        ReportedCapabilities reported;
        reported.takes_filament_mapping = true;
        print.set_reported_capabilities(reported);
        config.set_deserialize_strict({{"filament_map_mode", "Manual"}, {"filament_map", "2,1"}});
    }
    Test::size_flush_to_nozzles(config);
    prepare(print, model, config);
    REQUIRE(print.filament_map_assigns_tools() == remap);
    if (remap) {
        CHECK_THROWS_AS(print.process(), SlicingError);
        config.set_deserialize_strict("support_fin_tab_width", "0.65");
        print.apply(model, config);
    }
    REQUIRE_NOTHROW(print.process());
    CHECK(support_volume(*print.objects().front()) > 0.);
}

TEST_CASE("Only a different fin material reserves a tool change below unpainted roofs", "[SupportFin][Materials][NonplanarShell]")
{
    auto config = fin_config(false, 2);
    config.set_deserialize_strict({{"support_fin_filament", "2"}, {"support_interface_top_layers", "0"},
        {"nonplanar_layers", "1"}, {"change_filament_gcode", "G27\nT[next_extruder]"}});
    TriangleMesh tower = make_cube(4., 8., 20.);
    TriangleMesh roof = make_cube(20., 8., 1.);
    roof.translate(Vec3f(0., 0., 6.));
    tower.merge(roof);
    Print print;
    Model model;
    prepare(print, model, config, tower);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector paint(volume.mesh()), half(volume.mesh());
    const auto &mesh = volume.mesh().its;
    const double underside = volume.mesh().bounding_box().min.z() + 6.;
    bool first = true;
    for (size_t i = 0; i < mesh.indices.size(); ++i)
        if (its_face_normal(mesh, i).z() < -.99f && std::abs(mesh.vertices[mesh.indices[i][0]].z() - underside) < 1.e-5) {
            paint.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            if (first) half.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            first = false;
        }
    REQUIRE(volume.supported_facets.set(paint));
    config.set_deserialize_strict({{"support_fin_filament", "0"}, {"support_interface_filament", "2"}});
    print.apply(model, config);
    CHECK_THAT(print.nonplanar_support_tool_floor(), Catch::Matchers::WithinAbs(0., 1e-6));
    config.set_deserialize_strict("support_fin_filament", "2");
    print.apply(model, config);
    CHECK(print.nonplanar_support_tool_floor() > 6.);
    CHECK(print.nonplanar_support_tool_floor() < 7.);
    // The same paint Z does not imply the same fin spine or contact sites.
    print.get_object(size_t(0))->slice();
    REQUIRE(print.is_step_done(posSlice));
    const double bound = print.nonplanar_support_tool_floor();
    REQUIRE(volume.supported_facets.set(half));
    print.apply(model, config);
    CHECK_THAT(print.nonplanar_support_tool_floor(), Catch::Matchers::WithinAbs(bound, 1e-6));
    CHECK_FALSE(print.is_step_done(posSlice));
    volume.supported_facets.reset();
    print.apply(model, config);
    CHECK_THAT(print.nonplanar_support_tool_floor(), Catch::Matchers::WithinAbs(0., 1e-6));
}

TEST_CASE("A painted fin preflight estimates the return course without placing support", "[SupportFin][NonplanarShell]")
{
    const bool contact = GENERATE(false, true);
    auto config = fin_config(false, 2);
    config.set_deserialize_strict({{"support_interface_filament", "2"}, {"support_fin_bridge_gap", contact ? "0" : "0.2"},
                                   {"support_fin_spacing", "5"}});
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, 0., false);
    PrintObject &object = *print.get_object(size_t(0));
    object.slice();
    REQUIRE(object.support_layers().empty());
    // The test roof begins at 6 mm. A zero-gap tip may reach it and
    // projects the next 0.2 mm model layer. Do not project across a gap.
    const double projected = projected_fin_return_z(object);
    CHECK_THAT(projected, Catch::Matchers::WithinAbs(contact ? 6.2 : 0., 1.e-5));
    CHECK(object.support_layers().empty());
    print.process();
    REQUIRE_FALSE(object.support_layers().empty());
    if (contact)
        CHECK_THAT(object.support_layers().back()->print_z, Catch::Matchers::WithinAbs(projected - 0.2, 1.e-5));
}

TEST_CASE("Fin projection rejects a return or a second tool on or after the first curved host", "[SupportFin][NonplanarShell]")
{
    ToolOrdering order;
    auto &layers = order.layer_tools();
    const double host = 6.4;
    CHECK_FALSE(nonplanar_services_end_before(order, host));
    layers.emplace_back(6.);
    layers.back().extruders = {0, 2};
    layers.emplace_back(6.2);
    layers.back().extruders = {0};
    CHECK_FALSE(nonplanar_services_end_before(order, host));
    layers.emplace_back(host);
    layers.back().extruders = {0};
    CHECK(nonplanar_services_end_before(order, host));
    layers.back().print_z = host + 0.2;
    CHECK_FALSE(nonplanar_services_end_before(order, host));
    layers.back().print_z = host;
    CHECK(nonplanar_services_end_before(order, host - EPSILON));
    layers[1].extruders.clear();
    CHECK_FALSE(nonplanar_services_end_before(order, host));
    layers[1].extruders = {0};
    layers.back().extruders = {0, 2, 0};
    CHECK_FALSE(nonplanar_services_end_before(order, host));
    layers.back().extruders = {0};
    layers.emplace_back(6.6);
    layers.back().extruders = {2};
    CHECK_FALSE(nonplanar_services_end_before(order, host));
}

TEST_CASE("Stabilizing fins respect separate bed rectangles and raised keepouts", "[SupportFin]")
{
    const bool raised = GENERATE(false, true);
    CAPTURE(raised);
    auto config = fin_config(true);
    if (raised)
        config.set_deserialize_strict("bed_exclude_volumes", "1..3;40x40,80x40,80x80,40x80");
    else
        config.set_deserialize_strict("bed_exclude_area",
            "40x40,60x40,60x80,40x80,60x40,80x40,80x80,60x80");
    Print print;
    Model model;
    prepare(print, model, config);
    print.process();
    CHECK(print.objects().front()->support_layers().empty());
}

TEST_CASE("A painted fin clears a diagonal neighbour's empty corner but not its material", "[SupportFin][Paint][Regression]")
{
    const bool crosses = GENERATE(false, true);
    auto config = fin_config(false);
    config.set_deserialize_strict({{"support_fin_bridge_gap", "0"}, {"support_fin_spacing", "5"},
                                   {"make_overhang_printable", "0"}, {"fuzzy_skin", "none"}});
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, 0., false);
    // The painted underside runs along Y=60 below a roof at Z=6. A short
    // diagonal neighbour overlaps its bounding box at either placement.
    auto *other = model.add_object();
    other->add_volume(make_cube(44., 1., 1.));
    auto *instance = other->add_instance();
    instance->set_rotation(Vec3d(0., 0., .25 * PI));
    const auto box = other->instance_bounding_box(0);
    instance->set_offset(Vec3d(70. - box.center().x(), (crosses ? 70. : 50.) - box.center().y(), -box.min.z()));
    other->invalidate_bounding_box();
    print.apply(model, config);
    print.process();
    REQUIRE(print.objects().size() == 2);
    const PrintObject &owner = *print.objects().front();
    const PrintObject &neighbour = *print.objects().back();
    BoundingBox bounds = neighbour.bounding_box();
    bounds.translate(neighbour.instances().front().shift);
    REQUIRE(bounds.contains(Point::new_scale(60., 60.)));
    CHECK(owner.support_layers().empty() == crosses);
}

TEST_CASE("A painted fin checks its neighbour's compensated footprint", "[SupportFin][Paint][Regression]")
{
    const bool expands = GENERATE(false, true);
    auto config = fin_config(false);
    config.set_deserialize_strict({{"support_fin_bridge_gap", "0"}, {"support_fin_spacing", "5"},
                                   {"make_overhang_printable", "0"}, {"fuzzy_skin", "none"},
                                   {"filament_shrink", expands ? "90%" : "100%"}});
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, 0., false);
    // The near end of the strip is at Y=62 before compensation and
    // Y=59.22 after expansion, across the painted fin at Y=60.
    auto *other = model.add_object();
    TriangleMesh strip = make_cube(1., 50., 1.);
    strip.translate(Vec3f(-.5f, -25.f, 0.f));
    other->add_volume(strip);
    other->add_instance()->set_offset(Vec3d(60., 87., 0.));
    print.apply(model, config);
    print.process();
    REQUIRE(print.objects().size() == 2);
    CHECK(print.objects().front()->support_layers().empty() == expands);
}

TEST_CASE("Unplaceable stabilizing fins report a warning instead of leaving the bed", "[SupportFin]")
{
    auto config = fin_config(true);
    config.set_deserialize_strict("printable_area", "50x50,70x50,70x70,50x70");
    Print print;
    Model model;
    prepare(print, model, config);
    print.process();
    CAPTURE(print.get_plate_origin(), print.config().printable_area.serialize(), print.objects().front()->instances().front().shift);
    CHECK(print.objects().front()->support_layers().empty());
    const auto warnings = print.step_state_with_warnings(psWipeTower).warnings;
    bool notified = false;
    for (const auto &warning : warnings)
        notified |= warning.current && warning.message.find("No stabilizing fins") != std::string::npos;
    CHECK(notified);
}

TEST_CASE("Painted stabilizing fins use only the painted side and height bands", "[SupportFin][Paint]")
{
    const bool transformed = GENERATE(false, true);
    const bool variable_z = GENERATE(false, true);
    CAPTURE(transformed);
    TriangleMesh mesh = make_cube(10., 10., 2.);
    TriangleMesh upper = make_cube(10., 10., 4.);
    upper.translate(Vec3f(0., 0., 2.));
    mesh.merge(upper);
    Print print;
    Model model;
    auto config = fin_config(true);
    config.set_deserialize_strict("support_fin_spacing", "5");
    if (variable_z) {
        config.set_deserialize_strict("wall_loops", "3");
        config.set_deserialize_strict("perimeter_layering", "brick");
        config.set_deserialize_strict("top_surface_z_mode", "z_contouring");
    }
    prepare(print, model, config, mesh);
    auto &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    size_t painted = 0;
    const float painted_bottom = float(volume.mesh().bounding_box().min.z()) + 2.f;
    for (size_t i = 0; i < volume.mesh().its.indices.size(); ++i) {
        const auto &face = volume.mesh().its.indices[i];
        if (its_face_normal(volume.mesh().its, i).x() < -.9f &&
            std::all_of(face.data(), face.data() + 3, [&](int v) { return volume.mesh().its.vertices[v].z() >= painted_bottom; })) {
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            ++painted;
        }
    }
    REQUIRE(painted == 2);
    if (transformed) {
        volume.set_offset(volume.get_offset() + Vec3d(3., 1., 0.));
        model.objects.front()->instances.front()->set_rotation(Vec3d(0., 0., 0.5));
    }
    print.apply(model, config);
    print.process();
    const double automatic_volume = support_volume(*print.objects().front());
    volume.supported_facets.set(selector);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    REQUIRE_FALSE(object.support_layers().empty());
    size_t grounded_paths = 0;
    for_each_extrusion_path(object.support_layers().front()->support_fills,
        [&](const ExtrusionPath &) { ++grounded_paths; });
    CHECK(grounded_paths == 1);
    const Transform3d transform = object.trafo_sliced() * volume.get_matrix();
    const Vec2d outward = (transform.linear() * Vec3d(-1., 0., 0.)).head<2>().normalized();
    const auto local_bounds = volume.mesh().bounding_box();
    const Vec2d surface = (transform * Vec3d(local_bounds.min.x(), local_bounds.center().y(), local_bounds.center().z())).head<2>();
    size_t contacts = 0;
    for (const SupportLayer *layer : object.support_layers()) {
        const Layer *model_layer = object.layers()[layer->id()];
        const ExPolygons touching = intersection_ex(layer->support_islands, model_layer->lslices);
        if (!touching.empty()) {
            ++contacts;
            CHECK(layer->print_z >= 2.2 - EPSILON);
        }
        for (const ExPolygon &polygon : layer->support_islands)
            for (const Point &point : polygon.contour.points)
                CHECK((unscale(point) - surface).dot(outward) >= -.051);
    }
    CHECK(contacts == 2);
    const double painted_volume = support_volume(object);
    REQUIRE(painted_volume > 0.);
    CHECK_FALSE(Test::gcode(print).empty());

    config.set_deserialize_strict("support_stabilizing_fins", "0");
    print.apply(model, config);
    print.process();
    CHECK_FALSE(print.objects().front()->has_support());
    CHECK(print.objects().front()->has_support_material());
    CHECK_THAT(support_volume(*print.objects().front()), Catch::Matchers::WithinAbs(painted_volume, 1e-8));
    selector.reset();
    volume.supported_facets.set(selector);
    print.apply(model, config);
    print.process();
    CHECK(print.objects().front()->support_layers().empty());
    config.set_deserialize_strict("support_stabilizing_fins", "1");
    print.apply(model, config);
    print.process();
    CHECK_THAT(support_volume(*print.objects().front()), Catch::Matchers::WithinAbs(automatic_volume, 1e-8));
}

TEST_CASE("A stray sub-nozzle facet does not turn a successful fin into a partial failure", "[SupportFin][Paint][Regression]")
{
    const bool paint_wall = GENERATE(false, true);
    const bool speck = paint_wall ? GENERATE(false, true) : true;
    CAPTURE(paint_wall, speck);
    TriangleMesh mesh = make_cube(10., 10., 6.);
    const double side = speck ? 0.03 : 2.;
    TriangleMesh boss = make_cube(side, side, 0.2);
    boss.translate(Vec3f(4.f, 4.f, 6.f));
    mesh.merge(boss);
    Print print;
    Model model;
    auto config = fin_config(false);
    prepare(print, model, config, mesh);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    const auto &its = volume.mesh().its;
    const auto bounds = volume.mesh().bounding_box();
    bool painted_top = false;
    for (size_t i = 0; i < its.indices.size(); ++i) {
        const Vec3f normal = its_face_normal(its, i);
        const auto &p = its.vertices[its.indices[i][0]];
        if (paint_wall && normal.x() < -.9f && p.x() < bounds.min.x() + EPSILON)
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
        // Only one top triangle, disconnected from the printable wall mark.
        if (!painted_top && normal.z() > .9f && p.z() > bounds.max.z() - EPSILON) {
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            painted_top = true;
        }
    }
    REQUIRE(painted_top);
    REQUIRE(volume.supported_facets.set(selector));
    print.apply(model, config);
    print.process();
    CHECK((support_volume(*print.objects().front()) > 0.) == paint_wall);
    const auto warnings = print.step_state_with_warnings(psWipeTower).warnings;
    const auto notified = [&](const char *text) {
        return std::any_of(warnings.begin(), warnings.end(), [&](const auto &w) {
            return w.current && w.message.find(text) != std::string::npos;
        });
    };
    CHECK(notified("No stabilizing fins") == !paint_wall);
    CHECK(notified("Some painted fins") == (paint_wall && !speck));
}

TEST_CASE("Painted fin tabs cannot bridge unpainted gaps between narrow patches", "[SupportFin][Paint]")
{
    TriangleMesh mesh = make_cube(10., .2, 6.);
    TriangleMesh gap = make_cube(10., .05, 6.);
    gap.translate(Vec3f(0., .2f, 0.));
    mesh.merge(gap);
    TriangleMesh second = make_cube(10., .2, 6.);
    second.translate(Vec3f(0., .25f, 0.));
    mesh.merge(second);
    Print print;
    Model model;
    const auto config = fin_config(true);
    prepare(print, model, config, mesh);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    const float first_gap = float(volume.mesh().bounding_box().min.y()) + .2f;
    size_t painted = 0;
    for (size_t i = 0; i < volume.mesh().its.indices.size(); ++i) {
        const auto &face = volume.mesh().its.indices[i];
        const float y = (volume.mesh().its.vertices[face[0]].y() + volume.mesh().its.vertices[face[1]].y() +
                         volume.mesh().its.vertices[face[2]].y()) / 3.f;
        if (its_face_normal(volume.mesh().its, i).x() < -.9f && (y < first_gap || y > first_gap + .05f)) {
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            ++painted;
        }
    }
    REQUIRE(painted == 4);
    volume.supported_facets.set(selector);
    print.apply(model, config);
    print.process();
    CHECK(print.objects().front()->support_layers().empty());
    const auto warnings = print.step_state_with_warnings(psWipeTower).warnings;
    CHECK(std::any_of(warnings.begin(), warnings.end(), [](const auto &warning) {
        return warning.current && warning.message.find("No stabilizing fins") != std::string::npos;
    }));
}

TEST_CASE("A painted fin follows a sloped wall without a fixed reach setting", "[SupportFin][Paint]")
{
    const double slope = GENERATE(.25, -.25);
    CAPTURE(slope);
    TriangleMesh mesh = make_cube(10., 10., 6.);
    Transform3d shear = Transform3d::Identity();
    shear.linear()(0, 2) = slope;
    mesh.transform(shear);
    Print print;
    Model model;
    auto config = fin_config(false);
    config.set_deserialize_strict("wall_loops", "3");
    config.set_deserialize_strict("perimeter_layering", "brick");
    config.set_deserialize_strict("top_surface_z_mode", "z_contouring");
    prepare(print, model, config, mesh);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    for (size_t i = 0; i < volume.mesh().its.indices.size(); ++i)
        if (its_face_normal(volume.mesh().its, i).x() < -.25f)
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
    REQUIRE(volume.supported_facets.set(selector));
    print.apply(model, config);
    print.process();
    const auto &layers = print.objects().front()->support_layers();
    REQUIRE(layers.size() > 10);
    CHECK_THAT(layers.front()->print_z, Catch::Matchers::WithinAbs(.2, 1e-6));
    // The outer edge stays anchored; the end nearer the model moves in X.
    const auto first = get_extents(layers[1]->support_islands);
    const auto higher = get_extents(layers[2]->support_islands);
    CHECK_THAT(unscale<double>(higher.min.x() - first.min.x()), Catch::Matchers::WithinAbs(0., 1e-6));
    CHECK_THAT(unscale<double>(higher.max.x() - first.max.x()), Catch::Matchers::WithinAbs(.2 * slope, .01));
    const double before = support_volume(*print.objects().front());
    config.set_deserialize_strict("support_fin_length", "12");
    print.apply(model, config);
    print.process();
    CHECK_THAT(support_volume(*print.objects().front()), Catch::Matchers::WithinAbs(before, 1e-8));
}

TEST_CASE("Fin width above two nozzle diameters produces two printable body lines", "[SupportFin]")
{
    Print print;
    Model model;
    auto config = fin_config(true);
    config.set_deserialize_strict("support_fin_thickness", "0.85");
    prepare(print, model, config);
    print.process();
    const auto &layers = print.objects().front()->support_layers();
    REQUIRE_FALSE(layers.empty());
    const auto &fins = layers.front()->support_fills.entities;
    REQUIRE_FALSE(fins.empty());
    for (const auto *fin : fins) {
        const auto &paths = static_cast<const ExtrusionEntityCollection &>(*fin).entities;
        REQUIRE(paths.size() == 2);
        for (const auto *path : paths)
            CHECK(static_cast<const ExtrusionPath &>(*path).width >= .4f);
    }
}

TEST_CASE("An underside fin clips only the lowered beads within reach of its wall", "[SupportFin][Regression]")
{
    FinTestPrint print;
    Model model;
    auto config = fin_config(false);
    config.set_deserialize_strict("support_fin_spacing", "5");
    prepare_underside_fin(print, model, config, 0.);
    PrintObject &object = *print.get_object(size_t(0));
    REQUIRE_FALSE(object.support_layers().empty());
    const Point center = get_extents(object.support_layers().front()->support_islands).center();
    const Point distant = center + Point::new_scale(4., 0.);
    // The first bead still overlaps at 0.5 mm (combined radii: 0.525 mm).
    // The second is inside the full tip envelope, but clear of this rail.
    const double offset = GENERATE(0., 0.5);
    const Point near_bead = center + Point::new_scale(0., offset);
    const Point far_bead = distant + Point::new_scale(0., 0.85);
    ExtrusionEntityCollection island;
    for (const Point &p : {near_bead, far_bead}) {
        ExtrusionPath road(erInternalInfill, 0.08, 0.45f, 0.2f);
        const Point half = Point::new_scale(0.18, 0.);
        road.polyline = Polyline3(Polyline(p - half, p + half));
        road.z_contoured = true;
        for (Point3 &v : road.polyline.points) v.z() = scaled<coord_t>(-0.4);
        island.append(std::move(road));
    }
    object.layers().at(10)->regions().front()->fills.append(std::move(island));
    print.invalidate_step(psWipeTower);
    print.process();
    const SupportLayer *level = object.get_support_layer_at_printz(object.layers()[8]->print_z, EPSILON);
    REQUIRE(level != nullptr);
    const auto covers = [](const SupportLayer &layer, const Point &p) {
        return std::any_of(layer.support_islands.begin(), layer.support_islands.end(),
            [&](const ExPolygon &area) { return area.contains(p); });
    };
    REQUIRE(covers(*object.support_layers().front(), center));
    CHECK_FALSE(covers(*level, center));
    CHECK(covers(*level, distant));
}

TEST_CASE("Fin contact height sets the narrow stack independently of the roof gap", "[SupportFin][FinDimensions]")
{
    const double height = GENERATE(.4, .8, 1.1);
    const double gap = GENERATE(0., .2);
    CAPTURE(height, gap);
    auto config = fin_config(false);
    config.set_deserialize_strict("support_fin_spacing", "5");
    config.set_deserialize_strict("support_fin_bridge_gap", std::to_string(gap));
    config.set_deserialize_strict("support_fin_bridge_height", std::to_string(height));
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, 0.);
    const auto &layers = print.objects().front()->support_layers();
    REQUIRE_FALSE(layers.empty());
    const double pitch = config.opt_float("layer_height");
    const double cap_z = 6. - gap;
    const double shoulder = cap_z - pitch * std::ceil((height - EPSILON) / pitch);
    CHECK_THAT(layers.back()->print_z, Catch::Matchers::WithinAbs(cap_z, EPSILON));
    size_t tips = 0;
    for (const SupportLayer *layer : layers) {
        size_t beads = 0;
        for_each_extrusion_path(layer->support_fills, [&](const ExtrusionPath &p) {
            ++beads;
            // At the shoulder, a full-width rail gives way to spaced,
            // narrower lengthwise necks, not crossbars.
            const bool neck = layer->print_z > shoulder + EPSILON;
            CHECK_THAT(p.width, Catch::Matchers::WithinAbs(neck ? .45 : .6, EPSILON));
            CHECK((unscale<double>(p.length()) <= 3.) == neck);
            CHECK(std::abs(p.last_point().y() - p.first_point().y()) <= SCALED_EPSILON);
            CHECK(p.role() == erSupportMaterial);
        });
        if (layer->print_z <= shoulder + EPSILON) continue;
        if (tips == 0) tips = beads;
        CHECK(beads == tips);
    }
    CHECK(tips >= 3);
}

TEST_CASE("A painted contact patch spans the requested length along the fin", "[SupportFin][FinDimensions]")
{
    const double slope = GENERATE(0., .4);
    const double gap = GENERATE(0., .2);
    auto config = fin_config(false, 2);
    config.set_deserialize_strict({{"support_fin_thickness", "0.85"}, {"support_interface_filament", "2"},
                                   {"support_fin_bridge_gap", std::to_string(gap)}});
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, slope, false);
    for (double length : {0., 3., 5.}) {
        CAPTURE(slope, gap, length);
        config.set_deserialize_strict("support_fin_bridge_length", std::to_string(length));
        print.apply(model, config);
        print.process();
        const auto &object = *print.objects().front();
        std::vector<double> edges;
        std::set<double> levels;
        for (const SupportLayer *layer : object.support_layers())
            for (const auto *road : fin_roads(*layer, true)) {
                levels.insert(layer->print_z);
                // The lower-X end meets this rising roof. The rest of
                // the road continues into the fin, not along the roof.
                const double a = unscale<double>(road->first_point().x());
                const double b = unscale<double>(road->last_point().x());
                edges.push_back(std::min(a, b));
                if (slope == 0.) edges.push_back(std::max(a, b));
            }
        REQUIRE_FALSE(edges.empty());
        if (length == 0.) {
            CHECK(levels.size() == 1);
            CHECK(edges.size() == (slope == 0. ? 2 : 1));
            continue;
        }
        const auto [lo, hi] = std::minmax_element(edges.begin(), edges.end());
        const double span = *hi - *lo + config.opt_float("support_fin_tab_width");
        CAPTURE(edges, span);
        CHECK(span >= length - 1.);
        CHECK(span <= length + .5);
        if (slope > 0.)
            CHECK(levels.size() > 1);
        else {
            REQUIRE(levels.size() == 1);
            CHECK_THAT(*levels.begin(), Catch::Matchers::WithinAbs(6. - gap, EPSILON));
        }
    }
}

TEST_CASE("Long fin contact requests keep a break between neighbouring patches", "[SupportFin][FinDimensions]")
{
    auto config = fin_config(false, 2);
    config.set_deserialize_strict({{"support_fin_thickness", "0.85"}, {"support_interface_filament", "2"},
                                   {"support_fin_bridge_gap", "0"}, {"support_fin_spacing", "5"},
                                   {"support_fin_bridge_length", "15"}, {"support_fin_tab_width", "0.45"}});
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, 0.);
    std::vector<std::pair<double, double>> contacts;
    const auto &layers = print.objects().front()->support_layers();
    REQUIRE_FALSE(layers.empty());
    for (const auto *road : fin_roads(*layers.back())) {
        const double a = unscale<double>(road->first_point().x());
        const double b = unscale<double>(road->last_point().x());
        contacts.emplace_back(std::min(a, b) - 0.225, std::max(a, b) + 0.225);
    }
    REQUIRE(contacts.size() >= 3);
    std::sort(contacts.begin(), contacts.end());
    CAPTURE(contacts);
    // Five-millimetre pitch caps these nominal 15 mm tabs at 3 mm.
    for (size_t i = 0; i < contacts.size(); ++i) {
        const double width = contacts[i].second - contacts[i].first;
        CHECK(width >= 2.);
        CHECK(width <= 3. + EPSILON);
        if (i > 0) CHECK(contacts[i].first - contacts[i - 1].second >= 1.);
    }
}

TEST_CASE("Only the first fin layer expands and the original footprint can be restored", "[SupportFin][FinDimensions]")
{
    const bool painted = GENERATE(false, true);
    auto config = fin_config(!painted);
    Print print;
    Model model;
    if (painted)
        prepare_underside_fin(print, model, config, .4);
    else {
        prepare(print, model, config);
        print.process();
    }
    const auto volumes = [&]() {
        const auto &object = *print.objects().front();
        const auto &layers = object.support_layers();
        REQUIRE(layers.size() > 1);
        CHECK(intersection_ex(layers.front()->support_islands, object.layers().front()->lslices).empty());
        const double base = layers.front()->support_fills.total_volume();
        return std::make_pair(base, support_volume(object) - base);
    };
    const auto original = volumes();
    for (const double width : {2., 4., 0.}) {
        CAPTURE(painted, width);
        config.set_deserialize_strict("support_fin_base_width", std::to_string(width));
        print.apply(model, config);
        print.process();
        const auto result = volumes();
        CHECK_THAT(result.second, Catch::Matchers::WithinAbs(original.second, 1e-5));
        if (width > 0.)
            CHECK(result.first > original.first * (1. + width));
        else
            CHECK_THAT(result.first, Catch::Matchers::WithinAbs(original.first, 1e-5));
    }
}

TEST_CASE("Underside paint creates a lengthwise wall with spaced separate contact bridges", "[SupportFin][Paint]")
{
    const double bridge_gap = GENERATE(0., .2);
    const double slope = GENERATE(0., .1, .5);
    const bool tilted = slope != 0.;
    const bool brick = GENERATE(false, true);
    const bool two_rails = (tilted && bridge_gap == 0.) ? GENERATE(false, true) : false;
    CAPTURE(bridge_gap, slope, brick, two_rails);
    auto config = fin_config(false);
    config.set_deserialize_strict("gcode_comments", "1");
    config.set_deserialize_strict("support_fin_gap", two_rails ? "0.3" : "0.5");
    config.set_deserialize_strict("support_fin_thickness", two_rails ? "0.85" : "0.6");
    config.set_deserialize_strict("support_fin_bridge_gap", bridge_gap == 0. ? "0" : "0.2");
    config.set_deserialize_strict("support_fin_spacing", "5");
    if (brick) {
        config.set_deserialize_strict("wall_loops", "3");
        config.set_deserialize_strict("perimeter_layering", "brick");
        config.set_deserialize_strict("top_surface_z_mode", "z_contouring");
    }
    Print print;
    Model model;
    prepare_underside_fin(print, model, config, slope);
    const PrintObject &object = *print.objects().front();
    const auto &supports = object.support_layers();
    REQUIRE_FALSE(supports.empty());
    CHECK_THAT(supports.front()->print_z, Catch::Matchers::WithinAbs(.2, 1e-5));
    if (tilted)
        CHECK(supports.back()->print_z > 7.);
    else
        CHECK_THAT(supports.back()->print_z, Catch::Matchers::WithinAbs(6. - bridge_gap, 1e-5));
    const auto wall = fin_roads(*supports.front());
    REQUIRE(wall.size() == (two_rails ? 2u : 1u));
    CHECK(unscale<double>(wall.front()->length()) > 15.);
    std::vector<double> stations;
    const auto face = [](const ExtrusionPath &p) {
        return offset(Polylines{p.polyline.to_polyline()}, scaled<float>(0.5 * (p.width - p.height)),
                      jtRound, DefaultLineMiterLimit, etOpenRound);
    };
    size_t planned_runs = 0;
    for (const auto *support : supports) {
        CAPTURE(support->print_z);
        const auto roads = fin_roads(*support);
        REQUIRE_FALSE(roads.empty());
        planned_runs += roads.size();
        // A rising underside has one downhill edge. Extend the existing
        // rail to that edge; no separate bridge or crossbar is needed.
        if (tilted) CHECK(roads.size() <= wall.size());
        if (two_rails && roads.size() == 2) {
            const auto dx = [](const ExtrusionEntity *r) { return r->last_point().x() - r->first_point().x(); };
            CHECK((dx(roads[0]) > 0) != (dx(roads[1]) > 0));
        }
        CHECK_FALSE(support->has_top_interface_contact);
        for (const auto *road : fin_roads(*support, true)) {
            const auto a = road->first_point(), b = road->last_point();
            CHECK(std::abs(a.y() - b.y()) <= SCALED_EPSILON);
            stations.push_back(unscale<double>(std::min(a.x(), b.x())));
            if (bridge_gap > 0.) continue;
            const auto *below = object.get_support_layer_at_printz(support->print_z - support->height, EPSILON);
            const auto *above = object.get_layer_at_printz(support->print_z + 0.2, EPSILON);
            REQUIRE(below != nullptr);
            REQUIRE(above != nullptr);
            CHECK(unscale<double>(road->length()) >= 0.6 - EPSILON);
            // Check the actual terminal bead, not the long body section
            // of the same extrusion. The preceding course may itself
            // touch the preceding step of a sloping roof.
            Polygons tip, stem, roof;
            for_each_extrusion_path(*road, [&](const ExtrusionPath &p) {
                if (std::min(p.first_point().x(), p.last_point().x()) == std::min(a.x(), b.x()))
                    append(tip, face(p));
            });
            for_each_extrusion_path(below->support_fills, [&](const ExtrusionPath &p) { append(stem, face(p)); });
            double seated = 0.;
            const auto check_roof = [&](const ExtrusionPath &p) {
                if (std::abs(above->print_z - p.height - support->print_z) > EPSILON) return;
                seated += unscale<double>(total_length(intersection_pl(p.polyline.to_polyline(), tip)));
                if (!is_bridge(p.role()) && p.width > p.height) append(roof, face(p));
            };
            for (const auto *region : above->regions()) {
                for_each_extrusion_path(region->perimeters, check_roof);
                for_each_extrusion_path(region->fills, check_roof);
            }
            CHECK(area(intersection_ex(tip, union_(stem))) / sqr(scale_(1.)) > 0.024);
            if (seated < 0.1)
                CHECK(area(intersection_ex(tip, union_(roof))) / sqr(scale_(1.)) > 0.015);
        }
    }
    REQUIRE(stations.size() >= 3);
    const auto bounds = std::minmax_element(stations.begin(), stations.end());
    CHECK(*bounds.second - *bounds.first > 10.);
    for (const SupportLayer *layer : supports) {
        const auto model_layer = std::find_if(object.layers().begin(), object.layers().end(), [layer](const Layer *part) {
            return std::abs(part->print_z - layer->print_z) < EPSILON;
        });
        REQUIRE(model_layer != object.layers().end());
        CHECK(intersection_ex(layer->support_islands, (*model_layer)->lslices).empty());
    }
    if (!tilted && bridge_gap == 0.) {
        const auto state = print.step_state_with_warnings(psWipeTower);
        CHECK(std::none_of(state.warnings.begin(), state.warnings.end(), [](const auto &warning) {
            return warning.current && warning.message.find("no zero-gap contact") != std::string::npos;
        }));
    }
    // A contiguous pair of paths in memory is not enough: the writer must
    // not retract or travel when switching width at the shoulder.
    GCodeReader reader;
    reader.apply_config(config);
    bool fin = false, depositing = false;
    size_t emitted_runs = 0;
    reader.parse_buffer(Test::gcode(print), [&](GCodeReader &state, const GCodeReader::GCodeLine &line) {
        if (line.comment() == "STABILIZING_FIN_BEGIN") fin = true;
        if (line.comment() == "STABILIZING_FIN_END") fin = false;
        if (!fin || line.retracting(state) || (line.dist_XY(state) > 0. && !line.extruding(state))) {
            depositing = false;
        } else if (line.extruding(state) && line.dist_XY(state) > 0.) {
            if (!depositing) ++emitted_runs;
            depositing = true;
        }
    });
    CHECK(emitted_runs == planned_runs);
}

TEST_CASE("Separate curved fin-painted ribbons each yield one unbranched bed path", "[SupportFin][Paint]")
{
    const bool second_stroke = GENERATE(false, true);
    const bool obstructed = GENERATE(false, true);
    CAPTURE(second_stroke, obstructed);
    // A wide right-angle stroke has several medial-axis branches. The
    // printed wall must follow its bend, not end at a fork or cut the corner.
    ExPolygon bent(Polygon::new_scale({{0., 0.}, {20., 0.}, {20., 18.},
                                       {14., 18.}, {14., 6.}, {0., 6.}}));
    ExPolygons roofs{bent};
    if (second_stroke) {
        bent.translate(scale_(28.), 0);
        roofs.push_back(bent);
    }
    TriangleMesh mesh(slices_to_mesh({roofs}, 6., 1., 1.));
    mesh.merge(make_cube(3., 6., 6.));
    if (obstructed) {
        // The second post divides the first stroke's projected footing. Do
        // not print both islands or restore a single line through the post.
        TriangleMesh post = make_cube(4., 6., 6.);
        post.translate(Vec3f(7.f, 0.f, 0.f));
        mesh.merge(post);
    }
    if (second_stroke) {
        TriangleMesh leg = make_cube(3., 6., 6.);
        leg.translate(Vec3f(28.f, 0.f, 0.f));
        mesh.merge(leg);
    }
    Print print;
    Model model;
    const auto config = fin_config(false);
    prepare(print, model, config, std::move(mesh));
    auto &volume = *model.objects.front()->volumes.front();
    const auto &geometry = volume.mesh().its;
    const double cutoff = volume.mesh().bounding_box().min.z() + 5.;
    TriangleSelector selector(volume.mesh());
    for (size_t i = 0; i < geometry.indices.size(); ++i)
        if (its_face_normal(geometry, i).z() < -.99f && geometry.vertices[geometry.indices[i][0]].z() > cutoff)
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
    REQUIRE(volume.supported_facets.set(selector));
    model.objects.front()->instances.front()->set_rotation(Vec3d(0., 0., .41));
    print.apply(model, config);
    print.process();
    const auto &supports = print.objects().front()->support_layers();
    REQUIRE_FALSE(supports.empty());
    size_t count = 0;
    for_each_extrusion_path(supports.front()->support_fills, [&](const ExtrusionPath &wall) {
        ++count;
        const double chord = (wall.last_point() - wall.first_point()).cast<double>().norm();
        CHECK(unscale<double>(wall.length()) > (obstructed ? 13. : 19.));
        CHECK(unscale<double>(wall.length() - chord) > 1.);
    });
    CHECK(count == roofs.size());
    CHECK(intersection_ex(supports.front()->support_islands, print.objects().front()->layers().front()->lslices).empty());
}

TEST_CASE("Brick interior walls preserve the top gap of ordinary supports", "[SupportFin][Regression]")
{
    const std::string gap = GENERATE("0", "0.2");
    CAPTURE(gap);
    TriangleMesh mesh = make_cube(4., 8., 6.);
    TriangleMesh roof = make_cube(30., 8., 1.);
    roof.translate(Vec3f(0., 0., 6.));
    mesh.merge(roof);
    auto config = fin_config(false);
    config.set_deserialize_strict({{"enable_support", "1"}, {"support_type", "normal(auto)"},
        {"support_style", "snug"}, {"support_top_z_distance", gap}, {"wall_loops", "3"}});
    const auto highest_support = [&](const std::string &mode) {
        config.set_deserialize_strict("perimeter_layering", mode);
        Print print;
        Model model;
        prepare(print, model, config, mesh);
        print.process();
        const auto &layers = print.objects().front()->support_layers();
        REQUIRE_FALSE(layers.empty());
        return layers.back()->print_z;
    };
    const double planar = highest_support("standard");
    CHECK_THAT(highest_support("brick"), Catch::Matchers::WithinAbs(planar, 1e-5));
}

TEST_CASE("Painted fin bands choose their own phase below the automatic tab interval", "[SupportFin][Paint]")
{
    TriangleMesh mesh = make_cube(10., 10., 1.);
    TriangleMesh upper = make_cube(10., 10., 1.);
    upper.translate(Vec3f(0., 0., 1.));
    mesh.merge(upper);
    Print print;
    Model model;
    auto config = fin_config(true);
    config.set_deserialize_strict("support_fin_tab_spacing", "8");
    prepare(print, model, config, mesh);
    ModelVolume &volume = *model.objects.front()->volumes.front();
    TriangleSelector selector(volume.mesh());
    const float painted_bottom = float(volume.mesh().bounding_box().min.z()) + 1.f;
    size_t painted = 0;
    for (size_t i = 0; i < volume.mesh().its.indices.size(); ++i) {
        const auto &face = volume.mesh().its.indices[i];
        if (its_face_normal(volume.mesh().its, i).x() < -.9f &&
            std::all_of(face.data(), face.data() + 3, [&](int v) { return volume.mesh().its.vertices[v].z() >= painted_bottom; })) {
            selector.set_facet(int(i), EnforcerBlockerType::FIN_SUPPORT);
            ++painted;
        }
    }
    REQUIRE(painted == 2);
    volume.supported_facets.set(selector);
    print.apply(model, config);
    print.process();
    const PrintObject &object = *print.objects().front();
    REQUIRE_FALSE(object.support_layers().empty());
    CHECK_THAT(object.support_layers().front()->print_z, Catch::Matchers::WithinAbs(.2, 1e-6));
    size_t contacts = 0;
    for (const SupportLayer *layer : object.support_layers()) {
        if (!intersection_ex(layer->support_islands, object.layers()[layer->id()]->lslices).empty()) {
            ++contacts;
            CHECK_THAT(layer->print_z, Catch::Matchers::WithinAbs(1.2, 1e-6));
        }
    }
    CHECK(contacts == 1);
}
