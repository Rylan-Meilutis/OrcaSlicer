#include "ModelArrange.hpp"

#include <cstddef>
#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <libslic3r/Model.hpp>
#include <libslic3r/Geometry/ConvexHull.hpp>
#include <libslic3r/Print.hpp>
#include "Arrange.hpp"
#include <utility>
#include "Config.hpp"
#include <set>
#include <string>
#include "Point.hpp"
#include "PrintConfig.hpp"
#include "BoundingBox.hpp"
#include "ExPolygon.hpp"
#include "Geometry.hpp"
#include "Polygon.hpp"
#include "TriangleMesh.hpp"
#include "libslic3r.h"
#include <Eigen/Geometry>

namespace Slic3r {

arrangement::ArrangePolygons get_arrange_polys(const Model &model, ModelInstancePtrs &instances)
{
    size_t count = 0;
    for (auto obj : model.objects) count += obj->instances.size();

    ArrangePolygons input;
    input.reserve(count);
    instances.clear(); instances.reserve(count);
    ArrangePolygon ap;
    for (ModelObject *mo : model.objects)
        for (ModelInstance *minst : mo->instances) {
            minst->get_arrange_polygon(&ap);
            // ModelInstance::get_arrange_polygon leaves bed_idx at its UNARRANGED
            // default; seed it to bed 0 (as get_instance_arrange_poly does) so the
            // nester treats the item as placeable instead of returning it unplaced.
            ap.bed_idx = 0;
            input.emplace_back(ap);
            instances.emplace_back(minst);
        }

    return input;
}

bool apply_arrange_polys(ArrangePolygons &input, ModelInstancePtrs &instances, VirtualBedFn vfn)
{
    bool ret = true;

    for(size_t i = 0; i < input.size(); ++i) {
        if (input[i].bed_idx != 0) { ret = false; if (vfn) vfn(input[i]); }
        if (input[i].bed_idx >= 0)
            instances[i]->apply_arrange_result(input[i].translation.cast<double>(),
                                               input[i].rotation);
    }

    return ret;
}

Slic3r::arrangement::ArrangePolygon get_arrange_poly(const Model &model)
{
    ArrangePolygon ap;
    Points &apts = ap.poly.contour.points;
    for (const ModelObject *mo : model.objects)
        for (const ModelInstance *minst : mo->instances) {
            ArrangePolygon obj_ap;
            minst->get_arrange_polygon(&obj_ap);
            ap.poly.contour.rotate(obj_ap.rotation);
            ap.poly.contour.translate(obj_ap.translation.x(), obj_ap.translation.y());
            const Points &pts = obj_ap.poly.contour.points;
            std::copy(pts.begin(), pts.end(), std::back_inserter(apts));
        }

    apts = std::move(Geometry::convex_hull(apts).points);
    return ap;
}

void duplicate(Model &model, Slic3r::arrangement::ArrangePolygons &copies, VirtualBedFn vfn)
{
    for (ModelObject *o : model.objects) {
        // make a copy of the pointers in order to avoid recursion when appending their copies
        ModelInstancePtrs instances = o->instances;
        o->instances.clear();
        for (const ModelInstance *i : instances) {
            for (arrangement::ArrangePolygon &ap : copies) {
                if (ap.bed_idx != 0) vfn(ap);
                ModelInstance *instance = o->add_instance(*i);
                Vec2d pos = unscale(ap.translation);
                instance->set_offset(instance->get_offset() + to_3d(pos, 0.));
            }
        }
        o->invalidate_bounding_box();
    }
}

void duplicate_objects(Model &model, size_t copies_num)
{
    for (ModelObject *o : model.objects) {
        // make a copy of the pointers in order to avoid recursion when appending their copies
        ModelInstancePtrs instances = o->instances;
        for (const ModelInstance *i : instances)
            for (size_t k = 2; k <= copies_num; ++ k)
                o->add_instance(*i);
    }
}

// Set up arrange polygon for a ModelInstance and Wipe tower
template<class T>
arrangement::ArrangePolygon get_arrange_poly(T obj, const Slic3r::DynamicPrintConfig& config)
{
    ArrangePolygon ap = obj.get_arrange_polygon(config);
    //BBS: always set bed_idx to 0 to use original transforms with no bed_idx
    //if this object is not arranged, it can keep the original transforms
    //ap.bed_idx        = ap.translation.x() / bed_stride_x(plater);
    ap.bed_idx = 0;
    ap.setter = [obj](const ArrangePolygon& p) {
        if (p.is_arranged()) {
            Vec2d t = p.translation.cast<double>();
            //BBS: change to sudoku-style computation, do it in partplate list
            //t.x() += p.bed_idx * bed_stride(plater);
            //t.x() += col * bed_stride_x(plater);
            //t.y() -= row * bed_stride_y(plater);
            T{ obj }.apply_arrange_result(t, p.rotation, p.itemid);
        }
    };

    return ap;
}

template<>
arrangement::ArrangePolygon get_arrange_poly(ModelInstance* inst, const Slic3r::DynamicPrintConfig& config)
{
    return get_arrange_poly(PtrWrapper{ inst },config);
}

// Arrangement needs only a height window, not a second slice. Sample the
// transformed upward faces; e.g. a level lid has no stairs to finish and a
// short neighbour cannot get in the way of a high roof.
static void estimate_curved_roofs(ArrangePolygon &item, const ModelInstance &instance, const DynamicPrintConfig &config)
{
    if (const auto *belt = config.option<ConfigOptionBool>("belt_printer"); belt && belt->value) return;
    const auto *object = instance.get_object();
    Points roof;
    const auto setting = [&](const ModelVolume &volume, const char *key) {
        if (const auto *value = volume.config.option(key)) return value;
        if (const auto *value = object->config.option(key)) return value;
        return config.option(key);
    };
    for (const ModelVolume *volume : object->volumes) {
        if (!volume->is_model_part()) continue;
        const auto *enabled = setting(*volume, "nonplanar_layers");
        if (!enabled || !enabled->getBool()) continue;
        const auto *depth = setting(*volume, "nonplanar_max_height");
        if (!depth || !(depth->getFloat() > 0.)) continue;
        double angle = 30.;
        for (const char *key : {"nonplanar_max_angle", "nonplanar_virtual_max_angle"})
            if (const auto *limit = setting(*volume, key); limit && limit->getFloat() > 0.)
                angle = std::min(angle, limit->getFloat());
        const double slope = std::tan(angle * PI / 180.);
        const auto &mesh = volume->mesh().its;
        // Match ModelInstance::get_arrange_polygon: the nester will supply
        // the final XY translation and Z rotation, not the saved pose.
        Geometry::Transformation local(instance.get_transformation());
        Vec3d rotation = instance.get_rotation();
        rotation.z() = 0.;
        local.set_rotation(rotation);
        local.set_offset(instance.get_offset().z() * Vec3d::UnitZ());
        const Transform3d transform = local.get_matrix() * volume->get_matrix();
        const bool mirrored = volume->is_left_handed() != instance.is_left_handed();
        double low = std::numeric_limits<double>::infinity(), high = -low;
        // Bound work during GUI preparation even for high-resolution imports.
        const size_t stride = 1 + mesh.indices.size() / 32768;
        const size_t begin = roof.size();
        for (size_t i = 0; i < mesh.indices.size(); i += stride) {
            const auto &f = mesh.indices[i];
            const Vec3d a = transform * mesh.vertices[f[0]].cast<double>();
            const Vec3d b = transform * mesh.vertices[f[1]].cast<double>();
            const Vec3d c = transform * mesh.vertices[f[2]].cast<double>();
            const Vec3d normal = (b - a).cross(c - a);
            const double nz = mirrored ? -normal.z() : normal.z();
            const double xy2 = normal.head<2>().squaredNorm();
            if (nz <= 0. || xy2 <= 1e-12 * nz * nz || xy2 > slope * slope * nz * nz) continue;
            low = std::min({low, a.z(), b.z(), c.z()});
            high = std::max({high, a.z(), b.z(), c.z()});
            for (const Vec3d *pt : {&a, &b, &c})
                roof.push_back(Point::new_scale(pt->x(), pt->y()));
        }
        if (high <= 0. || high - low < EPSILON) {
            roof.resize(begin);
            continue;
        }
        const double descent = std::min(depth->getFloat(), high);
        const double floor = std::max(0., low - descent);
        item.curved_floor = item.curved_depth > 0. ? std::min(item.curved_floor, floor) : floor;
        item.curved_depth = std::max(item.curved_depth, descent);
    }
    if (roof.size() >= 3)
        item.curved_footprint = Geometry::convex_hull(std::move(roof));
}

ArrangePolygon get_instance_arrange_poly(ModelInstance* instance, const Slic3r::DynamicPrintConfig& config)
{
    ArrangePolygon ap = get_arrange_poly(PtrWrapper{ instance }, config);

    //BBS: add temperature information
    if (config.has("curr_bed_type")) {
        ap.bed_temp = 0;
        ap.first_bed_temp = 0;
        BedType curr_bed_type = config.opt_enum<BedType>("curr_bed_type");

        const auto bed = bed_temperatures(config, curr_bed_type, false);
        const auto first = bed_temperatures(config, curr_bed_type, true);
        if (!bed.values.empty())
            ap.bed_temp = bed.get_at(ap.extrude_ids.front() - 1);
        if (!first.values.empty())
            ap.first_bed_temp = first.get_at(ap.extrude_ids.front() - 1);
    }

    if (config.has("nozzle_temperature")) //get the print temperature
        ap.print_temp = config.opt_int("nozzle_temperature", ap.extrude_ids.front() - 1);
    if (config.has("nozzle_temperature_initial_layer")) //get the nozzle_temperature_initial_layer
        ap.first_print_temp = config.opt_int("nozzle_temperature_initial_layer", ap.extrude_ids.front() - 1);

    if (config.has("temperature_vitrification")) {
        ap.vitrify_temp = config.opt_int("temperature_vitrification", ap.extrude_ids.front() - 1);
    }

    // get filament temp types
    auto* filament_types_opt = dynamic_cast<const ConfigOptionStrings*>(config.option("filament_type"));
    if (filament_types_opt) {
        std::set<int> filament_temp_types;
        for (auto i : ap.extrude_ids) {
            std::string type_str = filament_types_opt->get_at(i-1);
            int temp_type = Print::get_filament_temp_type(type_str);
            filament_temp_types.insert(temp_type);
        }
        ap.filament_temp_type = Print::get_compatible_filament_type(filament_temp_types);
    }

    // get brim width
    auto obj = instance->get_object();

    ap.brim_width = 1.0;
    // For by-layer printing, need to shrink bed a little, so the support won't go outside bed.
    // We set it to 5mm because that's how much a normal support will grow by default.
    // normal support 5mm, other support 22mm, no support 0mm
    auto supp_type_ptr = obj->get_config_value<ConfigOptionBool>(config, "enable_support");
    auto support_type_ptr = obj->get_config_value<ConfigOptionEnum<SupportType>>(config, "support_type");
    auto support_type = support_type_ptr->value;
    auto enable_support = supp_type_ptr->getBool();
    int support_int = support_type_ptr->getInt();

    if (enable_support && (support_type == stNormalAuto || support_type == stNormal))
        ap.brim_width = 6.0;
    else if (enable_support) {
        ap.brim_width = 24.0; // 2*MAX_BRANCH_RADIUS_FIRST_LAYER
        ap.has_tree_support = true;
    }

    const BoundingBoxf3 bbox = obj->instance_convex_hull_bounding_box(instance);
    ap.height = bbox.size().z();
    ap.z_min = bbox.min.z();
    ap.z_max = bbox.max.z();
    ap.has_z_range = bbox.defined;
    estimate_curved_roofs(ap, *instance, config);
    ap.name = obj->name;
    return ap;
}

} // namespace Slic3r
