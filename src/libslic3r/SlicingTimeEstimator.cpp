#include "SlicingTimeEstimator.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "libslic3r.h"
#include "Model.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "Support/SupportFin.hpp"
#include "Support/TypedSupportPaint.hpp"

namespace Slic3r {

// Take this snapshot after applying plate and object overrides, before the
// worker starts marking steps complete. Copies share their geometry work.
SlicingTimeEstimator::Workload slicing_workload(const Print &print)
{
    using ETA = SlicingTimeEstimator;
    ETA::Workload work;
    work.objects   = print.objects().size();
    work.instances = print.num_object_instances();
    if (print.config().automatic_warp_mitigation.value)
        work.steps |= ETA::Thermal;
    if (print.extruders(true).size() > 1)
        work.steps |= ETA::MultiMaterial;

    std::uint32_t cached_any = 0;
    std::uint32_t cached_all = ETA::CachedSlice | ETA::CachedPerimeters | ETA::CachedInfill | ETA::CachedSupport;
    for (const PrintObject *object : print.objects()) {
        const auto &cfg = object->config();
        const auto &size = object->size();
        const double layers = std::ceil(unscale<double>(size.z()) / std::max(0.001, cfg.layer_height.value));
        work.triangles += object->model_object()->facets_count();
        work.layers += layers;
        work.layer_area_mm2 += layers * unscale<double>(size.x()) * unscale<double>(size.y());

        std::uint32_t cached = 0;
        if (object->is_step_done(posSlice))           cached |= ETA::CachedSlice;
        if (object->is_step_done(posPerimeters))      cached |= ETA::CachedPerimeters;
        if (object->is_step_done(posInfill))          cached |= ETA::CachedInfill;
        if (object->is_step_done(posSupportMaterial)) cached |= ETA::CachedSupport;
        cached_any |= cached;
        cached_all &= cached;

        if (object->is_mm_painted()) work.steps |= ETA::Painted;
        if (PrintObject::has_auto_fins(cfg) || has_painted_support_fins(*object->model_object()))
            work.steps |= ETA::Fins;
        if (object->has_support() || object->has_raft()) {
            work.steps |= ETA::Support;
            // Typed support painting also runs the tree generator in mixed mode.
            if (is_tree(cfg.support_type.value) ||
                (cfg.enable_support.value && has_typed_support_paint(*object->model_object()))) {
                work.steps |= ETA::TreeSupport;
                if (cfg.support_style.value == smsTreeOrganic)
                    work.steps |= ETA::OrganicSupport;
            }
        }

        for (size_t i = 0; i < object->num_printing_regions(); ++i) {
            const auto &region = object->printing_region(i).config();
            if (region.nonplanar_layers.value) work.steps |= ETA::NonPlanar;
            if (region.nonplanar_layers.value || nonplanar_perimeters_enabled(region) ||
                (region.zaa_enabled.value && region.perimeter_layering.value == PerimeterLayeringMode::Standard))
                work.steps |= ETA::Contouring;
            if (region.arc_overhang_enabled.value) work.steps |= ETA::ArcOverhang;
            if (region.ironing_type.value != IroningType::NoIroning) work.steps |= ETA::Ironing;
        }
    }
    work.steps |= cached_any;
    if (cached_any != cached_all && !print.objects().empty())
        work.steps |= ETA::MixedCache;
    return work;
}

} // namespace Slic3r
