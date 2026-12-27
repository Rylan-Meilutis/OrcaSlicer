#pragma once

#include "ExtrusionEntity.hpp"
#include "libslic3r.h"
#include <functional>
#include <vector>

namespace Slic3r { class ExtrusionEntityCollection; struct SequentialGantryGeometry; }
namespace Slic3r::detail {
// Internal course geometry planner, exposed for focused ramp regressions.
void smooth_staggered_transitions(ExtrusionPaths &paths, coord_t z_offset, bool closed);
// In a clearance-checked layer, deposit a buried brick course from its low
// ends, advancing close ramps in shared height bands. Each path remains a
// separate extrusion; the emitter must clearance-check the travel between them.
// Returns nothing when no reordering is needed or a different feature owns Z.
ExtrusionPaths uphill_brick_courses(const ExtrusionPaths &paths, const SequentialGantryGeometry &gantry);
struct BrickLayer { double height; ExtrusionEntityCollection *walls; };
// Use the same local reduction on every layer's raised surface and vertical
// make-up thickness. The walls belong to one object and material region. At
// infill time pass the actual bridges for each layer (from all regions) to
// repair only conflicting raised walls while preserving bridge anchor order.
void reconcile_short_brick_ramps(const std::vector<BrickLayer> &layers, const std::function<void()> &cancel,
                                 const SequentialGantryGeometry *gantry = nullptr,
                                 const std::vector<std::vector<const ExtrusionPath *>> *layer_bridges = nullptr);
}
