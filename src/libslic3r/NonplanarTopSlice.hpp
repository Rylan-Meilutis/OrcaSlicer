// Adapted from Unlayered3D/Unlayered-Slicer, revision
// 0eb63cfa46c84bd01143cb78c9557384b6a6dff7 (AGPL-3.0).
// UNLAYERED_MOD: nonplanar layers -- the slice-level part (see NonplanarTop.hpp). Included only by the .cpp
// files that call it, so this header can change without a full rebuild.
#pragma once

#include "ExPolygon.hpp"
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace Slic3r {

class PrintObject;
class Layer;
class ToolOrdering;
struct NonplanarCollision;

// Discard derived shell state before layers are destroyed or regenerated.
void clear_nonplanar_top_cache(const PrintObject &object);

// Normally the full painted envelope. A projected fin candidate uses the
// lower edge of its first curved host, pending verification of tool order.
double nonplanar_fin_service_floor(const PrintObject &object);
bool nonplanar_services_end_before(const ToolOrdering &ordering, double host);
// A completed short object may return to the ordinary layer schedule.
// Every host must be present and the model tool must stay active through
// an ordinary layer above the changed volume. Zero means no such handoff.
bool nonplanar_service_window_clear(const ToolOrdering &ordering, unsigned tool,
                                    const std::vector<double> &hosts, double handoff_z);
double nonplanar_service_handoff_z(const PrintObject &object, const ToolOrdering &ordering, const Layer *host = nullptr);

enum class NonplanarTopFailure { None, Configuration, SurfaceEligibility, Clearance, Geometry, SupportToolChange };
struct NonplanarTopDiagnostic {
    NonplanarTopFailure failure = NonplanarTopFailure::None;
    std::string detail;
    // One representative rejected trial, in object-local slice coordinates.
    std::shared_ptr<const NonplanarCollision> witness;
};
// Last completed planning result; querying never repeats geometry generation.
NonplanarTopDiagnostic nonplanar_top_diagnostic(const PrintObject &object);

// Immutable XY ownership of generated shells. Legacy contouring must not
// reshape their supporting column or boundary paths.
std::shared_ptr<const ExPolygons> nonplanar_top_footprint(const PrintObject &object);
// Exact committed replacement/correction area on one native layer.
std::shared_ptr<const ExPolygons> nonplanar_top_layer_cut(const Layer &layer);
// True only on the temporary layer used to measure native XY bead reach.
bool nonplanar_width_probe(const Layer &layer);

// Z contouring beside curved shells (Layer::make_contour_z): a planar path is never lowered into shell material
// printed before it, nor raised where a shell prints over or beside it later.
class NonplanarZaaLimits
{
public:
    virtual ~NonplanarZaaLimits() = default;
    // At (x, y) (slice frame, mm) of the layer with index layer_id (print_z): z_floor = the top of the shell material
    // printed before that layer within reach of the nozzle (-1e30 if none), no_raise = a shell printed with or after
    // that layer lies within reach, at most 0.5 mm over print_z. Returns false when no shell is near.
    virtual bool query(size_t layer_id, double print_z, double x, double y, double &z_floor, bool &no_raise) const = 0;
    // Under a curved band printed with or after layer layer_id: z = the band's bottom (S - T) at (x, y), the surface the
    // planar part is Z-contoured down to, exactly as a top surface is. False where no shell bead covers (x, y).
    virtual bool band_bottom(size_t layer_id, double x, double y, double &z) const = 0;
};
// nullptr when the object has no curved shells.
std::shared_ptr<const NonplanarZaaLimits> nonplanar_top_zaa_limits(const PrintObject &object);

// Right after slicing, before perimeters and infill: finds the object's curved top surface, checks it is ONE
// top surface the shell can follow (otherwise returns why not, and the object prints planar), builds the
// curved shells (kept aside for make_nonplanar_top) and clips each layer's slices so the planar part is the
// model as if its top were the shell's thickness lower. Returns "" when nonplanar layers apply or are off.
// `skipped_tops`, when given, receives the number of tops whose band failed to fill and was dropped, each keeping its
// planar top surface instead (the rest of the object is sliced as usual).
enum class CurvedTopPhase { Generate, Analyze, BuildFootprints, BuildShells, PrepareClearance, RepairCourses, NativeWalls, CheckClearance };
using CurvedTopProgress = std::function<void(CurvedTopPhase, size_t completed, size_t total)>;
std::string nonplanar_top_clip_slices(PrintObject &object, size_t *skipped_tops = nullptr,
                                     const CurvedTopProgress &progress = {});

// After detect_surfaces_type(): the planar tops under the shells are internal solid, not top (no top shells,
// no ironing under a shell).
void nonplanar_top_retype_surfaces(PrintObject &object);
// After bridge_over_infill(): solid and bridge infill in a shell's shadow goes back to sparse (bottom shells kept).
void nonplanar_top_shell_authority(PrintObject &object);

} // namespace Slic3r

