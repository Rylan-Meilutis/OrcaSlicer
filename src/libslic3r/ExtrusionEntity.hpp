#ifndef slic3r_ExtrusionEntity_hpp_
#define slic3r_ExtrusionEntity_hpp_

#include "Point.hpp"
#include "libslic3r.h"
#include "Polygon.hpp"
#include "Polyline.hpp"

#include <algorithm>
#include <assert.h>
#include <algorithm>
#include <cstdint>
#include <memory>
#include <string>
#include <cstddef>
#include <string_view>
#include <numeric>
#include <vector>
#include <utility>

namespace Slic3r {

class ExPolygon;
using ExPolygons = std::vector<ExPolygon>;
class ExtrusionEntityCollection;
class Extruder;

// Each ExtrusionRole value identifies a distinct set of { extruder, speed }
enum ExtrusionRole : uint8_t {
    erNone,
    erPerimeter,
    erExternalPerimeter,
    erOverhangPerimeter,
    erInternalInfill,
    erSolidInfill,
    erTopSolidInfill,
    erBottomSurface,
    erIroning,
    erBridgeInfill,
    erInternalBridgeInfill,
    erGapFill,
    erSkirt,
    erBrim,
    erSupportMaterial,
    erSupportMaterialInterface,
    erSupportTransition,
    erWipeTower,
    erCustom,
    // Extrusion role for a collection with multiple extrusion roles.
    erMixed,
    erArcOverhang,
    erArcBridge,
    // Preview-only role emitted for paths draped over a non-planar surface.
    // The underlying path retains its functional extrusion role for speeds,
    // flow, cooling, and custom role-change G-code.
    erNonplanarSurface,
    erNonplanarSupport,
    // Preview-only role for vertically offset inner walls.
    erStaggeredPerimeter,
    // Preview-only role for sparse infill whose Z is modulated to interlock
    // adjacent courses. Its functional role remains erInternalInfill.
    erNonplanarInfill,
    // Preview-only role for independently layered outer walls. Append new
    // preview roles so cached numeric values of existing roles stay stable.
    erSmoothOuterWall,
    // Preview-only role for buried inner walls modulated within their owning
    // layer to interlock adjacent courses.
    erNonplanarInterlockingWall,
    // Preview-only role for localized shrinkage-mitigation geometry.
    erShrinkageCompensation,
    // Preview-only role for the deposited inner-entry seam connectors.
    erLSeam,
    erScarfSeam, // Preview-only; the processor still tracks the underlying wall role.
    erZContouredTop, // Preview-only projection of a native top, distinct from a curved course.
    erCount
};

// Special flags describing loop
enum ExtrusionLoopRole : uint8_t {
    elrDefault=0x0,
    // Loop for the hole, not for the contour
    elrHole=0x1,
    // Loop that is the most closest to infill
    elrInternal = 0x2,
    elrSkirt=0x4,
};


inline bool is_perimeter(ExtrusionRole role)
{
    return role == erPerimeter
        || role == erExternalPerimeter
        || role == erOverhangPerimeter;
}

inline bool is_internal_perimeter(ExtrusionRole role)
{
    return role == erPerimeter;
}

inline bool is_external_perimeter(ExtrusionRole role)
{
    return role == erExternalPerimeter;
}

inline bool is_infill(ExtrusionRole role)
{
    return role == erBridgeInfill
        || role == erInternalBridgeInfill
        || role == erArcOverhang
        || role == erArcBridge
        || role == erInternalInfill
        || role == erSolidInfill
        || role == erTopSolidInfill
        || role == erBottomSurface
        || role == erIroning;
}

inline bool is_top_surface(ExtrusionRole role)
{
    return role == erTopSolidInfill;
}

inline bool is_solid_infill(ExtrusionRole role)
{
    return role == erBridgeInfill
        || role == erInternalBridgeInfill
        || role == erArcOverhang
        || role == erArcBridge
        || role == erSolidInfill
        || role == erTopSolidInfill
        || role == erBottomSurface
        || role == erIroning;
}

inline bool is_bridge(ExtrusionRole role)
{
    return role == erBridgeInfill
        || role == erInternalBridgeInfill
        || role == erArcOverhang
        || role == erArcBridge
        || role == erOverhangPerimeter;
}

inline bool is_arc_fill(ExtrusionRole role)
{
    return role == erArcOverhang || role == erArcBridge;
}

inline bool is_bridge_or_arc_fill(ExtrusionRole role)
{
    return role == erBridgeInfill || role == erInternalBridgeInfill || is_arc_fill(role);
}

// Orca
inline bool is_support(ExtrusionRole role)
{
    return role == erSupportMaterial
        || role == erSupportMaterialInterface
        || role == erSupportTransition;
}

class ExtrusionEntity
{
public:
    virtual ExtrusionRole role() const = 0;
    virtual bool is_collection() const { return false; }
    virtual bool is_loop() const { return false; }
    virtual bool can_reverse() const { return true; }
    virtual bool can_sort() const { return true; }//BBS: only used in ExtrusionEntityCollection
    virtual void set_reverse() {}
    virtual ExtrusionEntity* clone() const = 0;
    // Create a new object, initialize it with this object using the move semantics.
    virtual ExtrusionEntity* clone_move() = 0;
    virtual ~ExtrusionEntity() {}
    virtual void reverse() = 0;
    virtual Point first_point() const = 0;
    virtual Point last_point() const = 0;
    virtual const Point3& first_point3() const = 0;
    virtual const Point3& last_point3() const = 0;
    
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion width.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    virtual void polygons_covered_by_width(Polygons &out, const float scaled_epsilon) const = 0;
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion spacing.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    // Useful to calculate area of an infill, which has been really filled in by a 100% rectilinear infill.
    virtual void polygons_covered_by_spacing(Polygons &out, const float scaled_epsilon) const = 0;
    Polygons polygons_covered_by_width(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_width(out, scaled_epsilon); return out; }
    Polygons polygons_covered_by_spacing(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_spacing(out, scaled_epsilon); return out; }
    // Minimum volumetric velocity of this extrusion entity. Used by the constant nozzle pressure algorithm.
    virtual double min_mm3_per_mm() const = 0;
    virtual Polyline as_polyline() const = 0;
    virtual void   collect_polylines(Polylines &dst) const = 0;
    virtual void   collect_points(Points &dst) const = 0;
    virtual Polylines as_polylines() const { Polylines dst; this->collect_polylines(dst); return dst; }
    virtual double length() const = 0;
    virtual double total_volume() const = 0;
    
    // Orca: Wall index set by the perimeter generators, 0 for the outer wall, -1 if unset
    int inset_idx = -1;

    static std::string role_to_string(ExtrusionRole role);
    static ExtrusionRole string_to_role(const std::string_view role);
};

// Orca: Overhang paths share one role on every wall, so the inset index tells inner walls apart where set.
inline bool is_inner_wall(const ExtrusionEntity &entity)
{
    return entity.inset_idx >= 0 ? entity.inset_idx > 0 : entity.role() == erPerimeter;
}

typedef std::vector<ExtrusionEntity*> ExtrusionEntitiesPtr;

class ExtrusionPath : public ExtrusionEntity
{
public:
    Polyline3 polyline;
    double overhang_degree = 0;
    int curve_degree = 0;
    // Volumetric velocity. mm^3 of plastic per mm of linear head motion. Used by the G-code generator.
    double mm3_per_mm;
    // Width of the extrusion, used for visualization purposes.
    float width;
    // Height of the extrusion, used for visualization purposes.
    float height;
    double smooth_speed = 0;
    bool z_contoured = false;
    // Set by ContourZ only when it actually projects this path. Unlike the
    // shared variable-Z transport flag, this identifies legacy top-contouring
    // geometry whose lower surface is its original native layer bottom.
    bool contour_z_generated = false;
    // The path follows the model's actual top surface. It shares the variable-Z
    // transport machinery with Z contouring, but keeps normal bead volume.
    bool nonplanar_surface = false;
    // An ordered curved-shell course from the Unlayered top-layer planner.
    bool nonplanar_shell = false;
    // Curved-shell volume multiplier for each XY segment; empty means unity.
    std::vector<float> np_flow;
    // A geometrically planar foundation that belongs to the non-planar
    // dependency graph. The graph still uses nonplanar_surface to preserve
    // replacement ownership, while this explicit marker lets G-code and
    // preview retain the path's ordinary structural role.
    bool nonplanar_schedule_owned = false;
    // Conventional material left after an accepted non-planar bead envelope
    // clips its source course. It remains a planar anchor/remainder and must
    // not be transformed again by the hybrid Z-contouring fallback.
    bool nonplanar_replacement_remainder = false;
    // A buried member of a multi-layer non-planar top shell. It follows the
    // same model surface as the finishing skin, offset downward by one or more
    // layer heights, and receives a separate preview role.
    bool nonplanar_transition = false;
    // Set only after the complete finishing patch has passed the same detailed
    // toolhead-envelope test used by G-code emission. A validated patch must
    // remain coherent; flattening individual segments would ruin its surface.
    bool nonplanar_clearance_validated = false;
    // The path is clear against completed lower layers but would collide with
    // conventional geometry assigned to its own nominal layer. Emit it before
    // that layer's walls/fill, while it is still the final extrusion inside
    // its replacement footprint.
    bool nonplanar_before_current_layer = false;
    // A wall or other continuing feature that intersects a non-planar top
    // surface. These courses follow the same surface-height field as the skin
    // and then blend back to the ordinary horizontal layer plane.
    bool nonplanar_feature_transition = false;
    // One-based dependency order for a continuing feature transition. Zero
    // means that the path is not part of an ordered feature course.
    size_t nonplanar_feature_course = 0;
    // This feature course is part of the slope-to-horizontal leveling run,
    // rather than the portion that follows a buried non-planar skin. Preview
    // processing uses this to expose every physical leveling course as its
    // own layer without changing printer motion.
    bool nonplanar_leveling_transition = false;
    // Raised inner wall generated by the staggered-perimeter strength option.
    // Its Point3 Z values are offsets from the nominal layer height.
    bool staggered_perimeter = false;
    // Half-height entry/exit bead used to place a staggered perimeter course
    // onto, or return it from, the brick Z grid.  This is variable-Z geometry
    // but it is not a non-planar surface and must not enable the expensive
    // toolhead-clearance policy for every later path on the physical layer.
    bool staggered_transition = false;
    // Outer-wall course generated by native independent layer-height
    // subdivision. It retains erExternalPerimeter for speeds and process
    // behavior while receiving a dedicated preview role.
    bool smooth_outer_wall = false;
    // Sparse infill modulated in Z to interlock adjacent layers. Unlike the
    // legacy ZAA path this retains the configured bead volume and uses true 3D
    // path length for extrusion.
    bool nonplanar_infill = false;
    bool nonplanar_interlocking_wall = false;
    // Preview-only marker for walls whose geometry was changed by localized
    // shrinkage mitigation. The functional extrusion role remains unchanged.
    bool shrinkage_compensation = false;
    // Sacrificial arc shelf: retain the support role/tool, but use arc speed and
    // cooling while depositing this ordered support path.
    bool support_arc_shelf = false;

    ExtrusionPath() : mm3_per_mm(-1), width(-1), height(-1), m_role(erNone), m_no_extrusion(false) {}
    ExtrusionPath(ExtrusionRole role) : mm3_per_mm(-1), width(-1), height(-1), m_role(role), m_no_extrusion(false) {}
    ExtrusionPath(ExtrusionRole role, double mm3_per_mm, float width, float height, bool no_extrusion = false) : mm3_per_mm(mm3_per_mm), width(width), height(height), m_role(role), m_no_extrusion(no_extrusion) {}

    ExtrusionPath(const ExtrusionPath &rhs)
        : polyline(rhs.polyline)
        , overhang_degree(rhs.overhang_degree)
        , curve_degree(rhs.curve_degree)
        , mm3_per_mm(rhs.mm3_per_mm)
        , width(rhs.width)
        , height(rhs.height)
        , smooth_speed(rhs.smooth_speed)
        , z_contoured(rhs.z_contoured)
        , contour_z_generated(rhs.contour_z_generated)
        , nonplanar_surface(rhs.nonplanar_surface)
        , nonplanar_shell(rhs.nonplanar_shell)
        , np_flow(rhs.np_flow)
        , nonplanar_schedule_owned(rhs.nonplanar_schedule_owned)
        , nonplanar_replacement_remainder(rhs.nonplanar_replacement_remainder)
        , nonplanar_transition(rhs.nonplanar_transition)
        , nonplanar_clearance_validated(rhs.nonplanar_clearance_validated)
        , nonplanar_before_current_layer(rhs.nonplanar_before_current_layer)
        , nonplanar_feature_transition(rhs.nonplanar_feature_transition)
        , nonplanar_feature_course(rhs.nonplanar_feature_course)
        , nonplanar_leveling_transition(rhs.nonplanar_leveling_transition)
        , staggered_perimeter(rhs.staggered_perimeter)
        , staggered_transition(rhs.staggered_transition)
        , smooth_outer_wall(rhs.smooth_outer_wall)
        , nonplanar_infill(rhs.nonplanar_infill)
        , nonplanar_interlocking_wall(rhs.nonplanar_interlocking_wall)
        , shrinkage_compensation(rhs.shrinkage_compensation)
        , support_arc_shelf(rhs.support_arc_shelf)
        , m_can_reverse(rhs.m_can_reverse)
        , m_role(rhs.m_role)
        , m_no_extrusion(rhs.m_no_extrusion)
    { this->inset_idx = rhs.inset_idx; }
    ExtrusionPath(ExtrusionPath &&rhs)
        : polyline(std::move(rhs.polyline))
        , overhang_degree(rhs.overhang_degree)
        , curve_degree(rhs.curve_degree)
        , mm3_per_mm(rhs.mm3_per_mm)
        , width(rhs.width)
        , height(rhs.height)
        , smooth_speed(rhs.smooth_speed)
        , z_contoured(rhs.z_contoured)
        , contour_z_generated(rhs.contour_z_generated)
        , nonplanar_surface(rhs.nonplanar_surface)
        , nonplanar_shell(rhs.nonplanar_shell)
        , np_flow(rhs.np_flow)
        , nonplanar_schedule_owned(rhs.nonplanar_schedule_owned)
        , nonplanar_replacement_remainder(rhs.nonplanar_replacement_remainder)
        , nonplanar_transition(rhs.nonplanar_transition)
        , nonplanar_clearance_validated(rhs.nonplanar_clearance_validated)
        , nonplanar_before_current_layer(rhs.nonplanar_before_current_layer)
        , nonplanar_feature_transition(rhs.nonplanar_feature_transition)
        , nonplanar_feature_course(rhs.nonplanar_feature_course)
        , nonplanar_leveling_transition(rhs.nonplanar_leveling_transition)
        , staggered_perimeter(rhs.staggered_perimeter)
        , staggered_transition(rhs.staggered_transition)
        , smooth_outer_wall(rhs.smooth_outer_wall)
        , nonplanar_infill(rhs.nonplanar_infill)
        , nonplanar_interlocking_wall(rhs.nonplanar_interlocking_wall)
        , shrinkage_compensation(rhs.shrinkage_compensation)
        , support_arc_shelf(rhs.support_arc_shelf)
        , m_can_reverse(rhs.m_can_reverse)
        , m_role(rhs.m_role)
        , m_no_extrusion(rhs.m_no_extrusion)
    { this->inset_idx = rhs.inset_idx; }
    ExtrusionPath(const Polyline3 &polyline, const ExtrusionPath &rhs)
        : polyline(polyline)
        , overhang_degree(rhs.overhang_degree)
        , curve_degree(rhs.curve_degree)
        , mm3_per_mm(rhs.mm3_per_mm)
        , width(rhs.width)
        , height(rhs.height)
        , smooth_speed(rhs.smooth_speed)
        , z_contoured(rhs.z_contoured)
        , contour_z_generated(rhs.contour_z_generated)
        , nonplanar_surface(rhs.nonplanar_surface)
        , nonplanar_shell(rhs.nonplanar_shell)
        , np_flow(rhs.np_flow)
        , nonplanar_schedule_owned(rhs.nonplanar_schedule_owned)
        , nonplanar_replacement_remainder(rhs.nonplanar_replacement_remainder)
        , nonplanar_transition(rhs.nonplanar_transition)
        , nonplanar_clearance_validated(rhs.nonplanar_clearance_validated)
        , nonplanar_before_current_layer(rhs.nonplanar_before_current_layer)
        , nonplanar_feature_transition(rhs.nonplanar_feature_transition)
        , nonplanar_feature_course(rhs.nonplanar_feature_course)
        , nonplanar_leveling_transition(rhs.nonplanar_leveling_transition)
        , staggered_perimeter(rhs.staggered_perimeter)
        , staggered_transition(rhs.staggered_transition)
        , smooth_outer_wall(rhs.smooth_outer_wall)
        , nonplanar_infill(rhs.nonplanar_infill)
        , nonplanar_interlocking_wall(rhs.nonplanar_interlocking_wall)
        , shrinkage_compensation(rhs.shrinkage_compensation)
        , support_arc_shelf(rhs.support_arc_shelf)
        , m_can_reverse(rhs.m_can_reverse)
        , m_role(rhs.m_role)
        , m_no_extrusion(rhs.m_no_extrusion)
    { this->inset_idx = rhs.inset_idx; }
    ExtrusionPath(Polyline3 &&polyline, const ExtrusionPath &rhs)
        : polyline(std::move(polyline))
        , overhang_degree(rhs.overhang_degree)
        , curve_degree(rhs.curve_degree)
        , mm3_per_mm(rhs.mm3_per_mm)
        , width(rhs.width)
        , height(rhs.height)
        , smooth_speed(rhs.smooth_speed)
        , z_contoured(rhs.z_contoured)
        , contour_z_generated(rhs.contour_z_generated)
        , nonplanar_surface(rhs.nonplanar_surface)
        , nonplanar_shell(rhs.nonplanar_shell)
        , np_flow(rhs.np_flow)
        , nonplanar_schedule_owned(rhs.nonplanar_schedule_owned)
        , nonplanar_replacement_remainder(rhs.nonplanar_replacement_remainder)
        , nonplanar_transition(rhs.nonplanar_transition)
        , nonplanar_clearance_validated(rhs.nonplanar_clearance_validated)
        , nonplanar_before_current_layer(rhs.nonplanar_before_current_layer)
        , nonplanar_feature_transition(rhs.nonplanar_feature_transition)
        , nonplanar_feature_course(rhs.nonplanar_feature_course)
        , nonplanar_leveling_transition(rhs.nonplanar_leveling_transition)
        , staggered_perimeter(rhs.staggered_perimeter)
        , staggered_transition(rhs.staggered_transition)
        , smooth_outer_wall(rhs.smooth_outer_wall)
        , nonplanar_infill(rhs.nonplanar_infill)
        , nonplanar_interlocking_wall(rhs.nonplanar_interlocking_wall)
        , shrinkage_compensation(rhs.shrinkage_compensation)
        , support_arc_shelf(rhs.support_arc_shelf)
        , m_can_reverse(rhs.m_can_reverse)
        , m_role(rhs.m_role)
        , m_no_extrusion(rhs.m_no_extrusion)
    { this->inset_idx = rhs.inset_idx; }

    ExtrusionPath& operator=(const ExtrusionPath& rhs) {
        m_can_reverse = rhs.m_can_reverse;
        m_role = rhs.m_role;
        m_no_extrusion = rhs.m_no_extrusion;
        this->mm3_per_mm = rhs.mm3_per_mm;
        this->width = rhs.width;
        this->height = rhs.height;
        this->smooth_speed = rhs.smooth_speed;
        this->z_contoured = rhs.z_contoured;
        this->contour_z_generated = rhs.contour_z_generated;
        this->nonplanar_surface = rhs.nonplanar_surface;
        this->nonplanar_shell = rhs.nonplanar_shell;
        this->np_flow = rhs.np_flow;
        this->nonplanar_schedule_owned = rhs.nonplanar_schedule_owned;
        this->nonplanar_replacement_remainder = rhs.nonplanar_replacement_remainder;
        this->nonplanar_transition = rhs.nonplanar_transition;
        this->nonplanar_clearance_validated = rhs.nonplanar_clearance_validated;
        this->nonplanar_before_current_layer = rhs.nonplanar_before_current_layer;
        this->nonplanar_feature_transition = rhs.nonplanar_feature_transition;
        this->nonplanar_feature_course = rhs.nonplanar_feature_course;
        this->nonplanar_leveling_transition = rhs.nonplanar_leveling_transition;
        this->staggered_perimeter = rhs.staggered_perimeter;
        this->staggered_transition = rhs.staggered_transition;
        this->smooth_outer_wall = rhs.smooth_outer_wall;
        this->nonplanar_infill = rhs.nonplanar_infill;
        this->nonplanar_interlocking_wall = rhs.nonplanar_interlocking_wall;
        this->shrinkage_compensation = rhs.shrinkage_compensation;
        this->support_arc_shelf = rhs.support_arc_shelf;
        this->overhang_degree = rhs.overhang_degree;
        this->curve_degree = rhs.curve_degree;
        this->polyline = rhs.polyline;
        this->inset_idx = rhs.inset_idx;
        return *this;
    }
    ExtrusionPath& operator=(ExtrusionPath&& rhs) {
        m_can_reverse = rhs.m_can_reverse;
        m_role = rhs.m_role;
        m_no_extrusion = rhs.m_no_extrusion;
        this->mm3_per_mm = rhs.mm3_per_mm;
        this->width = rhs.width;
        this->height = rhs.height;
        this->smooth_speed = rhs.smooth_speed;
        this->z_contoured = rhs.z_contoured;
        this->contour_z_generated = rhs.contour_z_generated;
        this->nonplanar_surface = rhs.nonplanar_surface;
        this->nonplanar_shell = rhs.nonplanar_shell;
        this->np_flow = rhs.np_flow;
        this->nonplanar_schedule_owned = rhs.nonplanar_schedule_owned;
        this->nonplanar_replacement_remainder = rhs.nonplanar_replacement_remainder;
        this->nonplanar_transition = rhs.nonplanar_transition;
        this->nonplanar_clearance_validated = rhs.nonplanar_clearance_validated;
        this->nonplanar_before_current_layer = rhs.nonplanar_before_current_layer;
        this->nonplanar_feature_transition = rhs.nonplanar_feature_transition;
        this->nonplanar_feature_course = rhs.nonplanar_feature_course;
        this->nonplanar_leveling_transition = rhs.nonplanar_leveling_transition;
        this->staggered_perimeter = rhs.staggered_perimeter;
        this->staggered_transition = rhs.staggered_transition;
        this->smooth_outer_wall = rhs.smooth_outer_wall;
        this->nonplanar_infill = rhs.nonplanar_infill;
        this->nonplanar_interlocking_wall = rhs.nonplanar_interlocking_wall;
        this->shrinkage_compensation = rhs.shrinkage_compensation;
        this->support_arc_shelf = rhs.support_arc_shelf;
        this->overhang_degree = rhs.overhang_degree;
        this->curve_degree = rhs.curve_degree;
        this->polyline = std::move(rhs.polyline);
        this->inset_idx = rhs.inset_idx;
        return *this;
    }

	ExtrusionEntity* clone() const override { return new ExtrusionPath(*this); }
    // Create a new object, initialize it with this object using the move semantics.
	ExtrusionEntity* clone_move() override { return new ExtrusionPath(std::move(*this)); }
    void reverse() override { this->polyline.reverse(); std::reverse(np_flow.begin(), np_flow.end()); }
    Point first_point() const override { return this->polyline.points.front().to_point(); }
    const Point3& first_point3() const override { return this->polyline.points.front(); }
    Point last_point() const override { return this->polyline.points.back().to_point(); }
    const Point3& last_point3() const override { return this->polyline.points.back(); }
    size_t size() const { return this->polyline.size(); }
    bool empty() const { return this->polyline.empty(); }
    bool is_closed() const { return ! this->empty() && this->polyline.points.front() == this->polyline.points.back(); }
    // Produce a list of extrusion paths into retval by clipping this path by ExPolygons.
    // Currently not used.
    void intersect_expolygons(const ExPolygons &collection, ExtrusionEntityCollection* retval) const;
    // Produce a list of extrusion paths into retval by removing parts of this path by ExPolygons.
    // Currently not used.
    void subtract_expolygons(const ExPolygons &collection, ExtrusionEntityCollection* retval) const;
    void clip_end(double distance);
    virtual void simplify(double tolerance);
    double length() const override;
    ExtrusionRole role() const override { return m_role; }
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion width.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    void polygons_covered_by_width(Polygons &out, const float scaled_epsilon) const override;
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion spacing.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    // Useful to calculate area of an infill, which has been really filled in by a 100% rectilinear infill.
    void polygons_covered_by_spacing(Polygons &out, const float scaled_epsilon) const override;
    Polygons polygons_covered_by_width(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_width(out, scaled_epsilon); return out; }
    Polygons polygons_covered_by_spacing(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_spacing(out, scaled_epsilon); return out; }
    // Minimum volumetric velocity of this extrusion entity. Used by the constant nozzle pressure algorithm.
    double min_mm3_per_mm() const override { return this->mm3_per_mm; }
    Polyline as_polyline() const override { return this->polyline.to_polyline(); }
    void   collect_polylines(Polylines &dst) const override { if (! this->polyline.empty()) dst.emplace_back(this->polyline.to_polyline()); }
    void   collect_points(Points &dst) const override;
    void   collect_points3(Points3 &dst) const { append(dst, this->polyline.points); }
    double total_volume() const override {
        if (!nonplanar_shell) return mm3_per_mm * unscale<double>(length());
        double volume = 0.;
        for (size_t i = 1; i < polyline.points.size(); ++i)
            volume += unscale<double>((polyline.points[i].to_point() - polyline.points[i-1].to_point()).cast<double>().norm()) *
                      (np_flow.empty() ? 1. : np_flow.at(i-1));
        return volume * mm3_per_mm;
    }

    //BBS: add new simplifing method by fitting arc
    void simplify_by_fitting_arc(double tolerance);
    //BBS:
    bool is_force_no_extrusion() const { return m_no_extrusion; }
    void set_force_no_extrusion(bool no_extrusion) { m_no_extrusion = no_extrusion; }
    void set_extrusion_role(ExtrusionRole extrusion_role) { m_role = extrusion_role; }
    void set_reverse() override { m_can_reverse = false; }
    bool can_reverse() const override { return m_can_reverse; }

private:
    void _inflate_collection(const Polylines &polylines, ExtrusionEntityCollection* collection) const;
    bool m_can_reverse = true;
    ExtrusionRole m_role;
    //BBS
    bool m_no_extrusion = false;
};

class ExtrusionPathContoured : public ExtrusionPath {
public:
    std::vector<double> z_diffs;

    ExtrusionPathContoured(Polyline3 &&polyline, const ExtrusionPath &rhs, std::vector<double> &&z_diffs)
        : ExtrusionPath(std::move(polyline), rhs), z_diffs(std::move(z_diffs))
    {}

    virtual ExtrusionEntity *clone() const override;
    virtual ExtrusionEntity *clone_move() override;

    void simplify(double tolerance) override;
    virtual void simplify_by_fitting_arc(double tolerance);

    void reverse() override;
};

class ExtrusionPathSloped : public ExtrusionPath
{
public:
    struct Slope
    {
        double z_ratio{1.};
        double e_ratio{1.};
    };

    Slope slope_begin;
    Slope slope_end;

    ExtrusionPathSloped(const ExtrusionPath& rhs, const Slope& begin, const Slope& end)
        : ExtrusionPath(rhs), slope_begin(begin), slope_end(end)
    {}
    ExtrusionPathSloped(ExtrusionPath&& rhs, const Slope& begin, const Slope& end)
        : ExtrusionPath(std::move(rhs)), slope_begin(begin), slope_end(end)
    {}
    ExtrusionPathSloped(const Polyline3& polyline, const ExtrusionPath& rhs, const Slope& begin, const Slope& end)
        : ExtrusionPath(polyline, rhs), slope_begin(begin), slope_end(end)
    {}
    ExtrusionPathSloped(Polyline3&& polyline, const ExtrusionPath& rhs, const Slope& begin, const Slope& end)
        : ExtrusionPath(std::move(polyline), rhs), slope_begin(begin), slope_end(end)
    {}

    Slope interpolate(const double ratio) const
    {
        return {
            lerp(slope_begin.z_ratio, slope_end.z_ratio, ratio),
            lerp(slope_begin.e_ratio, slope_end.e_ratio, ratio),
        };
    }

    bool is_flat() const { return is_approx(slope_begin.z_ratio, slope_end.z_ratio); }
};

class ExtrusionPathOriented : public ExtrusionPath
{
public:
    ExtrusionPathOriented(ExtrusionRole role, double mm3_per_mm, float width, float height) : ExtrusionPath(role, mm3_per_mm, width, height) {}
    ExtrusionEntity* clone() const override { return new ExtrusionPathOriented(*this); }
    // Create a new object, initialize it with this object using the move semantics.
    ExtrusionEntity* clone_move() override { return new ExtrusionPathOriented(std::move(*this)); }
    virtual bool can_reverse() const override { return false; }
};

typedef std::vector<ExtrusionPath> ExtrusionPaths;

// Single continuous extrusion path, possibly with varying extrusion thickness, extrusion height or bridging / non bridging.
class ExtrusionMultiPath : public ExtrusionEntity
{
public:
    ExtrusionPaths paths;

    ExtrusionMultiPath() {}
    ExtrusionMultiPath(const ExtrusionMultiPath &rhs) : ExtrusionEntity(rhs), paths(rhs.paths), m_can_reverse(rhs.m_can_reverse) {}
    ExtrusionMultiPath(ExtrusionMultiPath &&rhs) : ExtrusionEntity(rhs), paths(std::move(rhs.paths)), m_can_reverse(rhs.m_can_reverse) {}
    ExtrusionMultiPath(const ExtrusionPaths &paths) : paths(paths) {}
    ExtrusionMultiPath(const ExtrusionPath &path) {this->paths.push_back(path); m_can_reverse = path.can_reverse(); }

    ExtrusionMultiPath &operator=(const ExtrusionMultiPath &rhs)
    {
        this->paths     = rhs.paths;
        m_can_reverse   = rhs.m_can_reverse;
        this->inset_idx = rhs.inset_idx;
        return *this;
    }
    ExtrusionMultiPath &operator=(ExtrusionMultiPath &&rhs)
    {
        this->paths     = std::move(rhs.paths);
        m_can_reverse   = rhs.m_can_reverse;
        this->inset_idx = rhs.inset_idx;
        return *this;
    }

    bool is_loop() const override { return false; }
    bool can_reverse() const override { return m_can_reverse; }
    void set_reverse() override { m_can_reverse = false; }
	ExtrusionEntity* clone() const override { return new ExtrusionMultiPath(*this); }
    // Create a new object, initialize it with this object using the move semantics.
	ExtrusionEntity* clone_move() override { return new ExtrusionMultiPath(std::move(*this)); }
    void reverse() override;
    Point first_point() const override { return this->paths.front().polyline.points.front().to_point(); }
    const Point3& first_point3() const override { return this->paths.front().polyline.points.front(); }
    Point last_point() const override { return this->paths.back().polyline.points.back().to_point(); }
    const Point3& last_point3() const override { return this->paths.back().polyline.points.back(); }
    size_t size() const { return this->paths.size(); }
    bool empty() const { return this->paths.empty(); }
    double length() const override;
    ExtrusionRole role() const override { return this->paths.empty() ? erNone : this->paths.front().role(); }
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion width.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    void polygons_covered_by_width(Polygons &out, const float scaled_epsilon) const override;
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion spacing.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    // Useful to calculate area of an infill, which has been really filled in by a 100% rectilinear infill.
    void polygons_covered_by_spacing(Polygons &out, const float scaled_epsilon) const override;
    Polygons polygons_covered_by_width(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_width(out, scaled_epsilon); return out; }
    Polygons polygons_covered_by_spacing(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_spacing(out, scaled_epsilon); return out; }
    // Minimum volumetric velocity of this extrusion entity. Used by the constant nozzle pressure algorithm.
    double min_mm3_per_mm() const override;
    Polyline as_polyline() const override;
    void   collect_polylines(Polylines &dst) const override { Polyline pl = this->as_polyline(); if (! pl.empty()) dst.emplace_back(std::move(pl)); }
    void   collect_points(Points &dst) const override {
        size_t n = std::accumulate(paths.begin(), paths.end(), 0, [](const size_t n, const ExtrusionPath &p){ return n + p.polyline.size(); });
        dst.reserve(dst.size() + n);
        for (const ExtrusionPath &p : this->paths)
            append(dst, to_points(p.polyline.points));
    }
    double total_volume() const override { double volume =0.; for (const auto& path : paths) volume += path.total_volume(); return volume; }

private:
    bool m_can_reverse = true;
};

// Single continuous extrusion loop, possibly with varying extrusion thickness, extrusion height or bridging / non bridging.
class ExtrusionLoop : public ExtrusionEntity
{
public:
    ExtrusionPaths paths;
    // ORCA: Set on a loop extruded entirely in mid air and out of reach of the layer below: it has
    // nothing to lean on until this layer is bridged, so the G-code writer holds it back until the
    // infill is down. See defer_unsupported_loops() in PerimeterGenerator.cpp.
    bool print_after_infill = false;
    // ORCA: The centerline of this loop before surface texturing (fuzzy skin), or null. The perimeter generator sets
    // it on an external loop whose points the texture changed; Precise Seam reconstructs the model surface from it.
    // Copying, moving, reversing or turning the start of the same geometry keeps it, and so does simplifying or
    // arc fitting the paths: that is still the same textured loop. Giving the loop other geometry must reset it.
    // Kept whether or not Precise Seam is used, since adding its helpers does not regenerate perimeters. The
    // storage could be optimized later.
    std::shared_ptr<const Polygon> untextured;

    ExtrusionLoop(ExtrusionLoopRole role = elrDefault) : m_loop_role(role) {}
    ExtrusionLoop(const ExtrusionPaths &paths, ExtrusionLoopRole role = elrDefault) : paths(paths), m_loop_role(role) {}
    ExtrusionLoop(ExtrusionPaths &&paths, ExtrusionLoopRole role = elrDefault) : paths(std::move(paths)), m_loop_role(role) {}
    ExtrusionLoop(const ExtrusionPath &path, ExtrusionLoopRole role = elrDefault) : m_loop_role(role)
        { this->paths.push_back(path); }
    ExtrusionLoop(const ExtrusionPath &&path, ExtrusionLoopRole role = elrDefault) : m_loop_role(role)
        { this->paths.emplace_back(std::move(path)); }
    bool is_loop() const override{ return true; }
    bool can_reverse() const override { return false; }
	ExtrusionEntity* clone() const override{ return new ExtrusionLoop (*this); }
    // Create a new object, initialize it with this object using the move semantics.
	ExtrusionEntity* clone_move() override { return new ExtrusionLoop(std::move(*this)); }
    bool make_clockwise();
    bool make_counter_clockwise();
    bool is_clockwise() { return this->polygon().is_clockwise(); }
    bool is_counter_clockwise() { return this->polygon().is_counter_clockwise(); }
    void reverse() override;
    Point first_point() const override { return this->paths.front().polyline.points.front().to_point(); }
    const Point3& first_point3() const override { return this->paths.front().polyline.points.front(); }
    Point last_point() const override { assert(this->first_point() == this->paths.back().polyline.points.back().to_point()); return this->first_point(); }
    const Point3& last_point3() const override { assert(this->first_point3() == this->paths.back().polyline.points.back()); return this->first_point3(); }
    Polygon polygon() const;
    double length() const override;
    bool split_at_vertex(const Point &point, const double scaled_epsilon = scaled<double>(0.001));
    void split_at(const Point &point, bool prefer_non_overhang, const double scaled_epsilon = scaled<double>(0.001));
    struct ClosestPathPoint
    {
        size_t path_idx;
        size_t segment_idx;
        Point  foot_pt;
    };
    ClosestPathPoint         get_closest_path_and_point(const Point &point, bool prefer_non_overhang) const;
    void clip_end(double distance, ExtrusionPaths* paths) const;
    // Test, whether the point is extruded by a bridging flow.
    // This used to be used to avoid placing seams on overhangs, but now the EdgeGrid is used instead.
    bool has_overhang_point(const Point &point) const;
    ExtrusionRole role() const override { return this->paths.empty() ? erNone : this->paths.front().role(); }
    ExtrusionLoopRole loop_role() const { return m_loop_role; }
    void set_loop_role(ExtrusionLoopRole role) {    m_loop_role = role; }
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion width.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    void polygons_covered_by_width(Polygons &out, const float scaled_epsilon) const override;
    // Produce a list of 2D polygons covered by the extruded paths, offsetted by the extrusion spacing.
    // Increase the offset by scaled_epsilon to achieve an overlap, so a union will produce no gaps.
    // Useful to calculate area of an infill, which has been really filled in by a 100% rectilinear infill.
    void polygons_covered_by_spacing(Polygons &out, const float scaled_epsilon) const  override;
    Polygons polygons_covered_by_width(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_width(out, scaled_epsilon); return out; }
    Polygons polygons_covered_by_spacing(const float scaled_epsilon = 0.f) const
        { Polygons out; this->polygons_covered_by_spacing(out, scaled_epsilon); return out; }
    // Minimum volumetric velocity of this extrusion entity. Used by the constant nozzle pressure algorithm.
    double min_mm3_per_mm() const override;
    Polyline as_polyline() const override {
        if (this->paths.empty() || this->length() <= 0.)
            return Polyline();
        return this->polygon().split_at_first_point();
    }
    void   collect_polylines(Polylines &dst) const override { Polyline pl = this->as_polyline(); if (! pl.empty()) dst.emplace_back(std::move(pl)); }
    void   collect_points(Points &dst) const override {
        size_t n = std::accumulate(paths.begin(), paths.end(), 0, [](const size_t n, const ExtrusionPath &p){ return n + p.polyline.size(); });
        dst.reserve(dst.size() + n);
        for (const ExtrusionPath &p : this->paths)
            append(dst, to_points(p.polyline.points));
    }
    double total_volume() const override { double volume =0.; for (const auto& path : paths) volume += path.total_volume(); return volume; }
    // check if the loop is smooth, angle_threshold is in radians, default is 10 degrees
    bool is_smooth(double angle_threshold = 0.174, double min_arm_length = 0.025) const;
    //static inline std::string role_to_string(ExtrusionLoopRole role);

#ifndef NDEBUG
	bool validate() const {
		assert(this->first_point3() == this->paths.back().polyline.points.back());
		for (size_t i = 1; i < paths.size(); ++ i)
			assert(this->paths[i - 1].polyline.points.back() == this->paths[i].polyline.points.front());
		return true;
	}
#endif /* NDEBUG */

private:
    ExtrusionLoopRole m_loop_role;
};

// Orca: A fully overhanging outer loop has no outer wall paths but keeps inset index 0. Not the negation of
// is_inner_wall(), which goes by the first path while the inset index is unset.
inline bool is_outer_wall(const ExtrusionLoop &loop)
{
    return loop.inset_idx == 0 ||
           std::any_of(loop.paths.begin(), loop.paths.end(), [](const ExtrusionPath &path) { return path.role() == erExternalPerimeter; });
}

class ExtrusionLoopSloped : public ExtrusionLoop
{
public:
    std::vector<ExtrusionPathSloped> starts;
    std::vector<ExtrusionPathSloped> ends;

    ExtrusionLoopSloped(ExtrusionPaths& original_paths,
                        double          seam_gap,
                        double          slope_min_length,
                        double          slope_max_segment_length,
                        double          start_slope_ratio,
                        ExtrusionLoopRole role = elrDefault);

    [[nodiscard]] std::vector<const ExtrusionPath*> get_all_paths() const;
    void clip_slope(double distance, bool inter_perimeter = false );
    void clip_end(const double distance);
    void clip_front(const double distance);
    double slope_path_length();
};

inline void extrusion_paths_append(ExtrusionPaths &dst, Polylines &polylines, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + polylines.size());
    for (Polyline &polyline : polylines)
        if (polyline.is_valid()) {
            dst.emplace_back(role, mm3_per_mm, width, height);
            dst.back().polyline = Polyline3(polyline);
        }
}

inline void extrusion_paths_append(ExtrusionPaths &dst, Polylines &&polylines, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + polylines.size());
    for (Polyline &polyline : polylines)
        if (polyline.is_valid()) {
            dst.emplace_back(role, mm3_per_mm, width, height);
            dst.back().polyline = Polyline3(std::move(polyline));
        }
    polylines.clear();
}

inline void extrusion_paths_append(ExtrusionPaths &dst, Polyline &&polyline, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + 1);
    if (polyline.is_valid()) {
        dst.emplace_back(role, mm3_per_mm, width, height);
        dst.back().polyline = Polyline3(std::move(polyline));
    }
}

inline void extrusion_entities_append_paths(ExtrusionEntitiesPtr &dst, Polylines &polylines, ExtrusionRole role, double mm3_per_mm, float width, float height, bool can_reverse = true)
{
    dst.reserve(dst.size() + polylines.size());
    for (Polyline &polyline : polylines)
        if (polyline.is_valid()) {
            ExtrusionPath *extrusion_path = can_reverse ? new ExtrusionPath(role, mm3_per_mm, width, height) : new ExtrusionPathOriented(role, mm3_per_mm, width, height);
            dst.push_back(extrusion_path);
            extrusion_path->polyline = Polyline3(polyline);
        }
}

inline void extrusion_entities_append_paths(ExtrusionEntitiesPtr &dst, Polylines &&polylines, ExtrusionRole role, double mm3_per_mm, float width, float height, bool can_reverse = true)
{
    dst.reserve(dst.size() + polylines.size());
    for (Polyline &polyline : polylines)
        if (polyline.is_valid()) {
            ExtrusionPath *extrusion_path = can_reverse ? new ExtrusionPath(role, mm3_per_mm, width, height) : new ExtrusionPathOriented(role, mm3_per_mm, width, height);
            dst.push_back(extrusion_path);
            extrusion_path->polyline = Polyline3(std::move(polyline));
        }
    polylines.clear();
}

//BBS: a kind of special extrusion path has start and end wiping for half spacing
inline void extrusion_entities_append_paths_with_wipe(ExtrusionEntitiesPtr &dst, Polylines &&polylines, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + polylines.size());
    Point new_start, new_end, last_end_point;
    bool last_end_point_valid = false;
    Vec2d temp;
    ExtrusionMultiPath* multi_path = new ExtrusionMultiPath();
    for (Polyline& polyline : polylines) {
        if (polyline.is_valid()) {

            if (last_end_point_valid) {
                Point temp = polyline.first_point() - last_end_point;
                if (Vec2d(temp.x(), temp.y()).norm() <= 3 * scaled(width)) {
                    multi_path->paths.emplace_back(role, mm3_per_mm, width, height, true);
                    multi_path->paths.back().polyline = Polyline3(Polyline(last_end_point, polyline.first_point()));
                } else {
                    dst.push_back(multi_path);
                    multi_path = new ExtrusionMultiPath();
                }
            }

            multi_path->paths.emplace_back(role, mm3_per_mm, width, height);
            multi_path->paths.back().polyline = Polyline3(std::move(polyline));
            last_end_point_valid = true;
            last_end_point = multi_path->paths.back().polyline.last_point().to_point();
        }
    }
    if (!multi_path->empty())
        dst.push_back(multi_path);
    polylines.clear();
    dst.shrink_to_fit();
}

inline void extrusion_entities_append_loops(ExtrusionEntitiesPtr &dst, Polygons &&loops, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + loops.size());
    for (Polygon &poly : loops) {
        if (poly.is_valid()) {
            ExtrusionPath path(role, mm3_per_mm, width, height);
            path.polyline.points.reserve(poly.points.size() + 1);
            for (const Point &pt : poly.points)
                path.polyline.points.emplace_back(Point3(pt, 0));
            path.polyline.points.push_back(path.polyline.points.front());
            dst.emplace_back(new ExtrusionLoop(std::move(path)));
        }
    }
    loops.clear();
}

inline void extrusion_entities_append_loops_and_paths(ExtrusionEntitiesPtr &dst, Polylines &&polylines, ExtrusionRole role, double mm3_per_mm, float width, float height)
{
    dst.reserve(dst.size() + polylines.size());
    for (Polyline &polyline : polylines) {
        if (polyline.is_valid()) {
            if (polyline.is_closed()) {
                ExtrusionPath extrusion_path(role, mm3_per_mm, width, height);
                extrusion_path.polyline = Polyline3(std::move(polyline));
                dst.emplace_back(new ExtrusionLoop(std::move(extrusion_path)));
            } else {
                ExtrusionPath *extrusion_path = new ExtrusionPath(role, mm3_per_mm, width, height);
                extrusion_path->polyline      = Polyline3(std::move(polyline));
                dst.emplace_back(extrusion_path);
            }
        }
    }
    polylines.clear();
}

}

#endif
