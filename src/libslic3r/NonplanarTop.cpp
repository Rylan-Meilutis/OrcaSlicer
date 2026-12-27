// Adapted from Unlayered3D/Unlayered-Slicer, revision
// 0eb63cfa46c84bd01143cb78c9557384b6a6dff7 (AGPL-3.0).
// UNLAYERED_MOD: nonplanar layers -- curved top shells. See NonplanarTop.hpp for the overview.
//
// Design notes (why it is done this way):
//  * Shell paths are prepared at slice time. Only their covered replacement
//    footprints are removed from planar slices, before walls and infill are
//    generated. A transactional clearance rejection restores every old slice.
//  * Walls: inside a patch footprint every extrusion in the top T is removed, walls included, and
//    each curved layer carries its own edge loop half a bead inside the footprint. Where the patch
//    reaches the object's outer wall those loops ARE the top of the wall, following the surface, so
//    nothing sticks up through the skin and there is no gap; where the patch ends inside the top
//    (steeper area around it) the loop is the seam against the planar stairs.
//  * The planar layers keep material at (x,y) while their top is at most S - T + h/2, so the first
//    curved layer sits on a gap between h/2 and 3h/2, using nominal flow.
//  * Shell paths go into the HIGHEST layer that intersects the patch, so nothing printed later is
//    under them; their Z offsets are relative to that layer's print_z.

#include "NonplanarTop.hpp"
#include "NonplanarTopSlice.hpp"
#include "NonplanarCollision.hpp"
#include "NonplanarClearanceGrid.hpp"

#include "ClipperUtils.hpp"
#include "Config.hpp"
#include "BoundingBox.hpp"
#include "CutPlaneSegmentation.hpp"
#include "ExPolygon.hpp"
#include "Exception.hpp"
#include "ExtrusionEntity.hpp"
#include "ExtrusionEntityCollection.hpp"
#include "Fill/FillBase.hpp"
#include "Flow.hpp"
#include "Geometry.hpp"
#include "GCode/NonplanarService.hpp"
#include "GCode/ToolOrdering.hpp"
#include "PrintBase.hpp"
#include "Layer.hpp"
#include "Line.hpp"
#include "MinAreaBoundingBox.hpp"
#include "Model.hpp"
#include "NonplanarSurface.hpp"
#include "NonplanarGantryGeometry.hpp"
#include "NonplanarPathScheduling.hpp"
#include "NonplanarSelfClearance.hpp"
#include "GCodeWriter.hpp"
#include "Print.hpp"
#include "PrintConfig.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "Polyline.hpp"
#include "SequentialGantryGeometry.hpp"
#include "Slicing.hpp"
#include "SLA/IndexedMesh.hpp"
#include "Support/SupportFin.hpp"
#include "Surface.hpp"
#include "SurfaceCollection.hpp"
#include "TriangleMesh.hpp"
#include "TriangleMeshSlicer.hpp"
#include "TriangleSelector.hpp"
#include "libslic3r.h"

#include <boost/log/trivial.hpp>
#include <Eigen/Core>
#include <tbb/parallel_for.h>

#include <atomic>
#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <math.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <ratio>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Slic3r {

void (*nonplanar_top_band_test_hook)() = nullptr;

namespace {

constexpr double kFlatSlopeDeg = 0.5;   // a max angle below this is "planar only"
constexpr double kMinimumBandRiseLayers = 2.;
constexpr double kMinimumPatchRiseLayers = 0.75;
constexpr double kMinimumPatchArea = 2.; // mm²
constexpr double kHostRoundingLayers = 1.;
constexpr double kResample     = 0.15;  // mm between lifted samples
constexpr double kCollinearTol = 0.005; // mm, collinear merge of lifted samples
constexpr double kFlowStep     = 0.03;  // a new first-layer piece when flow drifts by this much

struct Params
{
    const PrintRegionConfig *region = nullptr; // the first region that enables the feature
    double h          = 0.2;  // nominal layer height
    int    n          = 1;    // curved layers
    double T          = 0.2;  // shell depth = n * h
    double max_angle  = 12.;  // effective, degrees
    double max_height = 5.;
    double env_tan    = 1.;   // tan of the head envelope's smallest side angle (45 deg if unknown)
    double env_reach  = 40.;  // envelope radius, mm
    double tip_r      = 0.5;  // radius of the nozzle's flat tip face, mm
    bool   hold_back  = false; // nonplanar_hold_back: islands next to a top print after its shell
    // UNLAYERED_MOD -- a tilted slice frame (cut-plane chunk, layer rotation): the upright nozzle is `tilt` degrees off the
    // frame's Z, leaning toward `lean` (unit, frame XY). Slopes are measured against `up`, and every limit that checks a
    // rise in one direction takes it there: limit - tilt * (direction . lean), so it is tighter leaning toward the nozzle's
    // tilt and looser away from it. tilt 0 is the old symmetric behaviour exactly.
    Vec3d  up         = Vec3d::UnitZ();
    Vec2d  lean       = Vec2d::Zero();
    double tilt       = 0.;
    double env_deg    = 45.;  // the head envelope's smallest side angle, degrees
    // tan of `base_deg` for a rise toward (dx, dy) (any length; zero = the plain base)
    double tan_dir(double base_deg, double dx, double dy) const {
        const double len = std::hypot(dx, dy);
        const double a   = len > 0. && tilt > 0. ? base_deg - tilt * (dx * lean.x() + dy * lean.y()) / len : base_deg;
        return std::tan(std::clamp(a, 0.5, 89.) * M_PI / 180.);
    }
};

struct Cell
{
    float s     = 0.f;  // top surface Z, print frame
    float slope = 90.f; // degrees
    bool  hit   = false;
    bool  ok    = false; // eligible: printable curved
    int   patch = -1;
    // Lowest curved layer printed over this cell (0 = the whole shell). Near the edge of a patch
    // the deeper curved layers would put the nozzle tip below the planar material next to it, so
    // there the shell gets thinner and the planar layers reach correspondingly higher: a ramp.
    int   kmin  = 0;
    int   first_allowed = 0; // exact sweep excluded the deeper courses here
    // kmin for clipping the planar layers: the smallest kmin within one cell (about half a bead),
    // so the outer half of a curved layer's edge bead never overhangs a planar step left higher.
    int   kclip = 0;
    // Why a cell is not curved (debug map): 0 curved, 1 no surface, 2 cut face, 3 too steep, 4 too thin,
    // 5 patch flatter than a layer, 6 deeper than max height, 7 head clearance, 8 foot of a cliff.
    uint8_t why = 1;
    // 0.1.9: a cell is one top surface of one grid column (a node). A column has one node per up-facing surface
    // its down-ray meets (a deck under a roof is the second node of its column), topmost first.
    int     col   = 0;     // column index j * nx + i
    int     level = 0;     // 0 = the topmost surface of the column
    float   bot   = 0.f;   // print frame: bottom of the material span under this top (next down-facing surface)
    int     band  = 0;     // a top taller than the max height is split into height bands; patches never cross bands
    // Curved layers k < kmax are printed with this node's own top; the ones above by the next band (a shingled seam
    // between two height bands, see cov_of in np_build). n everywhere else.
    int     kmax  = 0;
};

struct Grid
{
    double x0 = 0, y0 = 0, g = 0.25; // mm, cell centres at x0 + i*g
    int    nx = 0, ny = 0;
    std::vector<Cell> cells;         // nodes, grouped by column, topmost first
    std::vector<int>  head, cnt;     // per column: first node, node count
    double cx(int i) const { return x0 + i * g; }
    double cy(int j) const { return y0 + j * g; }
    int    ncols() const { return nx * ny; }
    int    ci(const Cell &c) const { return c.col % nx; }
    int    cj(const Cell &c) const { return c.col / nx; }
    // Nodes of column (i, j): [first, last)
    int    first(int i, int j) const { return head[size_t(j) * nx + i]; }
    int    last(int i, int j) const { return head[size_t(j) * nx + i] + cnt[size_t(j) * nx + i]; }
    bool   inside(int i, int j) const { return i >= 0 && i < nx && j >= 0 && j < ny; }
};

struct FinishingAxis
{
    double span; // radians along the nearly level direction
    bool crown;  // opposite slopes rising toward a common ridge
    bool shallow; // typical rise under the tip fits the lowest toolhead band
    double bias; // mean / RMS transverse slope, positive toward the crest
};

// The last native slice plane defines where the crest begins. Ramp up
// from its retained terraces, not a copy of the whole surface offset
// downwards. The buried passes share the same rim so neither starts on
// an unsupported step. The exposed pass preserves the modeled surface.
struct GradedCrown
{
    double top, h;
    int count;

    double edge(int depth = 1) const { return top - (depth - .5) * h; }

    double lift(double surface, int depth) const
    {
        if (depth == 0) return surface;
        // The crest can stand up to h above the last slice plane. Split
        // 40% of that relief across the interior. This keeps the gap over
        // the upper ramp within 0.5..1.1 h without moving the outside.
        const double rise = std::max(0., surface - edge());
        return top - depth * h + (depth == 1 ? .4 : .2) * rise;
    }

    double thickness(double z, int depth, int below) const
    {
        if (depth == 0)
            return below == 1 ? z - lift(z, 1) : z - (top - below * h);
        const double rise = z - (top - depth * h);
        // With two buried passes the earlier one took half this rise.
        return h + (depth == 1 && count == 3 ? .5 : 1.) * rise;
    }
};

// Integrate the rounded-rectangle area over the linear change in gap.
static double curved_bead_ratio(double h, double width, double a, double b)
{
    constexpr double correction = 1. - PI * .25;
    const double area = .5 * (a + b) * width - correction * (a * a + a * b + b * b) / 3.;
    return area / (h * (width - correction * h));
}

struct Patch
{
    std::vector<int> cells;      // node indices
    double smin = 0, smax = 0;   // print frame
    int    host = -1;            // layer index the shell is printed in
    int    native_host = -1;     // last layer containing material this shell may replace
    double host_ref = 0;         // max(host print_z, smax): the highest material when the shell prints
    ExPolygons footprint;        // of the top curved layer
    std::vector<ExPolygons> layer_footprint; // per curved layer k (cells with kmin <= k)
    ExPolygons fp0;              // the footprint before a shingled seam moved layers between bands (the clip's zone)
    ExPolygons outer;            // everything any curved layer of this top covers (walls run along its edge)
    std::vector<ExPolygons> handoff; // per curved layer k: where the neighbouring band prints layer k instead
    double     smin_lift = 0;    // lowest surface under any of its curved paths
    ExPolygons real;             // the top's real outline (slices of the highest layers under it, near its cells)
    std::optional<FinishingAxis> axis;
};

// Identify the span independently of bed rotation. A one-way ramp prefers
// strokes along it to avoid frequent restarts. A crown instead benefits from
// following the short section up and over its crest.
// This proposes a fill direction only; the normal mesh lift, metering and
// clearance checks still apply to every path.
std::optional<FinishingAxis> finishing_axis(const Grid &grid, const Patch &patch, const ExPolygons &tiles, double reach, double contact_limit)
{
    double xx = 0., xy = 0., yy = 0.;
    Vec2d slopes = Vec2d::Zero(), positions = Vec2d::Zero();
    double ix = 0., iy_jx = 0., jy = 0.;
    size_t samples = 0;
    for (int u : patch.cells) {
        const Cell &c = grid.cells[u];
        const int i = grid.ci(c), j = grid.cj(c);
        if (!c.ok || i == 0 || j == 0 || i + 1 >= grid.nx || j + 1 >= grid.ny)
            continue;
        const auto surface = [&](int x, int y) -> const Cell * {
            for (int v = grid.first(x, y); v < grid.last(x, y); ++v)
                if (grid.cells[v].ok && grid.cells[v].patch == c.patch)
                    return &grid.cells[v];
            return nullptr;
        };
        const Cell *left = surface(i - 1, j), *right = surface(i + 1, j);
        const Cell *down = surface(i, j - 1), *up = surface(i, j + 1);
        if (!left || !right || !up || !down)
            continue;
        const double dx = (right->s - left->s) / (2. * grid.g), dy = (up->s - down->s) / (2. * grid.g);
        xx += dx * dx;
        xy += dx * dy;
        yy += dy * dy;
        slopes += Vec2d(dx, dy);
        positions += Vec2d(i, j);
        ix += i * dx;
        iy_jx += i * dy + j * dx;
        jy += j * dy;
        ++samples;
    }
    if (samples == 0 || tiles.empty())
        return std::nullopt;
    const double spread = std::hypot(xx - yy, 2. * xy);
    const double across_rise = .5 * (xx + yy + spread), along_rise = .5 * (xx + yy - spread);
    // Test the rise across the sweep, not along a printer axis: rotating
    // a wing on the plate must not disable smoothing. Require an almost
    // level span with at least tenfold less RMS rise.
    if (across_rise <= samples * sqr(EPSILON) || along_rise > .01 * across_rise)
        return std::nullopt;
    const double tangent = .5 * std::atan2(2. * xy, xx - yy) + .5 * M_PI;
    const Vec2d along(std::cos(tangent), std::sin(tangent)), across(-along.y(), along.x());
    BoundingBoxf bounds;
    for (const ExPolygon &outline : tiles)
        for (const Point &pt : outline.contour.points)
            bounds.merge(Vec2d(along.dot(pt.cast<double>()), across.dot(pt.cast<double>())));
    if (bounds.size().x() < 4. * bounds.size().y())
        return std::nullopt;
    // On a crown the mean chordwise slope is small compared with its RMS
    // value, and decreases across the chord. The covariance distinguishes
    // a crest from a trough, independent of rotation and grid origin.
    const double sum = across.dot(slopes);
    const double covariance = ix * sqr(across.x()) + iy_jx * across.x() * across.y() +
                              jy * sqr(across.y()) - across.dot(positions) * sum / samples;
    const bool crown = sqr(sum) < .4 * samples * across_rise && covariance < 0.;
    // Only override an ordinary one-way slope if crossing it would
    // exceed contact tolerance. A shallow crown benefits from crossing.
    const bool shallow = across_rise * sqr(reach) <= samples * sqr(contact_limit);
    if (!crown && shallow)
        return std::nullopt;
    return FinishingAxis{tangent, crown, shallow, sum / std::sqrt(across_rise * samples)};
}

// On a swept surface the angle cutoff can jump back and forth by a bead
// between neighbouring triangles. Open the eligible contour with a short
// ellipse aligned to the span, then intersect with the original: this
// trims isolated teeth without extending the shell into a rejected area.
// Do this before reaching the sliced outline and assigning planar material.
void trim_swept_steps(ExPolygons &tiles, double axis, double pitch)
{
    constexpr double stretch = 10.; // one grid pitch across, ten along the span
    for (ExPolygon &tile : tiles) {
        ExPolygon local(tile.contour);
        local.rotate(-axis);
        local.scale(1. / stretch, 1.);
        ExPolygons opened = opening_ex(ExPolygons{std::move(local)}, float(scale_(pitch)), jtRound, scale_(.02 * pitch));
        if (opened.size() != 1) continue;
        opened.front().scale(stretch, 1.);
        opened.front().rotate(axis);
        ExPolygons kept = intersection_ex(ExPolygons{tile}, opened);
        // Do not split the skin, change its holes or spend substantial
        // coverage rounding the ends of an already smooth patch.
        if (kept.size() == 1 && kept.front().holes.size() == tile.holes.size() &&
            kept.front().area() >= .92 * tile.area() && kept.front().contour.length() < .98 * tile.contour.length())
            tile = std::move(kept.front());
    }
}

// Fit a pair of slowly varying rails to a long crest. Both ends of each
// interval are constrained by its inward-most edge, then the final polygon
// is clipped to the original. End caps and genuine cutouts stay protected.
void trim_crown_border(ExPolygon &tile, double span, double pitch)
{
    if (!tile.holes.empty()) return;
    ExPolygon local(tile);
    local.rotate(-span);
    const BoundingBox box = get_extents(local);
    const auto size = box.size();
    if (size.x() < 4. * size.y() || size.y() < scale_(6. * pitch)) return;
    const int count = std::clamp(int(std::ceil(double(size.x()) / size.y())), 4, 96);
    const double dx = double(size.x()) / count;
    std::vector<coord_t> lo(count + 1, box.min.y()), hi(count + 1, box.max.y());
    const coord_t middle = box.center().y();
    for (const Point &pt : local.contour.points) {
        const double x = pt.x() - box.min.x();
        if (std::min(x, size.x() - x) < scale_(2. * pitch)) continue;
        const int i = std::min(count - 1, int(x / dx));
        for (int k : {i, i + 1}) {
            if (pt.y() <= middle)
                lo[k] = std::max(lo[k], pt.y());
            else
                hi[k] = std::min(hi[k], pt.y());
        }
    }
    const auto relax = [count](std::vector<coord_t> &rail, bool lower) {
        for (int pass = 0; pass < 3; ++pass) {
            const auto previous = rail;
            for (int i = 1; i < count; ++i) {
                const auto avg = coord_t(.5 * previous[i - 1] + .5 * previous[i + 1]);
                rail[i] = lower ? std::max(rail[i], avg) : std::min(rail[i], avg);
            }
        }
    };
    relax(lo, true);
    relax(hi, false);
    Polygon strip;
    strip.points.reserve(2 * (count + 1));
    for (int i = 0; i <= count; ++i) {
        if (lo[i] >= hi[i]) return;
        strip.points.emplace_back(box.min.x() + coord_t(std::round(i * dx)), lo[i]);
    }
    for (int i = count; i >= 0; --i)
        strip.points.emplace_back(strip.points[i].x(), hi[i]);
    strip.rotate(span);
    ExPolygons kept = intersection_ex(ExPolygons{tile}, ExPolygons{ExPolygon(strip)});
    if (kept.size() == 1 && kept.front().holes.empty() && kept.front().area() >= .90 * tile.area() &&
        kept.front().contour.length() < tile.contour.length())
        tile = std::move(kept.front());
}

struct CrownRails
{
    ExPolygons chord; // inner rails replaced by chordwise fill
    ExPolygons flank; // extra rail on the steep side of an asymmetric crest
};

// The seam between the curved skin and the planar roof is not a physical
// wall. Keep the full wall count at the ends and anywhere the footprint
// reaches the actual sliced boundary. Adjust only the interior span.
CrownRails crown_rails(const Patch &p, float fill_inset, coord_t spacing, coord_t wall)
{
    if (!p.axis || !p.axis->crown || p.footprint.size() != 1 || !p.footprint.front().holes.empty())
        return {};
    const double span = p.axis->span;
    BoundingBox window = get_extents_rotated(p.footprint.front().contour, -span);
    const coord_t middle = window.center().x(), length = window.size().x();
    for (const ExPolygon &rim : diff_ex(p.footprint, offset_ex(p.real, -float(wall)))) {
        const BoundingBox edge = get_extents_rotated(rim.contour, -span);
        if (edge.max.x() < middle)
            window.min.x() = std::max(window.min.x(), edge.max.x());
        else if (edge.min.x() > middle)
            window.max.x() = std::min(window.max.x(), edge.min.x());
        else
            return {};
    }
    const coord_t guard = coord_t(fill_inset + spacing);
    window.min.x() += guard;
    window.max.x() -= guard;
    if (window.max.x() - window.min.x() < .5 * length) return {};
    window.min.y() -= wall;
    window.max.y() += wall;
    Polygon mask = window.polygon();
    mask.rotate(span);
    if (p.axis->shallow)
        return {{ExPolygon(std::move(mask))}, {}};

    // Crossing a steep flank takes many short height bands. If one side
    // dominates, shift one rail from the gentle side to the steeper side,
    // keeping the chord width while bringing the fill nearer the crest.
    BoundingBox lo = get_extents_rotated(mask, -span), hi = lo;
    if (std::abs(p.axis->bias) < .12 || lo.size().y() < 4. * fill_inset)
        return {};
    lo.max.y() = hi.min.y() = lo.center().y();
    Polygon left = lo.polygon(), right = hi.polygon();
    left.rotate(span);
    right.rotate(span);
    if (p.axis->bias > 0.) std::swap(left, right);
    return {{ExPolygon(std::move(left))}, {ExPolygon(std::move(right))}};
}

// A clearance cut can leave a row of narrow teeth. Each curved wall and
// the neighbouring native walls would repeat all of them. Measure these
// notches at the width of the wall band; a closing is only a reference,
// never a source of extra printable area. Keep an inward-rounded core if
// there is room for the walls and fill. Otherwise retain the planar roof.
bool trim_finishing_notches(ExPolygons &tiles, float outer_inset, float inset)
{
    const double tolerance = .02 * inset;
    bool changed = false;
    for (ExPolygon &tile : tiles) {
        if (tile.contour.points.size() < 6)
            continue;
        // A thin neck can be connected in the cell mask and even after
        // adding gap fill, but still break the outer wall into tiny loops.
        // Measure the actual wall centreline before deciding on a trim.
        if (offset_ex(tile, -outer_inset).size() <= 1) {
            if (!tile.holes.empty()) continue;
            const ExPolygons closed = closing_ex(ExPolygons{tile}, inset, jtRound, tolerance);
            if (closed.size() != 1 || tile.contour.length() <= 1.10 * closed.front().contour.length())
                continue;
        }
        // The inset still has scallops between successive notches. Flatten
        // those before growing the walls back. Reserve the simplification
        // tolerance so clipping does not stamp the same teeth back in.
        changed = true;
        const float margin = .3f * inset;
        const ExPolygons interior = offset_ex(ExPolygons{tile}, -inset, jtRound, tolerance);
        const ExPolygons opened = offset_ex(expolygons_simplify(interior, margin), inset - margin, jtRound, tolerance);
        ExPolygons core = intersection_ex(ExPolygons{tile}, opened);
        if (core.size() != 1 || !core.front().holes.empty() || core.front().area() < .6 * tile.area() ||
            offset_ex(core, -outer_inset).size() != 1)
            tile.clear();
        else
            tile = std::move(core.front());
    }
    if (changed)
        tiles.erase(std::remove_if(tiles.begin(), tiles.end(), [](const ExPolygon &e) { return e.empty(); }), tiles.end());
    return changed;
}

// Top envelope from above, in mesh coordinates, bounded by a segment's ceilings.
struct Surface3
{
    const sla::IndexedMesh                    &mesh;
    const std::vector<Layer::ContourZCeiling> &ceilings;
    double top;    // ray origin Z, mesh frame
    double ground; // mesh.ground_level()
    double zmin;   // object_print_z_min: print = mesh - ground + zmin

    struct Hit { bool hit = false; bool cut = false; double z = 0; Vec3d n = Vec3d::UnitZ(); double floor = -1e9; };

    Hit down(double x, double y) const
    {
        Hit r;
        sla::IndexedMesh::hit_result h = mesh.query_ray_hit(Vec3d(x, y, top), -Vec3d::UnitZ());
        // A ray exactly on a mesh edge can slip between the two facets; nudge it off the edge.
        if (! h.is_hit())
            h = mesh.query_ray_hit(Vec3d(x + 1.3e-4, y + 0.7e-4, top), -Vec3d::UnitZ());
        if (! h.is_hit())
            return r;
        r.hit = true;
        r.z   = top - h.distance();
        r.n   = h.normal();
        for (const Layer::ContourZCeiling &c : ceilings) {
            if (std::abs(c.normal.z()) < EPSILON)
                continue;
            const double zc = (c.offset - c.normal.x() * x - c.normal.y() * y) / c.normal.z();
            if (c.normal.z() > 0) {
                if (zc < r.z - 1e-4) { r.z = zc; r.n = c.normal; r.cut = true; }
            } else
                r.floor = std::max(r.floor, zc);
        }
        return r;
    }
    double to_print(double z_mesh) const { return z_mesh - ground + zmin; }
};

double slope_deg(const Vec3d &n, const Vec3d &up = Vec3d::UnitZ())
{
    const double len = n.norm();
    if (len < EPSILON)
        return 90.;
    return std::acos(std::clamp(n.dot(up) / len, -1., 1.)) * 180. / M_PI;
}

template<class Predicate>
ExPolygons cells_to_expolygons(const Grid &grid, const Predicate &pred, const std::vector<int> *columns = nullptr)
{
    // Row runs as rectangles, then one union. Rectangles are grown by a micron so neighbours merge.
    // A column is in when any of its nodes is.
    Polygons rects;
    const coord_t half = coord_t(scale_(grid.g * 0.5)) + 1000;
    int start = -1, last = -1;
    auto flush = [&] {
        if (start < 0) return;
        const int row = start / grid.nx;
        const coord_t xa = coord_t(scale_(grid.cx(start % grid.nx))) - half, xb = coord_t(scale_(grid.cx(last % grid.nx))) + half;
        const coord_t ya = coord_t(scale_(grid.cy(row))) - half, yb = coord_t(scale_(grid.cy(row))) + half;
        rects.emplace_back(Points{Point(xa, ya), Point(xb, ya), Point(xb, yb), Point(xa, yb)});
    };
    auto visit = [&](int col) {
        for (int u = grid.head[col]; u < grid.head[col] + grid.cnt[col]; ++u) {
            if (!pred(grid.cells[u])) continue;
            if (start < 0 || col != last + 1 || col % grid.nx == 0) {
                flush();
                start = col;
            }
            last = col;
            break;
        }
    };
    if (columns)
        for (int col : *columns) visit(col);
    else
        for (int col = 0; col < grid.ncols(); ++col) visit(col);
    flush();
    return union_ex(rects);
}

// Trace the boundary halfway between accepted and rejected cell centres. At
// 45 degrees the corners of a run of grid steps are 0.71 pitches apart in
// the normal direction: simplifying the rectangle union alone kept every
// step and copied it into all walls and the neighbouring planar slices.
// A one-cell edge is a step only when the edges either side continue in
// the same direction. Keep real corners, narrow fingers and turns intact.
void trace_patch_steps(Polygon &polygon, coord_t pitch)
{
    const Points &pts = polygon.points;
    const size_t n = pts.size();
    if (n < 6)
        return;
    const coord_t half = pitch / 2;
    const auto one_cell = [&](const Point &a, const Point &b) {
        // Row rectangles overlap by two microns.
        return std::max(std::abs(b.x() - a.x()), std::abs(b.y() - a.y())) < pitch + half;
    };
    const auto continues = [&](size_t i) {
        const Point &a = pts[i], &b = pts[(i + 1) % n];
        const Point &prev = pts[(i + n - 1) % n], &next = pts[(i + 2) % n];
        return (a - prev).cast<double>().dot((next - b).cast<double>()) > 0.;
    };
    const auto is_step = [&](size_t i) { return one_cell(pts[i], pts[(i + 1) % n]) && continues(i); };
    Points trace;
    trace.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const Point &a = pts[i], &b = pts[(i + 1) % n];
        const bool prev_step = is_step((i + n - 1) % n), next_step = is_step((i + 1) % n);
        if (continues(i) && (one_cell(a, b) || (prev_step && next_step))) {
            // Also centre a longer tread between two steps in the same
            // direction, e.g. one rise per two cells on a 1:2 incline.
            trace.emplace_back(a + (b - a) / 2);
        } else if (one_cell(a, b)) {
            trace.push_back(a);
        } else {
            // A run longer than one cell needs only the first and last
            // crossing. Do not bevel either end unless it adjoins a step.
            const Point d(std::clamp(b.x() - a.x(), -half, half), std::clamp(b.y() - a.y(), -half, half));
            if (prev_step)
                trace.emplace_back(a + d);
            else
                trace.push_back(a);
            if (next_step)
                trace.emplace_back(b - d);
        }
    }
    polygon.points = std::move(trace);
}

// Grows `tiles` out to the outline where it is within `reach` of it, so the cell raster does not
// leave a strip of planar material along the wall.
ExPolygons reach_outline(const ExPolygons &tiles, const ExPolygons &outline, double reach)
{
    const float r = float(scale_(reach));
    const ExPolygons band = diff_ex(outline, offset_ex(outline, -r));
    ExPolygons grown = intersection_ex(offset_ex(tiles, r), band);
    append(grown, tiles);
    return intersection_ex(union_ex(grown), outline);
}

void collect_paths(const ExtrusionEntity *e, std::vector<const ExtrusionPath *> &out)
{
    if (const auto *c = dynamic_cast<const ExtrusionEntityCollection *>(e))
        for (const ExtrusionEntity *child : c->entities) collect_paths(child, out);
    else if (const auto *p = dynamic_cast<const ExtrusionPath *>(e))
        out.push_back(p);
    else if (const auto *mp = dynamic_cast<const ExtrusionMultiPath *>(e))
        for (const ExtrusionPath &p : mp->paths) out.push_back(&p);
    else if (const auto *lp = dynamic_cast<const ExtrusionLoop *>(e))
        for (const ExtrusionPath &p : lp->paths) out.push_back(&p);
}

bool is_shell(const ExtrusionEntity *e)
{
    if (const auto *c = dynamic_cast<const ExtrusionEntityCollection *>(e)) {
        if (c->entities.empty())
            return false;
        for (const ExtrusionEntity *x : c->entities)
            if (! is_shell(x)) return false;
        return true;
    }
    std::vector<const ExtrusionPath *> paths;
    collect_paths(e, paths);
    return ! paths.empty() && std::all_of(paths.begin(), paths.end(), [](const ExtrusionPath *p) { return p->nonplanar_shell; });
}

// Removes `cut` (scaled) from every extrusion under `e`, appending the result to `out`.
// Entities that do not touch `cut` are copied unchanged. Returns true if anything was cut.
bool clip_entity(const ExtrusionEntity *e, const ExPolygons &cut, const BoundingBox &cut_bb, ExtrusionEntityCollection &out)
{
    if (const auto *c = dynamic_cast<const ExtrusionEntityCollection *>(e)) {
        auto sub = std::make_unique<ExtrusionEntityCollection>();
        sub->no_sort = c->no_sort;
        bool changed = false;
        for (const ExtrusionEntity *x : c->entities)
            changed |= clip_entity(x, cut, cut_bb, *sub);
        if (! changed)
            out.append(*c);
        else if (! sub->entities.empty())
            out.entities.push_back(sub.release());
        return changed;
    }
    std::vector<const ExtrusionPath *> paths;
    collect_paths(e, paths);
    if (paths.empty()) {
        out.append(*e);
        return false;
    }
    BoundingBox bb;
    for (const ExtrusionPath *p : paths)
        for (const Point3 &pt : p->polyline.points) bb.merge(Point(pt.x(), pt.y()));
    bool touches = bb.defined && bb.overlap(cut_bb);
    if (touches)
        touches = std::any_of(paths.begin(), paths.end(), [&cut](const ExtrusionPath *p) {
            return ! intersection_pl(Polylines{ p->polyline.to_polyline() }, cut).empty();
        });
    if (! touches) {
        out.append(*e);
        return false;
    }
    for (const ExtrusionPath *p : paths) {
        Polylines kept = diff_pl(Polylines{ p->polyline.to_polyline() }, cut);
        for (Polyline &pl : kept) {
            // Slivers left by the cut (shorter than ~2 beads) are not worth printing and would stand in
            // the way of the curved layers printed later over the same spot.
            if (pl.points.size() < 2 || pl.length() < scale_(0.8))
                continue;
            out.entities.push_back(new ExtrusionPath(Polyline3(pl), *p));
        }
    }
    return true;
}

// Largest layer print_z <= z (the planar top under a point), or -1 if none.
double planar_top_below(const std::vector<double> &print_zs, double z)
{
    auto it = std::upper_bound(print_zs.begin(), print_zs.end(), z + 1e-6);
    return it == print_zs.begin() ? -1. : *(it - 1);
}

// Curved shells built at slice time (with the slice-level clip), put into the fills by make_nonplanar_top() after
// infill. Keyed by the PrintObject; valid while its layers are the ones they were built for.
struct CurvedDomain
{
    ExPolygons footprint;
    double min_z, max_z;
    size_t layer;
    int first_allowed = std::numeric_limits<int>::max();
};

struct NpCached
{
    double exclusion_padding = 0.;
    double service_floor = 0.;
    double service_handoff_z = 0.;
    unsigned service_tool = 0;
    std::vector<double> service_hosts;
    int curved_layers = 0;
    // Number of nested courses, including the skin. Only the skin
    // extends over the entire footprint used for solid layer counting.
    int graded_courses = 0;
    bool taper_rejected_courses = false;
    struct Shell { size_t layer; size_t region; std::unique_ptr<ExtrusionEntityCollection> shell; };
    std::vector<Shell>   shells;
    std::vector<CurvedDomain> domains;
    // Path allocations remain stable when their owning collections merge or
    // move. Ownership must not be inferred from a clipped endpoint's XY.
    struct Origin { size_t domain; int course; };
    std::unordered_map<const ExtrusionPath *, Origin> path_domains;
    std::vector<const Layer *> layers;
    std::vector<ExPolygons>    cut; // per layer: what the slice-level clip took away (the shells' band)
    std::vector<std::map<size_t, ExPolygons>> transition_corridors;
    std::vector<ExPolygons> transition_sections;
    ExPolygons                 cover; // what the top curved layers cover (their beads, closed)
    float                      fill_inset = 0.f; // scaled wall band for single-region coverage comparisons
    std::vector<ExPolygons>    held_under; // per layer: where it stands on a held island printed with a shell (not the clipped layer below)
    std::vector<ExPolygons>    held_above; // per layer: held islands on the layer above (printed later), so not a real top here
    std::shared_ptr<const NonplanarZaaLimits> zaa; // Z contouring limits beside the shells
};

// Shell material per 0.1 mm cell, already grown by the nozzle's reach: (host layer, highest z) pairs.
class NpZaaMap final : public NonplanarZaaLimits
{
public:
    double x0 = 0, y0 = 0, cell = 0.1;
    int    nx = 0, ny = 0;
    std::vector<std::vector<std::pair<int, float>>> v;
    // Per cell directly under a shell bead (half its width, no nozzle reach): (host layer, lowest bead z). The band's
    // bottom there is that bead's z less one layer: S - T where all n curved layers are printed.
    std::vector<std::vector<std::pair<int, float>>> band;
    double layer_h = 0.2;

    bool band_bottom(size_t layer_id, double x, double y, double &z) const override
    {
        const int i = int(std::floor((x - x0) / cell)), j = int(std::floor((y - y0) / cell));
        if (i < 0 || j < 0 || i >= nx || j >= ny)
            return false;
        bool found = false;
        z = 1e30;
        for (const auto &[l, zl] : band[size_t(j) * nx + i])
            if (size_t(l) >= layer_id) {
                z     = std::min(z, double(zl) - layer_h);
                found = true;
            }
        return found;
    }

    bool query(size_t layer_id, double print_z, double x, double y, double &z_floor, bool &no_raise) const override
    {
        const int i = int(std::floor((x - x0) / cell)), j = int(std::floor((y - y0) / cell));
        if (i < 0 || j < 0 || i >= nx || j >= ny)
            return false;
        const auto &e = v[size_t(j) * nx + i];
        if (e.empty())
            return false;
        z_floor  = -1e30;
        no_raise = false;
        for (const auto &[l, z] : e) {
            if (size_t(l) < layer_id)
                z_floor = std::max(z_floor, double(z));
            else if (double(z) <= print_z + 0.5)
                no_raise = true;
        }
        return true;
    }
};

std::shared_ptr<const NonplanarZaaLimits> np_build_zaa(const PrintObject &object, const NpCached &c)
{
    const PrintConfig &pc     = object.print()->config();
    struct S { double x, y, z, r, bead_radius; int l; };
    std::vector<S> samples;
    for (const NpCached::Shell &sh : c.shells) {
        if (sh.layer >= object.layers().size()) continue;
        const double nozzle = nozzle_diameter_for_filament(pc,
            object.layers()[sh.layer]->regions()[sh.region]->region().config().top_surface_filament_id.value,
            object.print()->filament_map_assigns_tools());
        const double pz = object.layers()[sh.layer]->print_z;
        std::function<void(const ExtrusionEntity *)> visit = [&](const ExtrusionEntity *e) {
            if (const auto *cc = dynamic_cast<const ExtrusionEntityCollection *>(e)) { for (const ExtrusionEntity *x : cc->entities) visit(x); return; }
            std::vector<const ExtrusionPath *> paths;
            collect_paths(e, paths);
            for (const ExtrusionPath *p : paths) {
                // a bead's half width plus the nozzle's reach beyond its centre
                const double r = 0.5 * p->width + nozzle;
                const Points3 &pts = p->polyline.points;
                for (size_t i = 0; i + 1 < pts.size(); ++ i) {
                    const Vec3d a(unscale<double>(pts[i].x()), unscale<double>(pts[i].y()), pz + unscale<double>(pts[i].z()));
                    const Vec3d b(unscale<double>(pts[i + 1].x()), unscale<double>(pts[i + 1].y()), pz + unscale<double>(pts[i + 1].z()));
                    const int   ns = std::max(1, int(std::ceil((b - a).head<2>().norm() / 0.1)));
                    for (int s = 0; s <= ns; ++ s) {
                        const Vec3d q = a + (b - a) * (double(s) / ns);
                        samples.push_back({ q.x(), q.y(), q.z(), r, 0.5 * p->width, int(sh.layer) });
                    }
                }
            }
        };
        visit(sh.shell.get());
    }
    if (samples.empty())
        return nullptr;
    auto m = std::make_shared<NpZaaMap>();
    double xa = 1e30, ya = 1e30, xb = -1e30, yb = -1e30, rmax = 0;
    for (const S &s : samples) { xa = std::min(xa, s.x); ya = std::min(ya, s.y); xb = std::max(xb, s.x); yb = std::max(yb, s.y); rmax = std::max(rmax, s.r); }
    m->x0 = xa - rmax - m->cell;
    m->y0 = ya - rmax - m->cell;
    m->nx = int(std::ceil((xb - xa + 2. * rmax) / m->cell)) + 3;
    m->ny = int(std::ceil((yb - ya + 2. * rmax) / m->cell)) + 3;
    m->v.assign(size_t(m->nx) * m->ny, {});
    m->band.assign(size_t(m->nx) * m->ny, {});
    m->layer_h = object.config().layer_height.value;
    for (const S &s : samples) {
        const int ci = int(std::floor((s.x - m->x0) / m->cell)), cj = int(std::floor((s.y - m->y0) / m->cell));
        const int R  = int(std::ceil(s.r / m->cell));
        for (int dj = -R; dj <= R; ++ dj)
            for (int di = -R; di <= R; ++ di) {
                const int i = ci + di, j = cj + dj;
                if (i < 0 || j < 0 || i >= m->nx || j >= m->ny) continue;
                if (std::hypot(m->x0 + (i + 0.5) * m->cell - s.x, m->y0 + (j + 0.5) * m->cell - s.y) > s.r) continue;
                auto &e  = m->v[size_t(j) * m->nx + i];
                auto  it = std::find_if(e.begin(), e.end(), [&s](const std::pair<int, float> &q) { return q.first == s.l; });
                if (it == e.end()) e.emplace_back(s.l, float(s.z));
                else it->second = std::max(it->second, float(s.z));
            }
        // The band table: only under the bead itself.
        const double rb = s.bead_radius;
        const int    Rb = int(std::ceil(rb / m->cell));
        for (int dj = -Rb; dj <= Rb; ++ dj)
            for (int di = -Rb; di <= Rb; ++ di) {
                const int i = ci + di, j = cj + dj;
                if (i < 0 || j < 0 || i >= m->nx || j >= m->ny) continue;
                if (std::hypot(m->x0 + (i + 0.5) * m->cell - s.x, m->y0 + (j + 0.5) * m->cell - s.y) > rb) continue;
                auto &e  = m->band[size_t(j) * m->nx + i];
                auto  it = std::find_if(e.begin(), e.end(), [&s](const std::pair<int, float> &q) { return q.first == s.l; });
                if (it == e.end()) e.emplace_back(s.l, float(s.z));
                else it->second = std::min(it->second, float(s.z));
            }
    }
    return m;
}
std::mutex                                                          g_np_cache_mutex;
std::unordered_map<const PrintObject *, std::shared_ptr<NpCached>> g_np_cache;
std::unordered_map<const PrintObject *, NonplanarTopDiagnostic> g_np_diagnostics;

} // namespace

// The planar top shell's layer count (see nonplanar_layer_count).
static int planar_top_layer_count(const PrintRegionConfig &region, double layer_height)
{
    // PrintObject::discover_vertical_shells() keeps a layer solid while a
    // top surface is less than top_shell_layers layers OR less than top_shell_thickness above it, so the
    // count is the larger of the two (0.7 mm at 0.2 mm layers = 4 layers, not 3).
    int n = region.top_shell_layers.value;
    if (n > 0 && region.top_shell_thickness.value > 0. && layer_height > EPSILON)
        n = std::max(n, int(std::ceil(region.top_shell_thickness.value / layer_height - 1e-6)));
    return n;
}

bool orient_nonplanar_path_uphill(ExtrusionPath &path)
{
    const auto &points = path.polyline.points;
    if (!path.nonplanar_shell || points.size() < 2 ||
        (points.front().x() == points.back().x() && points.front().y() == points.back().y()) ||
        (!path.np_flow.empty() && path.np_flow.size() != points.size() - 1) ||
        points.back().z() >= points.front().z())
        return false;
    for (size_t i = 1; i < points.size(); ++i)
        if (points[i].z() > points[i-1].z()) return false;
    path.reverse();
    return true;
}

int nonplanar_layer_count(const PrintRegionConfig &region, double layer_height)
{
    if (region.nonplanar_layer_count.value > 0)
        return region.nonplanar_layer_count.value;
    // As many as the planar top shell: PrintObject::discover_vertical_shells() keeps a layer solid while a
    // top surface is less than top_shell_layers layers OR less than top_shell_thickness above it, so the
    // count is the larger of the two (0.7 mm at 0.2 mm layers = 4 layers, not 3).
    int n = region.top_shell_layers.value;
    if (n > 0 && region.top_shell_thickness.value > 0. && layer_height > EPSILON)
        n = std::max(n, int(std::ceil(region.top_shell_thickness.value / layer_height - 1e-6)));
    // The band splitter needs more than two layers of surface rise, in addition
    // to one layer of host-height rounding. Do not spend that entire reach on
    // curved shell thickness: the remaining top layers stay solid and planar.
    if (layer_height > EPSILON && std::isfinite(region.nonplanar_max_height.value)) {
        const double available_layers = region.nonplanar_max_height.value / layer_height -
                                        kMinimumBandRiseLayers - kHostRoundingLayers;
        const int depth_count = available_layers <= 1. ? 1 : int(std::ceil(available_layers - 1e-6)) - 1;
        n = std::min(n, depth_count);
    }
    return std::max(1, n);
}

// Internal solid planar layers directly under a shell: the planar top shell's layer count minus the curved layer count,
// never negative, so solid + curved layers make a normal top shell. Use the
// accepted cached count, including automatic clearance fallback, rather than
// recomputing the original count from unchanged process settings.
static int solid_layers_under_shell(const PrintObject &object, int curved_layers)
{
    const double h = object.config().layer_height.value;
    for (size_t r = 0; r < object.num_printing_regions(); ++ r) {
        const PrintRegionConfig &rc = object.printing_region(r).config();
        if (rc.nonplanar_layers.value)
            return h > EPSILON ? std::max(0, planar_top_layer_count(rc, h) - curved_layers) : 0;
    }
    return 0;
}

bool nonplanar_top_requested(const PrintObject &object)
{
    for (size_t r = 0; r < object.num_printing_regions(); ++ r)
        if (object.printing_region(r).config().nonplanar_layers.value)
            return true;
    return false;
}

static double support_tool_floor(const Print &print, const PrintObject *projected, double projected_return)
{
    const PrintConfig &pc = print.config();
    const auto objects = print.objects();
    if (pc.print_sequence != PrintSequence::ByLayer || pc.belt_printer.value ||
        nonplanar_bounded_service_requested(pc) ||
        std::none_of(objects.begin(), objects.end(),
            [](const PrintObject *object) { return nonplanar_top_requested(*object); }))
        return 0.;

    // These literal commands have firmware-owned paths even when their
    // parameters are templated. Never treat their endpoints as swept moves.
    // Other or dynamically constructed commands still get the final writer
    // check on the expanded script.
    const auto contains_opaque_change = [](std::string_view script) {
        while (!script.empty()) {
            const size_t next = script.find('\n');
            const auto line = script.substr(0, next);
            script.remove_prefix(next == script.npos ? script.size() : next + 1);
            const size_t start = line.find_first_not_of(" \t\r");
            if (start == line.npos) continue;
            const auto text = line.substr(start);
            const auto cmd = text.substr(0, text.find_first_of(" \t\r;"));
            if (cmd == "G27" || cmd == "G28" || cmd == "M600" ||
                (cmd.size() > 1 && cmd.front() == 'T' &&
                 ((cmd[1] >= '0' && cmd[1] <= '9') || cmd[1] == '{' || cmd[1] == '[')))
                return true;
        }
        return false;
    };
    if (!pc.change_filament_gcode.value.empty() &&
        !contains_opaque_change(pc.change_filament_gcode.value) &&
        std::none_of(pc.filament_start_gcode.values.begin(), pc.filament_start_gcode.values.end(), contains_opaque_change) &&
        std::none_of(pc.filament_end_gcode.values.begin(), pc.filament_end_gcode.values.end(), contains_opaque_change))
        return 0.;
    std::vector<unsigned int> tools;
    if (!projected) {
        tools = print.object_extruders();
    } else if (projected->num_printing_regions() != 0) {
        // The full pass in Print::apply has already proven that there is
        // only one body tool. Read its immutable region assignment, not
        // lazy volume-paint caches, while sibling objects may be slicing.
        PrintRegion::collect_object_printing_extruders(pc, projected->printing_region(0).config(), false, tools);
    }
    if (tools.empty() || (!projected && tools.size() != 1))
        return 0.; // Material-painted bodies need their own deposition schedule.
    const int body = int(tools.front()) + 1;
    double floor = projected_return;
    for (const PrintObject *object : objects) {
        const PrintObjectConfig &config = object->config();
        const bool other_base = config.support_filament.value > 0 && config.support_filament.value != body;
        const bool other_tip = config.support_interface_filament.value > 0 && config.support_interface_filament.value != body;
        const bool manual_interface = config.enable_support.value && config.support_type.value != stFinAuto && other_tip && config.support_interface_top_layers.value != 0;
        const bool other_fin = config.support_fin_filament.value > 0 ? config.support_fin_filament.value != body : other_base;
        const bool fin_paint = object != projected && other_fin && has_painted_support_fins(*object->model_object());
        const bool auto_fins = object != projected && other_fin && !fin_paint && PrintObject::has_auto_fins(config);
        if (!manual_interface && !fin_paint && !auto_fins) continue;
        // For a fixed model/base tool and a manual top interface, support
        // can only change to the interface tool under an enforcer. Other
        // cases cannot use this bound; the writer is still authoritative.
        if (object->cut_segment()) return 0.;
        if (manual_interface && (is_auto(config.support_type.value) || config.raft_layers.value != 0 ||
            config.enforce_support_layers.value != 0 || config.support_interface_bottom_layers.value != 0 ||
            config.support_filament.value != body))
            return 0.;
        const auto &params = object->slicing_parameters();
        double top = -1.;
        for (const ModelVolume *volume : object->model_object()->volumes) {
            const bool enforcer = manual_interface && volume->is_support_enforcer();
            const auto &paint = volume->supported_facets;
            const auto &states = paint.get_data().used_states;
            const auto painted = [&](EnforcerBlockerType state) {
                return size_t(state) < states.size() && states[size_t(state)];
            };
            const bool ordinary = manual_interface && volume->is_model_part() &&
                (painted(EnforcerBlockerType::ENFORCER) || painted(EnforcerBlockerType::NORMAL_SUPPORT) ||
                 painted(EnforcerBlockerType::TREE_SUPPORT));
            const bool fins = volume->is_model_part() && (auto_fins || (fin_paint && painted(EnforcerBlockerType::FIN_SUPPORT)));
            if (!enforcer && !ordinary && !fins) continue;
            const Transform3d placement = object->trafo_sliced() * volume->get_matrix();
            const auto &mesh = volume->mesh().its;
            auto consider = [&](const Vec3f &v) {
                top = std::max(top, placement.linear().row(2).dot(v.cast<double>()) + placement.translation().z());
            };
            if (enforcer || (fins && auto_fins)) {
                for (const Vec3f &v : mesh.vertices) consider(v);
            } else {
                // A stroke may occupy a tiny part of a tall triangle. Bound
                // only selected subfacets; blockers never request a tool.
                for (const auto state : { EnforcerBlockerType::ENFORCER, EnforcerBlockerType::NORMAL_SUPPORT,
                                          EnforcerBlockerType::TREE_SUPPORT, EnforcerBlockerType::FIN_SUPPORT }) {
                    if (!(state == EnforcerBlockerType::FIN_SUPPORT ? fins : ordinary) || !painted(state)) continue;
                    const auto selection = paint.get_facets(*volume, state);
                    for (const Vec3f &v : selection.vertices) consider(v);
                }
            }
        }
        if (top >= 0.) {
            // Include the first native course after the interface, which
            // may switch back to the model tool. Round up for adaptive layers.
            floor = std::max(floor, params.object_print_z_min +
                top * std::max(1., params.object_shrinkage_compensation_z) +
                std::max(config.layer_height.value, params.max_layer_height));
        }
    }
    return floor;
}

double nonplanar_manual_support_tool_floor(const Print &print)
{
    return support_tool_floor(print, nullptr, 0.);
}

static double configured_curved_angle(const PrintRegionConfig &region, const ConfigBase &printer)
{
    // This is a candidate limit, not a collision certificate. An infinite
    // plane touching every toolhead band rejects finite convex patches and
    // counts allowed nozzle-tip deposition contact as a collision. The raster
    // selector and actual native-bead/gantry sweeps below decide local safety.
    double limit = 30.;
    const double requested = region.nonplanar_max_angle.value;
    if (!std::isfinite(requested) || requested < 0.) return 0.;
    if (requested > 0.) limit = std::min(limit, requested);
    if (const auto *option = printer.option<ConfigOptionFloat>("nonplanar_virtual_max_angle"); option && option->value > 0.)
        limit = std::min(limit, option->value);
    return limit;
}

double nonplanar_effective_max_angle(const PrintRegionConfig &region, const ConfigBase &printer)
{
    // Eligibility is not a clearance certificate: the full geometry is checked
    // on the generated XYZ paths before their planar material is replaced.
    const auto gantry = load_nonplanar_gantry_geometry(printer);
    if (gantry.empty() || !gantry.validation_error().empty() || gantry.slices.front().height > EPSILON)
        return 0.;
    return configured_curved_angle(region, printer);
}

// UNLAYERED_MOD -- how far the slice frame is tilted from the world (degrees): a tilted cut-plane chunk or layer rotation.
// object_to_slice() is that frame's rotation times the object's own placement (object.trafo()), divided out here so a
// part merely rotated on the plate counts as 0. On a 3-axis or virtual 5-axis machine the nozzle stays upright in the
// world, i.e. this far off the frame's Z, so the nonplanar angle limits shrink by it (np_build).
static double np_frame_tilt_deg(const PrintObject &object)
{
    // A real rotary machine (AB / BC / AC, not virtual) turns the part or the head so the nozzle follows the chunk's build
    // direction: the clearance cone rotates with the frame, so there is no tilt to allow for (2026-11-02).
    const Eigen::Matrix3d frame = object.object_to_slice().linear() * object.trafo().linear().inverse();
    const double          cz    = std::clamp((frame * Vec3d::UnitZ()).normalized().z(), -1., 1.);
    return std::acos(cz) * 180. / M_PI;
}

// Analysis, eligibility, shells and the slice-level clip of one object (see nonplanar_top_clip_slices).
// `its` is the same mesh as `mesh` (slice frame), for slicing it at the shell's floor.
static NonplanarTopStats np_build(PrintObject &object, const sla::IndexedMesh &mesh, const indexed_triangle_set &its,
                                  const std::vector<Layer::ContourZCeiling> &ceilings, NpCached &out, std::string &skip,
                                  const std::vector<CurvedDomain> &rejected, int layer_count_override,
                                  Grid &sampled_grid, const CurvedTopProgress &progress, bool limit_tip_rise,
                                  const SequentialGantryGeometry &gantry, bool graded)
{
    const auto check_cancel = [&object] {
        if (object.print()->canceled()) throw CanceledException();
    };
    check_cancel();
    NonplanarTopStats stats;
    const auto t_begin = std::chrono::steady_clock::now();
    const LayerPtrs &layers = object.layers();
    const double support_tool_floor = out.service_floor;
    if (layers.size() < 2 || ! nonplanar_top_requested(object) || object.print()->config().spiral_mode.value)
        return stats;

    // ---- parameters (object level: the first region that asks for it)
    Params P;
    for (size_t r = 0; r < object.num_printing_regions(); ++ r)
        if (object.printing_region(r).config().nonplanar_layers.value) {
            P.region = &object.printing_region(r).config();
            break;
        }
    const PrintRegionConfig &rc = *P.region;
    const PrintConfig       &pc = object.print()->config();
    P.h = object.config().layer_height.value;
    if (P.h <= EPSILON)
        return stats;
    P.n          = layer_count_override > 0 ? layer_count_override : nonplanar_layer_count(rc, P.h);
    out.curved_layers = P.n;
    P.T          = P.n * P.h;
    // In a tilted frame the upright nozzle is `tilt` off the frame's Z: slopes are measured against it (P.up) and the
    // per-direction limits lean with it (Params::tan_dir).
    {
        // np_frame_tilt_deg() is 0 on a real rotary machine: there the cone follows the frame and nothing is skewed.
        if (np_frame_tilt_deg(object) > 1e-6) {
            const Eigen::Matrix3d frame = object.trafo_sliced().linear() * object.trafo().linear().inverse();
            P.up   = (frame * Vec3d::UnitZ()).normalized();
            P.tilt = std::acos(std::clamp(P.up.z(), -1., 1.)) * 180. / M_PI;
            const Vec2d xy(P.up.x(), P.up.y());
            P.lean = xy.norm() > 1e-12 ? Vec2d(xy / xy.norm()) : Vec2d::Zero();
        }
    }
    P.max_angle  = std::numeric_limits<double>::infinity(); // tightest enabled region wins
    P.max_height = rc.nonplanar_max_height.value;
    P.hold_back  = rc.nonplanar_hold_back.value;
    // Nominal contact-width estimate for the height-field prefilter. Final
    // clearance uses the actual configured nozzle/gantry geometry, not this estimate.
    double nozzle = 0.;
    out.taper_rejected_courses = P.tilt <= EPSILON;
    for (size_t r = 0; r < object.num_printing_regions(); ++r) {
        const auto &region = object.printing_region(r).config();
        if (!region.nonplanar_layers.value) continue;
        out.taper_rejected_courses &= region.nonplanar_max_angle.value == 0.;
        // The height field and band schedule are shared. Different material
        // regions may use their own flow/pattern, but must agree on band depth.
        const int region_count = layer_count_override > 0 &&
            (region.nonplanar_layer_count.value == 0 || object.num_printing_regions() == 1) ?
            layer_count_override : nonplanar_layer_count(region, P.h);
        if (region_count != P.n ||
            planar_top_layer_count(region, P.h) != planar_top_layer_count(rc, P.h)) {
            skip = "curved material regions require matching top-shell and curved-layer depths";
            return stats;
        }
        P.max_angle = std::min(P.max_angle, configured_curved_angle(region, pc));
        P.max_height = std::min(P.max_height, region.nonplanar_max_height.value);
        nozzle = std::max(nozzle, double(nozzle_diameter_for_filament(pc, region.top_surface_filament_id.value,
                                                                    object.print()->filament_map_assigns_tools())));
    }
    // Each retry uses the same validated mesh as the final candidate sweep.
    const NonplanarSelfClearance self_check(gantry);
    P.env_reach = gantry.maximum_xy_reach();
    P.tip_r = gantry.maximum_xy_reach(EPSILON);
    P.env_tan = nonplanar_clearance_cone_tangent(gantry, P.tip_r);
    P.env_deg = std::atan(P.env_tan) * 180. / M_PI;
    // Limit the rise across the flat tip to the foundation rounding.
    // For a conventional stack reserve another half-bead for a parallel
    // neighbour. The graded candidate has no parallel layer on the
    // flanks. Both are subject to the same full swept collision checks.
    if (limit_tip_rise && P.tip_r > EPSILON) {
        const double radius = P.tip_r + (graded ? 0. : .5 * nozzle);
        P.max_angle = std::min(P.max_angle, std::atan(0.5 * P.h / radius) * 180. / M_PI);
    }
    if (P.max_angle - P.tilt < kFlatSlopeDeg) {
        skip = "the toolhead model and configured angle leave no printable curved slope";
        return stats;
    }
    if (P.max_height < P.T + P.h) {
        skip = "the maximum curved surface depth is smaller than the curved shell thickness plus one layer; reduce the curved layer count or increase the maximum depth";
        return stats;
    }

    const double zmin = object.slicing_parameters().object_print_z_min;
    std::vector<double> print_zs;
    for (const Layer *l : layers) print_zs.push_back(l->print_z);
    const int first_safe_host = int(std::upper_bound(print_zs.begin(), print_zs.end(), support_tool_floor) - print_zs.begin());

    // ---- height field: every top surface of every column. The topmost one is cast exactly as in 0.1.8 (cut-plane
    // ceilings included); the ones under it (a deck under a roof, a slope under a shelf) come from all the hits of
    // the same down-ray. Each node knows the bottom of its material span, so the clearance analysis knows what is
    // printed when, and the clip only cuts a top's own material.
    BoundingBox obb;
    for (const Layer *l : layers)
        for (const ExPolygon &ex : l->lslices) obb.merge(get_extents(ex.contour));
    if (! obb.defined)
        return stats;
    const double area = unscale<double>(obb.size().x()) * unscale<double>(obb.size().y());
    Grid G;
    G.g  = std::max(0.25, std::sqrt(area / 4e6));
    // On the shallow-slope retry, cover the cell to its farthest corner
    // instead of retreating a full cell diagonal. Recheck every new edge.
    out.exclusion_padding = (limit_tip_rise ? 0.5 : 1.) * std::sqrt(2.) * G.g;
    G.x0 = unscale<double>(obb.min.x()) + 0.5 * G.g;
    G.y0 = unscale<double>(obb.min.y()) + 0.5 * G.g;
    G.nx = std::max(1, int(std::ceil(unscale<double>(obb.size().x()) / G.g)));
    G.ny = std::max(1, int(std::ceil(unscale<double>(obb.size().y()) / G.g)));

    double mesh_top = -std::numeric_limits<double>::max();
    for (const Vec3f &v : mesh.vertices()) mesh_top = std::max(mesh_top, double(v.z()));
    const Surface3 surf{ mesh, ceilings, mesh_top + 1., mesh.ground_level(), zmin };
    constexpr int kMaxLevels = 4;

    if (sampled_grid.nx == 0) {
        std::vector<std::vector<Cell>> colnodes(size_t(G.ncols()));
        tbb::parallel_for(tbb::blocked_range<int>(0, G.ny), [&](const tbb::blocked_range<int> &range) {
            check_cancel();
            for (int j = range.begin(); j < range.end(); ++ j)
                for (int i = 0; i < G.nx; ++ i) {
                    std::vector<Cell> &nodes = colnodes[size_t(j) * G.nx + i];
                    const Surface3::Hit h = surf.down(G.cx(i), G.cy(j));
                    if (! h.hit)
                        continue;
                    Cell c;
                    c.col   = j * G.nx + i;
                    c.hit   = true;
                    c.s     = float(surf.to_print(h.z));
                    c.slope = float(slope_deg(h.n, P.up));
                    c.why   = h.cut ? 2 : 3;
                    // The column's material spans, top down, from all hits of the down-ray with a winding count, so
                    // overlapping parts (several volumes of one object) count as their union: a top is where the count
                    // goes 0 -> 1 going down, a bottom where it goes back to 0.
                    struct Span { double top, bot, nz; Vec3d n; };
                    std::vector<Span> spans;
                    {
                        const std::vector<sla::IndexedMesh::hit_result> hits =
                            mesh.query_ray_hits(Vec3d(G.cx(i) + 1.3e-4, G.cy(j) + 0.7e-4, surf.top), -Vec3d::UnitZ());
                        int    depth = 0;
                        double last_t = -1.;
                        int    last_sign = 0;
                        for (const auto &hh : hits) {
                            if (! hh.is_hit()) continue;
                            const double nz   = hh.normal().z() / std::max(1e-12, hh.normal().norm());
                            const int    sign = nz > 1e-6 ? 1 : nz < -1e-6 ? -1 : 0;
                            if (sign == 0) continue;
                            if (sign == last_sign && std::abs(hh.distance() - last_t) < 1e-5) continue; // a shared edge, hit twice
                            last_t = hh.distance(); last_sign = sign;
                            const double z = surf.top - hh.distance();
                            if (sign > 0) {
                                if (depth == 0) spans.push_back({ z, surf.ground, nz, hh.normal().cast<double>() });
                                ++ depth;
                            } else if (depth > 0 && -- depth == 0)
                                spans.back().bot = z;
                        }
                    }
                    // Material under the topmost top: its span, or (no usable spans) the ray continues from just under it.
                    double thick;
                    if (! spans.empty() && std::abs(spans.front().top - h.z) < 1e-3)
                        thick = h.z - spans.front().bot;
                    else {
                        const sla::IndexedMesh::hit_result below = mesh.query_ray_hit(Vec3d(G.cx(i), G.cy(j), h.z - 1e-3), -Vec3d::UnitZ());
                        thick = below.is_hit() ? below.distance() + 1e-3 : h.z - surf.ground;
                    }
                    // Nothing under the bed is printed: a sunk object's top counts only its material above the plate
                    // (surf.ground is the plate in the slice frame), or its curved layers would reach below z 0.
                    const double floor = std::max(h.floor, surf.ground);
                    thick = std::min(thick, h.z - floor);
                    c.bot = float(surf.to_print(h.z - thick));
                    if (! h.cut && h.n.z() > 0. && c.slope <= P.max_angle) {
                        c.ok  = thick >= P.T + P.h - 1e-6;
                        c.why = c.ok ? 0 : 4;
                    }
                    nodes.push_back(c);
                    if (h.cut)
                        continue;
                    // Tops under the topmost one.
                    for (const Span &sp : spans) {
                        if (int(nodes.size()) >= kMaxLevels) break;
                        if (sp.top >= h.z - 0.05) continue;
                        if (sp.top < floor) break;
                        Cell u;
                        u.col   = c.col;
                        u.level = int(nodes.size());
                        u.hit   = true;
                        u.s     = float(surf.to_print(sp.top));
                        u.slope = float(slope_deg(sp.n, P.up));
                        u.bot   = float(surf.to_print(std::max(sp.bot, floor)));
                        u.why   = 3;
                        if (u.slope <= P.max_angle) {
                            u.ok  = sp.top - std::max(sp.bot, floor) >= P.T + P.h - 1e-6;
                            u.why = u.ok ? 0 : 4;
                        }
                        nodes.push_back(u);
                    }
                }
        });
        G.head.assign(size_t(G.ncols()), 0);
        G.cnt.assign(size_t(G.ncols()), 0);
        // (one reserve: append() reserves the exact size on every call, which is quadratic here; the coaster's
        // 130k columns took 74 s)
        size_t total = 0;
        for (const std::vector<Cell> &v : colnodes) total += v.size();
        G.cells.reserve(total);
        for (int c = 0; c < G.ncols(); ++ c) {
            G.head[c] = int(G.cells.size());
            G.cnt[c]  = int(colnodes[c].size());
            G.cells.insert(G.cells.end(), colnodes[c].begin(), colnodes[c].end());
        }
        for (Cell &c : G.cells) c.kmax = P.n;
        // Retries start from restored slices with the same mesh and thickness.
        // Cache the samples before exclusions and mutable clearance state.
        constexpr size_t max_sample_cache_bytes = 64 * 1024 * 1024;
        if (G.cells.size() * sizeof(Cell) + (G.head.size() + G.cnt.size()) * sizeof(int) <= max_sample_cache_bytes)
            sampled_grid = G;
    } else {
        G = sampled_grid;
    }
    if (!rejected.empty()) {
        // A failed course can create a jagged exclusion with thousands of
        // vertices. Restrict each query to the covered rows/columns. On long
        // rows remove only vertices with both adjacent edges strictly above
        // or below the row; exact point/border and hole predicates stay intact.
        std::vector<coord_t> grid_x(G.nx), grid_y(G.ny);
        for (int i = 0; i < G.nx; ++i) grid_x[i] = Point::new_scale(G.cx(i), 0.).x();
        for (int j = 0; j < G.ny; ++j) grid_y[j] = Point::new_scale(0., G.cy(j)).y();
        for (const CurvedDomain &domain : rejected)
            for (const ExPolygon &polygon : domain.footprint) {
                const BoundingBox bounds = get_extents(polygon.contour);
                const int left = int(std::lower_bound(grid_x.begin(), grid_x.end(), bounds.min.x()) - grid_x.begin());
                const int right = int(std::upper_bound(grid_x.begin(), grid_x.end(), bounds.max.x()) - grid_x.begin());
                const int bottom = int(std::lower_bound(grid_y.begin(), grid_y.end(), bounds.min.y()) - grid_y.begin());
                const int top = int(std::upper_bound(grid_y.begin(), grid_y.end(), bounds.max.y()) - grid_y.begin());
                ExPolygon reduced;
                for (int j = bottom; j < top; ++j) {
                    check_cancel();
                    const ExPolygon *mask = &polygon;
                    if (right - left >= 16 && (polygon.contour.points.size() >= 128 || !polygon.holes.empty())) {
                        const BoundingBox row(Point(bounds.min.x(), grid_y[j] - 1), Point(bounds.max.x(), grid_y[j] + 1));
                        ClipperUtils::clip_clipper_polygon_with_subject_bbox(polygon.contour, row, reduced.contour);
                        reduced.holes = ClipperUtils::clip_clipper_polygons_with_subject_bbox(polygon.holes, row);
                        mask = &reduced;
                    }
                    for (int i = left; i < right; ++i)
                        for (int u = G.first(i, j); u < G.last(i, j); ++u) {
                            Cell &cell = G.cells[u];
                            if (cell.ok && cell.s >= domain.min_z && cell.s <= domain.max_z &&
                                mask->contains(Point(grid_x[i], grid_y[j]))) {
                                if (domain.first_allowed < P.n)
                                    cell.first_allowed = std::max(cell.first_allowed, domain.first_allowed);
                                else {
                                    cell.ok = false;
                                    cell.why = 6;
                                }
                            }
                        }
                }
            }
    }
    const size_t NN = G.cells.size();
    const auto   t_grid = std::chrono::steady_clock::now();
    // Hold-back islands (see the passes around the patch loop): per column, the highest printed point of material that is not a
    // top's while the top that holds it (host_ref colcap_ref and earlier) prints. +inf where nothing is held.
    std::vector<float> colcap(size_t(G.ncols()), 1e30f), colcap_ref(size_t(G.ncols()), -1e30f);
    // The node of column (i, j) on the same surface as height s (within tol), or -1.
    auto node_near = [&G](int i, int j, double s, double tol) {
        int best = -1;
        double bd = tol;
        for (int u = G.first(i, j); u < G.last(i, j); ++ u)
            if (std::abs(G.cells[u].s - s) <= bd) { bd = std::abs(G.cells[u].s - s); best = u; }
        return best;
    };

    // A column on the very outline can hit the side wall where it meets the top, and so reads as
    // vertical. It is not a steep spot: if a neighbour inside is eligible, so is it. (Left out, it
    // stays planar, its stair overshoot fails the clearance of the curved cell downhill of it, and the
    // exclusion cascades down the slope along the edge: tt_5 lost four 15 mm triangles that way.)
    // "Outline": the neighbour column has no surface within 1 mm (off the part, or a top far above or below).
    {
        std::vector<char> edge_ok(NN, 0);
        for (size_t u = 0; u < NN; ++ u) {
            const Cell &c = G.cells[u];
            if (! c.hit || c.ok || c.why != 3)
                continue;
            const int i = G.ci(c), j = G.cj(c);
            bool outline = false, inner_ok = false;
            const int nb[4][2] = { {i + 1, j}, {i - 1, j}, {i, j + 1}, {i, j - 1} };
            for (const auto &q : nb) {
                if (! G.inside(q[0], q[1])) { outline = true; continue; }
                const int v = node_near(q[0], q[1], c.s, 1.0);
                if (v < 0) outline = true;
                else if (G.cells[v].ok) inner_ok = true;
            }
            edge_ok[u] = outline && inner_ok;
        }
        for (size_t u = 0; u < NN; ++ u)
            if (edge_ok[u]) { G.cells[u].ok = true; G.cells[u].why = 0; }
    }

    // ---- patches (iterated: removing cells can change a patch's host and its neighbours)
    // A cliff between two gentle cells (the side of a ramp standing on a gentle base, a tower wall one cell wide)
    // must not lie inside a top: a curved line across it would drop through material printed beside it (angle
    // test: 0.33 mm). Both sides of it stay planar, so the curved tops end there. (A neighbour column with another
    // gentle node on the same surface continues the top: that is not a cliff.)
    const double dz_cliff = G.g * std::tan(P.max_angle * M_PI / 180.) + 0.015;
    {
        std::vector<char> cliff(NN, 0);
        for (size_t u = 0; u < NN; ++ u) {
            const Cell &c = G.cells[u];
            if (! c.ok) continue;
            const int i = G.ci(c), j = G.cj(c);
            const int nb[4][2] = { {i + 1, j}, {i - 1, j}, {i, j + 1}, {i, j - 1} };
            for (const auto &q : nb) {
                if (! G.inside(q[0], q[1])) continue;
                bool cont = false, big = false;
                for (int v = G.first(q[0], q[1]); v < G.last(q[0], q[1]); ++ v) {
                    if (! G.cells[v].ok) continue;
                    // Only the foot of a cliff: the cell on top of it is at its own top's outline (a rim over a deck),
                    // and dropping it took the clearance of the whole narrow top with it (0.1.9).
                    // the rise toward q, or toward this cell when q is lower (P.tan_dir: tilted frames)
                    const double dz  = double(G.cells[v].s) - double(c.s);
                    const double sgn = dz >= 0. ? 1. : -1.;
                    const double lim = P.tilt > 0. ? G.g * P.tan_dir(P.max_angle, sgn * (q[0] - i), sgn * (q[1] - j)) + 0.015 : dz_cliff;
                    if (std::abs(dz) <= lim) cont = true; else if (G.cells[v].s > c.s) big = true;
                }
                if (big && ! cont) cliff[u] = 1;
            }
        }
        for (size_t u = 0; u < NN; ++ u)
            if (cliff[u]) { G.cells[u].ok = false; G.cells[u].why = 8; }
    }

    std::vector<Patch> patches;
    size_t      dropped_cells = 0;   // the largest top left planar, and why (for the message)
    const char *dropped_why   = nullptr;
    int         next_band     = 1;
    // A band's deepest point stays within max height of the band's host: host_ref <= smax + h.
    std::optional<NonplanarClearanceProfile> profile;
    if (P.tilt == 0. && !limit_tip_rise) profile.emplace(gantry, P.tip_r, G.g, std::max(G.nx, G.ny));
    double band_h = P.max_height - P.T - P.h;
    // A broad shoulder need not descend over the whole roof at once. Finish
    // shorter bands while the neighbouring native layers are still low.
    // Reserve the shell thickness and host rounding below that shoulder.
    const double shoulder = profile ? profile->at(P.max_height).upper_height : 0.;
    const double low_band = shoulder - P.T - 0.5 * P.h;
    const bool split_early = low_band > kMinimumBandRiseLayers * P.h && low_band < band_h;
    if (split_early) band_h = low_band;
    // Head clearance, per curved layer. When curved layer k prints over cell p the nozzle tip is
    // at S_p - (n-1-k) h, and everything printed before must stay under the head: the tip face
    // (radius tip_r) and, beyond it, the envelope rising at env_tan. Already printed are planar
    // columns (to S, capped by the host layer), the planar part of shell columns
    // (up to S - (n - kmin) h + h/2) and their curved layers below k, and the whole shell of every top printed
    // earlier (a lower band). Only spans whose bottom is under the host count (a roof over a deck is not printed
    // when the deck's shell is). kmin only grows, so this settles; a cell where even the top curved layer collides
    // leaves the patch.
    //
    // "Everything printed stays under the head" is max_q [top(q) - env_tan * max(0, |pq| - tip_r)] <= tip(p)
    // + allow: a grey-scale dilation of the printed-height field by a flat disk (the tip face) and then a
    // cone. Both are O(N): a small max filter and a two-pass chamfer cone. The (1, sqrt 2) chamfer
    // distance overestimates Euclidean distance by at most 8.24 %, so the cone slope is divided by
    // that to stay conservative. This approximate raster is only a candidate selector:
    // exact clearance below uses the physical tip and the stricter deposition allowance.
    //
    // Shingled seams between height bands: cov_of[u] is the later top that prints node u's curved layers from its kmax
    // up (u keeps its own top's layers below kmax). For that later top the node is one of its own, starting on the
    // earlier top's layer kmax - 1; for everything else the earlier top stands at S - (n - kmax) h until the later one
    // prints. A handed-over layer that collides goes back to the earlier top (kmax rises), so this settles too.
    std::vector<int> cov_of(NN, -1);
    double clr_ms = 0.; size_t clr_calls = 0, clr_passes = 0;
    // The tip face depends only on the sampled slopes. The rest of the head
    // depends on the actual descent below each host's highest deposition.
    std::vector<double> tip_slope_drop;
    tip_slope_drop.reserve(NN);
    for (const Cell &cell : G.cells)
        tip_slope_drop.push_back(P.tip_r * std::tan(std::min(double(cell.slope), P.max_angle) * M_PI / 180.));
    // On the automatic shallow-slope retry, place the boundary beside an
    // actual native terrace. The transition corridor can remove staircase
    // overshoot, but not the last layer still inside the modeled section.
    std::vector<float> native_terraces;
    double terrace_allowance = std::min(0.04, P.h);
    if (limit_tip_rise) {
        for (const auto &band : gantry.slices)
            if (band.height > EPSILON) terrace_allowance = std::min(terrace_allowance, double(band.height));
        native_terraces.reserve(NN);
        for (const Cell &cell : G.cells)
            native_terraces.push_back(float(planar_top_below(print_zs, cell.s + EPSILON)));
    }
    // pass[k][node]: curved layer k clears at that node (pass_cov: printed by the top it is handed over to). Kept between
    // calls: a warm call (after the shingle) starts from the settled state and only redoes the hosts near what changed.
    std::vector<std::vector<char>> pass, pass_cov;
    const int flat_r = int(std::ceil(P.tip_r / G.g));
    const NonplanarClearanceDisk clearance_disk(flat_r);
    // Regardless of ownership, a native column cannot rise above its
    // sampled surface plus the half-layer staircase allowance. The shell
    // only lowers that bound. Index it once for very broad, low shoulders.
    std::vector<float> column_top(G.nx, -1e30f), row_top(G.ny, -1e30f);
    for (const Cell &cell : G.cells) {
        if (!cell.hit) continue;
        const float upper = float(double(cell.s) + 0.5 * P.h);
        column_top[G.ci(cell)] = std::max(column_top[G.ci(cell)], upper);
        row_top[G.cj(cell)] = std::max(row_top[G.cj(cell)], upper);
    }
    auto clearance = [&](const std::vector<int> *warm_changed) {
        check_cancel();
        bool warm = warm_changed != nullptr;
        const auto    t_clr0   = std::chrono::steady_clock::now();
        ++ clr_calls;
        const float   kNone    = -1e30f;
        const double  allow    = 0.5 * P.h + 0.05;
        const double  allow_top = P.h + 0.05;
        const size_t  N        = size_t(G.ncols());
        const bool    any_cov  = std::any_of(cov_of.begin(), cov_of.end(), [](int v) { return v >= 0; });
        std::vector<double> hosts;
        for (const Patch &p : patches) hosts.push_back(p.host_ref);
        std::sort(hosts.begin(), hosts.end());
        hosts.erase(std::unique(hosts.begin(), hosts.end()), hosts.end());
        std::vector<float> top(N, kNone), dil(N, kNone), rel(N, kNone), flat_rel(N, kNone), upper;
        std::vector<int> queue;
        // Per host: the nodes it checks and the columns that can reach them. Everything printed when a host prints stands
        // at most at H, and a column farther than the tip face plus (H - lowest tip) / cone slope cannot reach the head.
        struct HostBox {
            int a0, a1, b0, b1;
            std::vector<int> nodes;
            std::array<float, 9> steps{};
            NonplanarClearanceEnvelope head;
            NonplanarGridRect target{}, source{};
            double depth = 0.;
        };
        std::vector<HostBox> boxes(hosts.size(), HostBox{ G.nx, -1, G.ny, -1, {} });
        {
            std::vector<double> tip_lo(hosts.size(), 1e30);
            auto host_of = [&](double H) { return size_t(std::lower_bound(hosts.begin(), hosts.end(), H) - hosts.begin()); };
            for (size_t u = 0; u < NN; ++ u) {
                const Cell &c = G.cells[u];
                if (! c.ok || c.patch < 0)
                    continue;
                for (int pass_i = 0; pass_i < 2; ++ pass_i) {
                    const int pp = pass_i == 0 ? c.patch : cov_of[u];
                    if (pp < 0) continue;
                    HostBox &hb = boxes[host_of(patches[pp].host_ref)];
                    hb.nodes.push_back(int(u));
                    hb.a0 = std::min(hb.a0, G.ci(c)); hb.a1 = std::max(hb.a1, G.ci(c));
                    hb.b0 = std::min(hb.b0, G.cj(c)); hb.b1 = std::max(hb.b1, G.cj(c));
                    tip_lo[host_of(patches[pp].host_ref)] = std::min(tip_lo[host_of(patches[pp].host_ref)], double(c.s) - (P.n - 1) * P.h);
                }
            }
            for (size_t hi = 0; hi < hosts.size(); ++ hi) {
                HostBox &hb = boxes[hi];
                if (hb.nodes.empty()) continue;
                // Nothing in this raster stands above H. A rail higher than
                // H - lowest tip cannot constrain this host's slope. Include
                // the full deposition tolerance and use the unbounded cone
                // for tilted frames. Final XYZ sweeps always use every slab.
                hb.target = {hb.a0, hb.a1, hb.b0, hb.b1};
                hb.depth = std::max(0., hosts[hi] - tip_lo[hi] + allow_top);
                if (profile) hb.head = profile->at(hb.depth);
                else if (P.tilt == 0.)
                    hb.head.tangent = nonplanar_clearance_cone_tangent(gantry, P.tip_r, hb.depth);
                const double tan_eff = (P.tilt > 0. ? P.env_tan : hb.head.tangent) / 1.0824;
                for (int db = -1; db <= 1; ++db)
                    for (int da = -1; da <= 1; ++da)
                        if (da != 0 || db != 0) {
                            const double slope = P.tilt > 0. ? P.tan_dir(P.env_deg, da, db) / 1.0824 : tan_eff;
                            hb.steps[size_t((db + 1) * 3 + da + 1)] =
                                float(slope * G.g * std::hypot(double(da), double(db)));
                        }
                // A nearly flat physical envelope may see the complete grid.
                // Bound in floating point before conversion; an unrestricted
                // quotient may exceed int range or be infinite at zero slope.
                const double reach_cells = tan_eff > 0. ? double(flat_r) + 2. +
                    std::ceil(hb.depth / (tan_eff * G.g)) :
                    std::numeric_limits<double>::infinity();
                if (!std::isfinite(reach_cells) || reach_cells >= std::max(G.nx, G.ny)) {
                    hb.a0 = 0; hb.a1 = G.nx - 1;
                    hb.b0 = 0; hb.b1 = G.ny - 1;
                } else {
                    const int reach = int(reach_cells);
                    hb.a0 = std::max(0, hb.a0 - reach); hb.a1 = std::min(G.nx - 1, hb.a1 + reach);
                    hb.b0 = std::max(0, hb.b0 - reach); hb.b1 = std::min(G.ny - 1, hb.b1 + reach);
                }
                // Trim empty margins, not holes: the chamfer still needs a
                // connected rectangle between each obstacle and its target.
                // Keep the whole target for the relative tip-face test.
                if (P.tilt == 0.) {
                    // row_top and column_top include half a layer, while
                    // an actual terrace can be as high as the sample itself.
                    const double margin = native_terraces.empty() ? allow : std::min(allow, 0.5 * P.h + terrace_allowance);
                    const double lowest = tip_lo[hi] + margin - EPSILON;
                    while (hb.a0 < hb.target.x0 && column_top[hb.a0] < lowest) ++hb.a0;
                    while (hb.a1 > hb.target.x1 && column_top[hb.a1] < lowest) --hb.a1;
                    while (hb.b0 < hb.target.y0 && row_top[hb.b0] < lowest) ++hb.b0;
                    while (hb.b1 > hb.target.y1 && row_top[hb.b1] < lowest) --hb.b1;
                }
                // Only the lower cone needs the expensive disk and chamfer.
                // The upper stencil still participates in warm invalidation.
                hb.source = {hb.a0, hb.a1, hb.b0, hb.b1};
                if (hb.head.upper_height > 0.)
                    hb.source.include(hb.target.sources(hb.head.offset, G.nx, G.ny));
            }
        }
        // Hosts to (re)do this sweep: all on a cold start; warm, those whose columns hold a node that changed.
        std::vector<char> dirty(hosts.size(), 1);
        if (! warm || pass.size() != size_t(P.n)) {
            warm = false;
            pass.assign(P.n, std::vector<char>(NN, 0));
        }
        if (any_cov && pass_cov.size() != size_t(P.n)) pass_cov.assign(P.n, std::vector<char>(NN, 0));
        auto mark_dirty = [&](const std::vector<int> &changed) {
            for (size_t hi = 0; hi < hosts.size(); ++ hi) {
                const auto &source = boxes[hi].source;
                dirty[hi] = 0;
                for (int u : changed) {
                    const int a = G.ci(G.cells[u]), b = G.cj(G.cells[u]);
                    if (a >= source.x0 && a <= source.x1 && b >= source.y0 && b <= source.y1) { dirty[hi] = 1; break; }
                }
            }
        };
        if (warm)
            mark_dirty(*warm_changed);
        for (int sweep = 0; sweep < 4 * P.n + 4; ++ sweep) {
            for (size_t hi = 0; hi < hosts.size(); ++ hi) {
                const double   H  = hosts[hi];
                const HostBox &bx = boxes[hi];
                if (! dirty[hi] || bx.nodes.empty())
                    continue;
                const auto step_to = [&bx](int da, int db) {
                    return bx.steps[size_t((db + 1) * 3 + da + 1)];
                };
                for (int k = 0; k < P.n; ++ k) {
                    ++ clr_passes;
                    const double terrace_bias = (k == P.n - 1 ? allow_top : allow) - terrace_allowance;
                    const bool check_upper = bx.head.upper_height > 0. && bx.head.upper_height <= bx.depth - k * P.h + EPSILON;
                    const auto source = check_upper ? bx.source : NonplanarGridRect{bx.a0, bx.a1, bx.b0, bx.b1};
                    if (check_upper && upper.empty()) upper.resize(N);
                    tbb::parallel_for(tbb::blocked_range<int>(source.y0, source.y1 + 1), [&](const tbb::blocked_range<int> &rb) {
                        for (int bb = rb.begin(); bb < rb.end(); ++ bb)
                        for (int aa = source.x0; aa <= source.x1; ++ aa) {
                            const size_t ci = size_t(bb) * G.nx + aa;
                            float t = kNone, rl = kNone, shell_top = kNone;
                            for (int u = G.head[ci]; u < G.head[ci] + G.cnt[ci]; ++ u) {
                                const Cell &q = G.cells[u];
                                if (! q.hit || double(q.bot) >= H - 1e-6)
                                    continue; // nothing of this span is printed yet
                                // a held island: printed up to its pause so far
                                const double cap = H <= double(colcap_ref[ci]) + 1e-6 ? double(colcap[ci]) : 1e30;
                                if (double(q.bot) >= cap - 1e-6)
                                    continue;
                                if (q.ok && q.patch >= 0 && q.kmin < P.n) {
                                    const double hr = patches[q.patch].host_ref;
                                    const int    cb = cov_of[u];
                                    const double hb = cb >= 0 ? patches[cb].host_ref : 0.;
                                    if (hr == H || (cb >= 0 && hb == H)) {
                                        double v;
                                        if (hr == H) {
                                            v = q.s - (P.n - q.kmin) * P.h + 0.5 * P.h;
                                            if (q.kmin <= k - 1)
                                                v = std::max(v, double(q.s) - (P.n - std::min(k, q.kmax)) * P.h);
                                        } else {
                                            // handed over: the earlier top's curved layers up to kmax - 1, then this top's
                                            v = double(q.s) - (P.n - q.kmax) * P.h;
                                            if (q.kmax <= k - 1)
                                                v = std::max(v, double(q.s) - (P.n - k) * P.h);
                                        }
                                        // Shell columns are measured against the surface plane under the tip
                                        // (rel, exact within the tip face); the cone beyond takes them lowered
                                        // by the surface's own rise across the tip face.
                                        rl = std::max(rl, float(v - q.s));
                                        t  = std::max(t, float(v - tip_slope_drop[size_t(u)]));
                                        shell_top = std::max(shell_top, float(v));
                                    } else if (hr < H)
                                        // a top printed earlier: its whole shell (less what a later top prints there)
                                        t = std::max(t, float(cb >= 0 && hb < H ? double(q.s) : double(q.s) - (P.n - q.kmax) * P.h));
                                    else
                                        t = std::max(t, float(std::min(double(q.s) - (P.n - q.kmin) * P.h + 0.5 * P.h, H))); // later: its planar part so far
                                } else {
                                    t = std::max(t, float(std::min({ double(q.s) + 0.5 * P.h, H, cap })));
                                    // Cancel the raster's generous shell allowance only for
                                    // retained native layers. Keep all other obstacles and
                                    // let the original XYZ checks verify the final paths.
                                    if (!native_terraces.empty() && native_terraces[u] >= 0.f)
                                        t = std::max(t, float(std::min({double(native_terraces[u]), H, cap}) + terrace_bias));
                                }
                            }
                            top[ci] = t;
                            rel[ci] = rl;
                            // The shroud does not get the nozzle face's local slope correction.
                            if (check_upper) upper[ci] = std::max(t, shell_top);
                        }
                    });
                    // Flat disk max filter (tip face).
                    tbb::parallel_for(tbb::blocked_range<int>(bx.b0, bx.b1 + 1), [&](const tbb::blocked_range<int> &r) {
                        for (int b = r.begin(); b < r.end(); ++ b)
                            clearance_disk.filter_row(top.data(), rel.data(), dil.data(), flat_rel.data(),
                                G.nx, b, bx.a0, bx.a1, bx.b0, bx.b1, kNone);
                    });
                    if (check_upper) {
                        check_cancel();
                        bx.head.filter_upper(upper.data(), rel.data(), G.nx, G.ny, bx.target, queue, kNone);
                    }
                    // Chamfer cone dilation, forward then backward.
                    auto at = [&](int a, int b) -> float & { return dil[size_t(b) * G.nx + a]; };
                    for (int b = bx.b0; b <= bx.b1; ++ b)
                        for (int a = bx.a0; a <= bx.a1; ++ a) {
                            float &v = at(a, b);
                            if (a > bx.a0)                   v = std::max(v, at(a - 1, b) - step_to(-1, 0));
                            if (b > bx.b0)                   v = std::max(v, at(a, b - 1) - step_to(0, -1));
                            if (a > bx.a0 && b > bx.b0)      v = std::max(v, at(a - 1, b - 1) - step_to(-1, -1));
                            if (a < bx.a1 && b > bx.b0)      v = std::max(v, at(a + 1, b - 1) - step_to(1, -1));
                        }
                    for (int b = bx.b1; b >= bx.b0; -- b)
                        for (int a = bx.a1; a >= bx.a0; -- a) {
                            float &v = at(a, b);
                            if (a < bx.a1)                   v = std::max(v, at(a + 1, b) - step_to(1, 0));
                            if (b < bx.b1)                   v = std::max(v, at(a, b + 1) - step_to(0, 1));
                            if (a < bx.a1 && b < bx.b1)      v = std::max(v, at(a + 1, b + 1) - step_to(1, 1));
                            if (a > bx.a0 && b < bx.b1)      v = std::max(v, at(a - 1, b + 1) - step_to(-1, 1));
                        }
                    for (int ui : bx.nodes) {
                        const size_t u = size_t(ui);
                        const Cell &c = G.cells[u];
                        if (! c.ok || c.patch < 0)
                            continue;
                        const bool own = patches[c.patch].host_ref == H;
                        const bool cov = cov_of[u] >= 0 && patches[cov_of[u]].host_ref == H;
                        if (! own && ! cov)
                            continue;
                        const double tip = c.s - (P.n - 1 - k) * P.h;
                        double hi = std::max(double(dil[c.col]), flat_rel[c.col] > kNone ? c.s + double(flat_rel[c.col]) : -1e30);
                        if (check_upper) hi = std::max(hi, double(upper[c.col]) - bx.head.upper_height);
                        const bool   ok  = hi - tip <= (k == P.n - 1 ? allow_top : allow);
                        if (own) pass[k][u] = k >= c.kmax || ok; // layers from kmax up are another top's
                        if (cov) pass_cov[k][u] = ok;
                    }
                }
            }
            std::vector<int> changed;
            for (size_t u = 0; u < NN; ++ u) {
                Cell &c = G.cells[u];
                if (! c.ok || c.patch < 0 || c.kmin >= P.n)
                    continue;
                int k = c.kmin;
                while (k < P.n && ! pass[k][u]) ++ k;
                if (k != c.kmin) { c.kmin = k; changed.push_back(int(u)); }
            }
            if (any_cov)
                for (size_t u = 0; u < NN; ++ u) {
                    Cell &c = G.cells[u];
                    if (cov_of[u] < 0)
                        continue;
                    int kt = c.kmax;
                    for (int k = P.n - 1; k >= c.kmax; -- k)
                        if (! pass_cov[k][u]) { kt = k + 1; break; }
                    if (kt != c.kmax) {
                        changed.push_back(int(u));
                        c.kmax = std::min(kt, P.n);
                        if (c.kmax >= P.n) cov_of[u] = -1;
                    }
                }
            if (changed.empty())
                break;
            // Only hosts whose columns hold a node that changed can come out differently next sweep.
            mark_dirty(changed);
        }
        clr_ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t_clr0).count();
    };

    // ---- hold-back islands (0.1.9). A separate island of a layer (one ExPolygon of its slices) that stands next to a top but
    // holds none of a top's own material (Benchy's chimney over the roof, the cabin and the box on the deck) pauses: from the
    // first layer where it is safe to print it after the top's shell (the shells and the planar material printed by then stay
    // under it, nozzle cone included) up to the top's host it is printed after the shell, flat, on its own layer below.
    // Printing it first made the shell clear it: a planar ring all around it. Only the cells the paused island is still too
    // close to stay planar. The tops are found again with the held islands printed only up to their pause (colcap), until the
    // held set settles; if it does not, nothing is held (the old way).
    struct HeldIsland { int pid; int layer; ExPolygon area; std::vector<int> cols; double host_ref; };
    std::vector<HeldIsland> held_islands;
    // Grid columns inside an ExPolygon.
    auto island_cols = [&G](const ExPolygon &ex) {
        std::vector<int> cols;
        const BoundingBox bb = get_extents(ex.contour);
        const int a0 = std::max(0, int(std::floor((unscale<double>(bb.min.x()) - G.x0) / G.g))), a1 = std::min(G.nx - 1, int(std::ceil((unscale<double>(bb.max.x()) - G.x0) / G.g)));
        const int b0 = std::max(0, int(std::floor((unscale<double>(bb.min.y()) - G.y0) / G.g))), b1 = std::min(G.ny - 1, int(std::ceil((unscale<double>(bb.max.y()) - G.y0) / G.g)));
        for (int b = b0; b <= b1; ++ b)
            for (int a = a0; a <= a1; ++ a)
                if (ex.contains(Point::new_scale(G.cx(a), G.cy(b)))) cols.push_back(b * G.nx + a);
        return cols;
    };
    // Grid columns as area: one cell square per column (grown a micron so neighbours merge, as cells_to_expolygons).
    auto cols_area = [&G](const std::vector<int> &cols) {
        Polygons      rects;
        const coord_t half = coord_t(scale_(G.g * 0.5)) + 1000;
        rects.reserve(cols.size());
        for (int c : cols) {
            const coord_t x = coord_t(scale_(G.cx(c % G.nx))), y = coord_t(scale_(G.cy(c / G.nx)));
            rects.emplace_back(Points{ Point(x - half, y - half), Point(x + half, y - half), Point(x + half, y + half), Point(x - half, y + half) });
        }
        return union_ex(rects);
    };
    // The nozzle around printed material: each column's height spread over the tip face, then down the hotend cone.
    const float  kHoldNone    = -1e30f;
    const double hold_tan_eff = P.env_tan / 1.0824;
    const float  hold_step1   = float(hold_tan_eff * G.g), hold_step2 = float(hold_tan_eff * G.g * std::sqrt(2.));
    auto hold_step_to = [&](int da, int db) {
        return P.tilt > 0. ? float(P.tan_dir(P.env_deg, da, db) / 1.0824 * G.g * std::hypot(double(da), double(db)))
                           : (da != 0 && db != 0 ? hold_step2 : hold_step1);
    };
    const int hold_flat_r = int(std::floor(P.tip_r / G.g + 1e-9));
    auto hold_spread = [&](const std::vector<float> &top) {
        const int          flat_r = hold_flat_r;
        std::vector<float> flat(top.size(), kHoldNone);
        for (int b = 0; b < G.ny; ++ b)
            for (int a = 0; a < G.nx; ++ a) {
                float m = kHoldNone;
                for (int db = -flat_r; db <= flat_r; ++ db)
                    for (int da = -flat_r; da <= flat_r; ++ da)
                        if (da * da + db * db <= flat_r * flat_r && G.inside(a + da, b + db)) m = std::max(m, top[size_t(b + db) * G.nx + a + da]);
                flat[size_t(b) * G.nx + a] = m;
            }
        auto at = [&](int a, int b) -> float & { return flat[size_t(b) * G.nx + a]; };
        for (int b = 0; b < G.ny; ++ b)
            for (int a = 0; a < G.nx; ++ a) {
                float &v = at(a, b);
                if (a > 0)                  v = std::max(v, at(a - 1, b) - hold_step_to(-1, 0));
                if (b > 0)                  v = std::max(v, at(a, b - 1) - hold_step_to(0, -1));
                if (a > 0 && b > 0)         v = std::max(v, at(a - 1, b - 1) - hold_step_to(-1, -1));
                if (a < G.nx - 1 && b > 0)  v = std::max(v, at(a + 1, b - 1) - hold_step_to(1, -1));
            }
        for (int b = G.ny - 1; b >= 0; -- b)
            for (int a = G.nx - 1; a >= 0; -- a) {
                float &v = at(a, b);
                if (a < G.nx - 1)                 v = std::max(v, at(a + 1, b) - hold_step_to(1, 0));
                if (b < G.ny - 1)                 v = std::max(v, at(a, b + 1) - hold_step_to(0, 1));
                if (a < G.nx - 1 && b < G.ny - 1) v = std::max(v, at(a + 1, b + 1) - hold_step_to(1, 1));
                if (a > 0 && b < G.ny - 1)        v = std::max(v, at(a - 1, b + 1) - hold_step_to(-1, 1));
            }
        return flat;
    };
    // A held layer prints beside finished curved tops: the nozzle may not touch them (the shell's own h + 0.05 brush of a
    // planar stair corner dragged held walls 0.25 mm through tt_5's finished top).
    const double hold_allow_top = 0.05;
    // The candidates of the last find_held_islands (layer, columns), in layer order: what of them is not held prints normally.
    std::vector<std::pair<int, std::vector<int>>> hold_cands;
    // A held island goes down after its top's shell, beside everything printed normally up to the host, the candidates'
    // material that is not held included (the rest of a partly held piece, a piece that was not safe). The selection's
    // fields leave all candidates out; here a held island is trimmed where that material (and what islands held for an
    // earlier top left), spread by the tip face and the cone, stands over it. Then held layers must run without a gap up to
    // the host: one with material of its own column printed normally over it would float, so it is printed normally too
    // (from the top down). Both steps only take columns away, so this ends; it repeats until neither changes anything.
    const bool partial_hold = false;
    auto settle_held = [&](std::vector<HeldIsland> &res) {
        const size_t NC = size_t(G.ncols());
        for (int it = 0; it < 256; ++ it) {
            bool changed = false;
            std::map<double, int> hosts; // host_ref -> host layer
            for (const HeldIsland &h : res) hosts.emplace(h.host_ref, patches[h.pid].host);
            for (const auto &[H, hl] : hosts) {
                // per layer: the islands not printed yet when H's held islands go down (held for H or a later top)
                std::map<int, std::vector<const HeldIsland *>> held_at;
                for (const HeldIsland &h : res) if (h.host_ref >= H - 1e-6) held_at[h.layer].push_back(&h);
                std::vector<float> top(NC, kHoldNone);
                std::vector<int>   stamp(NC, -1);
                int  stamped = -1;
                bool any     = false;
                for (const auto &[l, cols] : hold_cands) {
                    if (l > hl) continue;
                    if (l != stamped) {
                        stamped = l;
                        if (auto hit = held_at.find(l); hit != held_at.end())
                            for (const HeldIsland *h : hit->second) for (int c : h->cols) stamp[c] = l;
                    }
                    const float z = float(layers[l]->print_z);
                    for (int c : cols)
                        if (stamp[c] != l && top[c] < z) { top[c] = z; any = true; }
                }
                if (! any) continue;
                const std::vector<float> F = hold_spread(top);
                std::vector<HeldIsland> next;
                for (HeldIsland &h : res) {
                    if (std::abs(h.host_ref - H) > 1e-6) { next.push_back(std::move(h)); continue; }
                    const double     thr = layers[h.layer]->print_z + hold_allow_top;
                    std::vector<int> bad;
                    for (int c : h.cols) if (double(F[c]) > thr) bad.push_back(c);
                    if (bad.empty()) { next.push_back(std::move(h)); continue; }
                    changed = true;
                    // without partial holds an island that is not safe everywhere is not held at all (no grid-cut walls)
                    if (bad.size() == h.cols.size() || ! partial_hold) continue;
                    for (ExPolygon &e : diff_ex(ExPolygons{ h.area }, cols_area(bad))) {
                        if (std::abs(e.area()) * SCALING_FACTOR * SCALING_FACTOR < 0.5) continue;
                        std::vector<int> cols = island_cols(e);
                        if (! cols.empty()) next.push_back({ h.pid, h.layer, std::move(e), std::move(cols), h.host_ref });
                    }
                }
                res = std::move(next);
            }
            std::sort(res.begin(), res.end(), [](const HeldIsland &x, const HeldIsland &y) { return x.layer > y.layer; });
            std::vector<char> keep(res.size(), 1);
            for (size_t i = 0; i < res.size(); ++ i) {
                const HeldIsland &h = res[i];
                if (h.layer >= patches[h.pid].host) continue;
                // the layer above: held parts of the same top
                ExPolygons above_held;
                for (size_t j = 0; j < res.size(); ++ j)
                    if (keep[j] && std::abs(res[j].host_ref - h.host_ref) < 1e-6 && res[j].layer == h.layer + 1) above_held.push_back(res[j].area);
                if (! intersection_ex(ExPolygons{ h.area }, diff_ex(layers[h.layer + 1]->lslices, above_held)).empty()) { keep[i] = 0; changed = true; }
            }
            std::vector<HeldIsland> kept;
            for (size_t i = 0; i < res.size(); ++ i) if (keep[i]) kept.push_back(std::move(res[i]));
            res = std::move(kept);
            if (! changed) return;
        }
        res.clear(); // did not settle: hold nothing rather than guess
    };
    auto find_held_islands = [&]() {
        std::vector<HeldIsland> res;
        hold_cands.clear();
        if (! P.hold_back)
            return res;
        const int    NC        = G.ncols();
        const double tan_eff   = hold_tan_eff;
        const double allow_top = hold_allow_top;
        const float  kNone     = kHoldNone;
        const int    near_r    = int(std::ceil((P.tip_r + 2.) / G.g));
        if (patches.empty()) return res;
        // in_reach[pid]: columns within reach of the top
        std::vector<std::vector<char>> in_reach(patches.size());
        for (size_t pid = 0; pid < patches.size(); ++ pid) {
            in_reach[pid].assign(size_t(NC), 0);
            for (int u : patches[pid].cells) {
                const Cell &c = G.cells[u];
                if (! c.ok || c.patch != int(pid)) continue;
                const int a = G.ci(c), b = G.cj(c);
                for (int db = -near_r; db <= near_r; ++ db)
                    for (int da = -near_r; da <= near_r; ++ da)
                        if (G.inside(a + da, b + db) && da * da + db * db <= near_r * near_r) in_reach[pid][size_t(b + db) * G.nx + a + da] = 1;
            }
        }
        // Candidate islands: per layer up to the highest host, the islands of what is left of the slice without the tops' own
        // material (columns whose gentle top -- in a top, or left planar by the clearance or the max height, not a flat one --
        // is at or above the layer), near some top. (A chimney touches the planar cells the clearance left beside it on the
        // uphill side: as one island with the roof it was never held, and the cells stayed planar because it was not.)
        struct Cand { int layer; ExPolygon area; std::vector<int> cols; std::vector<int> pids; };
        std::vector<Cand> cands;
        int max_host = -1;
        for (const Patch &p : patches) max_host = std::max(max_host, p.host);
        for (int l = 1; l <= max_host && l < int(layers.size()); ++ l) {
            const double sz = layers[l]->slice_z, pz = layers[l]->print_z;
            // (only surfaces within the max height over the layer: a chimney's rim far above is the chimney's, not a top's)
            const double reach_up = P.max_height;
            const ExPolygons topmat = cells_to_expolygons(G, [sz, reach_up](const Cell &c) {
                return (c.ok && c.patch >= 0) || ((c.why == 6 || c.why == 7 || c.why == 8) && c.hit) ?
                    double(c.s) >= sz - 1e-6 && double(c.s) <= sz + reach_up && double(c.bot) < sz : false;
            });
            const ExPolygons pieces = topmat.empty() ? layers[l]->lslices : diff_ex(layers[l]->lslices, topmat);
            for (const ExPolygon &ex : pieces) {
                if (std::abs(ex.area()) * SCALING_FACTOR * SCALING_FACTOR < 0.5)
                    continue;
                std::vector<int> cols = island_cols(ex);
                if (cols.empty()) continue;
                hold_cands.emplace_back(l, cols);
                // (No "highest top in the column" test: the tops' own material near the layer is already taken out above,
                // and a cabin wall whose column ends in the roof's curved top 20 mm higher is not roof material at the deck.)
                std::vector<int> pids;
                for (size_t pid = 0; pid < patches.size(); ++ pid) {
                    const Patch &p = patches[pid];
                    if (l > p.host || pz <= p.smin - P.T) continue;
                    for (int c : cols) if (in_reach[pid][c]) { pids.push_back(int(pid)); break; }
                }
                if (! pids.empty()) cands.push_back({ l, ex, std::move(cols), std::move(pids) });
            }
        }
        if (cands.empty()) return res;
        std::vector<char> cand_col(size_t(NC), 0);
        // Inside a candidate's outer outline, holes included: a chimney's bore widens under its rim, and the down-ray there reads
        // solid rim-to-roof material that the slices do not have.
        for (const Cand &cd : cands)
            for (int c : island_cols(ExPolygon(cd.area.contour))) cand_col[c] = 1;
        // Per host: everything printed when a held island goes down after that host's shells (shells of tops up to it, planar
        // material up to the host except the candidates), dilated by the tip face and the cone.
        std::map<double, std::vector<float>> printed; // host_ref -> dilated field
        auto field_at = [&](double H) -> const std::vector<float> & {
            auto it = printed.find(H);
            if (it != printed.end()) return it->second;
            std::vector<float> top(size_t(NC), kNone);
            for (const Cell &q : G.cells) {
                if (! q.hit) continue;
                if (q.ok && q.patch >= 0) {
                    if (patches[q.patch].host_ref <= H + 1e-6) top[q.col] = std::max(top[q.col], q.s);
                    else top[q.col] = std::max(top[q.col], float(std::min(double(q.s) - P.T + 0.5 * P.h, H)));
                } else if (! cand_col[q.col] && double(q.bot) < H - 1e-6)
                    top[q.col] = std::max(top[q.col], float(std::min(double(q.s) + 0.5 * P.h, H)));
            }
            std::vector<float> flat = hold_spread(top);
            return printed.emplace(H, std::move(flat)).first->second;
        };
        // Each candidate goes to the earliest top it is safe to follow. A piece no top is safe for as a whole holds the part that
        // is safe for the earliest top it can follow (Benchy's wheelhouse walls join the hull ring at the deck, and one ring
        // column beside the deck's highest point rejected the walls too); the rest prints normally.
        for (Cand &cd : cands) {
            std::sort(cd.pids.begin(), cd.pids.end(), [&](int x, int y) { return patches[x].host_ref < patches[y].host_ref; });
            const double pz = layers[cd.layer]->print_z;
            bool done = false;
            for (int pid : cd.pids) {
                const std::vector<float> &D = field_at(patches[pid].host_ref);
                bool safe = true;
                int  worst = -1;
                for (int c : cd.cols) if (worst < 0 || D[c] > D[worst]) worst = c;
                safe = worst < 0 || double(D[worst]) <= pz + allow_top;
                if (safe) { res.push_back({ pid, cd.layer, cd.area, cd.cols, patches[pid].host_ref }); done = true; break; }
            }
            if (done) continue;
            // Partial holds cut a piece along the 0.25 mm analysis grid: the walls then follow that staircase and loops are
            // cut mid-wall (jagged, fragmented layers on a Benchy bow, 2026-11-02). Off until the cut follows the part.
            if (! partial_hold) continue;
            for (int pid : cd.pids) {
                const std::vector<float> &D = field_at(patches[pid].host_ref);
                std::vector<int> bad;
                for (int c : cd.cols) if (double(D[c]) > pz + allow_top) bad.push_back(c);
                if (bad.size() == cd.cols.size()) continue;
                // the safe part, without slivers, and only pieces of it within reach of the top
                size_t n_held = 0, n_cols = 0;
                for (ExPolygon &e : diff_ex(ExPolygons{ cd.area }, cols_area(bad))) {
                    if (std::abs(e.area()) * SCALING_FACTOR * SCALING_FACTOR < 0.5) continue;
                    std::vector<int> cols = island_cols(e);
                    if (cols.empty() || std::none_of(cols.begin(), cols.end(), [&](int c) { return in_reach[pid][c] != 0; })) continue;
                    n_cols += cols.size();
                    ++ n_held;
                    res.push_back({ pid, cd.layer, std::move(e), std::move(cols), patches[pid].host_ref });
                }
                if (n_held > 0) break;
            }
        }
        settle_held(res);
        return res;
    };
    auto set_caps = [&](const std::vector<HeldIsland> &hs) {
        std::fill(colcap.begin(), colcap.end(), 1e30f);
        std::fill(colcap_ref.begin(), colcap_ref.end(), -1e30f);
        for (const HeldIsland &h : hs) {
            const float below = h.layer > 0 ? float(layers[h.layer - 1]->print_z) : 0.f;
            for (int c : h.cols) {
                colcap[c]     = std::min(colcap[c], below);
                colcap_ref[c] = std::max(colcap_ref[c], float(patches[h.pid].host_ref));
            }
        }
    };
    const std::vector<Cell> cells0 = G.cells;
    size_t held_sig = size_t(-1);
    std::vector<HeldIsland> prev_held, final_set;
    bool final_pass = false;
    // Same island in two passes: same layer, same top (host), about the same columns.
    // (A partly held piece can leave several held parts on one layer: they must share most columns, not only their count.)
    auto same_island = [](const HeldIsland &x, const HeldIsland &y) {
        if (x.layer != y.layer || std::abs(x.host_ref - y.host_ref) >= 1e-6) return false;
        const double n = double(std::max(x.cols.size(), y.cols.size()));
        if (std::abs(double(x.cols.size()) - double(y.cols.size())) > 0.1 * n) return false;
        size_t common = 0; // island_cols lists columns in ascending order
        for (size_t i = 0, j = 0; i < x.cols.size() && j < y.cols.size();) {
            if (x.cols[i] < y.cols[j]) ++ i; else if (y.cols[j] < x.cols[i]) ++ j; else { ++ common; ++ i; ++ j; }
        }
        return double(common) >= 0.8 * n;
    };
    size_t analysis_round = 0;
    for (int hpass = 0; hpass < 5; ++ hpass) {
    if (hpass > 0) { G.cells = cells0; next_band = 1; dropped_cells = 0; dropped_why = nullptr; }
    for (int iter = 0; iter < 30; ++ iter) {
        if (progress) progress(CurvedTopPhase::Analyze, ++analysis_round, 0);
        for (Cell &c : G.cells) c.patch = -1;
        patches.clear();
        for (size_t u0 = 0; u0 < NN; ++ u0) {
            if (! G.cells[u0].ok || G.cells[u0].patch >= 0)
                continue;
            Patch p;
            const int id = int(patches.size());
            std::vector<int> stack{ int(u0) };
            G.cells[u0].patch = id;
            p.smin = p.smax = G.cells[u0].s;
            while (! stack.empty()) {
                const int u = stack.back();
                stack.pop_back();
                const Cell &cu = G.cells[u];
                p.cells.push_back(u);
                p.smin = std::min(p.smin, double(cu.s));
                p.smax = std::max(p.smax, double(cu.s));
                const int a = G.ci(cu), b = G.cj(cu);
                const int nb[4][2] = { {a + 1, b}, {a - 1, b}, {a, b + 1}, {a, b - 1} };
                for (const auto &q : nb)
                    if (G.inside(q[0], q[1]))
                        for (int v = G.first(q[0], q[1]); v < G.last(q[0], q[1]); ++ v) {
                            Cell &qc = G.cells[v];
                            // A cliff between two gentle cells (a tower wall one cell wide) separates two tops.
                            if (qc.ok && qc.patch < 0 && qc.band == cu.band && std::abs(qc.s - cu.s) <= dz_cliff) { qc.patch = id; stack.push_back(v); }
                        }
            }
            patches.push_back(std::move(p));
        }

        bool changed = false;
        for (Patch &p : patches) {
            auto drop_all = [&] { for (int u : p.cells) { G.cells[u].ok = false; G.cells[u].why = 5; } changed = true; };
            // A patch must span more than about one layer, or it is a flat top: leave it planar.
            if (p.smax - p.smin <= kMinimumPatchRiseLayers * P.h) { drop_all(); continue; }
            // A speck of gentle surface (a fillet facet) is not a top surface of its own.
            if (double(p.cells.size()) * G.g * G.g < kMinimumPatchArea) { drop_all(); continue; }
            // Delay a reachable roof until after the last opaque support
            // change. The later host participates in the complete height and
            // collision checks, but may not remove later native material.
            p.native_host = -1;
            for (int l = int(layers.size()) - 1; l >= 0; -- l)
                if (layers[l]->print_z - layers[l]->height < p.smax - 1e-6) { p.native_host = l; break; }
            if (p.native_host < 0) { drop_all(); continue; }
            p.host = std::max(p.native_host, first_safe_host);
            if (p.host >= int(layers.size()) ||
                (p.host != p.native_host && print_zs[p.host] - p.smax + P.T >= P.max_height)) {
                stats.before_support_tool_change = true;
                drop_all();
                continue;
            }
            p.host_ref = std::max(layers[p.host]->print_z, p.smax);
            // Depth: the nozzle may reach at most max_height under the highest printed material. A taller top is split
            // into height bands, each printed as soon as the planar part under it is done (its own host layer). A band
            // that still does not fit (its host stands higher than its top) is curved where it fits; its low part stays
            // planar like any other stairs.
            {
                const double s_floor = p.host_ref - P.max_height + P.T;
                if (p.smin < s_floor || (split_early && p.smax - p.smin > band_h + 1e-6)) {
                    if (band_h > kMinimumBandRiseLayers * P.h && p.smax - p.smin > band_h + 1e-6) {
                        const int    nb = int(std::ceil((p.smax - p.smin) / band_h - 1e-9));
                        const double bh = (p.smax - p.smin) / nb;
                        for (int u : p.cells)
                            G.cells[u].band = next_band + std::clamp(int((G.cells[u].s - p.smin) / bh), 0, nb - 1);
                        next_band += nb;
                        changed = true;
                        continue;
                    }
                    for (int u : p.cells)
                        if (G.cells[u].s < s_floor) { G.cells[u].ok = false; G.cells[u].why = 6; }
                    if (p.cells.size() > dropped_cells) { dropped_cells = p.cells.size(); dropped_why = "the top rises more than the maximum nonplanar height"; }
                    changed = true;
                    continue;
                }
            }
            // (0.1.9: a top may have the model over it or under it. The clearance analysis decides: material over a top
            // stands higher, so it prints later unless it is already in the way. Thin tops get as many walls as fit.)
        }
        if (changed) {
            if (iter == 29) patches.clear(); // did not settle: stay planar rather than guess
            continue;
        }

        for (Cell &c : G.cells) c.kmin = c.first_allowed;
        clearance(nullptr);
        // Cells where even the top curved layer collides: when they lie lower than their top's highest point, an earlier
        // host may let them through (the rim beside a cabin, printed before the cabin rises next to it): they become a
        // band of their own, printed as soon as the planar part under them is done. Otherwise they stay planar.
        for (const Patch &p : patches) {
            bool new_band = false;
            for (int u : p.cells) {
                Cell &c = G.cells[u];
                if (! c.ok || c.kmin < P.n)
                    continue;
                changed = true;
                if (double(c.s) < p.smax - 2. * P.h && c.band >= 0) {
                    c.band   = next_band;
                    new_band = true;
                } else {
                    c.ok  = false;
                    c.why = 7;
                }
            }
            if (new_band)
                ++ next_band;
        }
        if (! changed)
            break;
        if (iter == 29)
            patches.clear();
    }
    if (patches.empty()) { held_islands.clear(); break; }
    if (final_pass) {
        // The tops were found with exactly these caps: keep these islands, each with the top of its host now (an island
        // whose top is gone prints normally; its cap only made that top's clearance stricter).
        for (HeldIsland &h : final_set) {
            h.pid = -1;
            for (size_t pid = 0; pid < patches.size(); ++ pid)
                if (std::abs(patches[pid].host_ref - h.host_ref) < 1e-6 && h.layer <= patches[pid].host) { h.pid = int(pid); break; }
        }
        final_set.erase(std::remove_if(final_set.begin(), final_set.end(), [](const HeldIsland &h) { return h.pid < 0; }), final_set.end());
        held_islands = std::move(final_set);
        break;
    }
    std::vector<HeldIsland> hs = find_held_islands();
    // (order-free: the islands of one layer come in any order)
    size_t sig = hs.size();
    for (const HeldIsland &h : hs) {
        size_t hh = size_t(h.layer) * 131u + h.cols.size() * 1000003u + size_t(patches[h.pid].host_ref * 1000.) * 7919u;
        for (int c : h.cols) hh = hh * 31u + size_t(c);
        sig += hh * 2654435761u;
    }
    if (hs.empty() && hpass == 0) break;                                            // nothing to hold
    if (hpass > 0 && sig == held_sig) { held_islands = std::move(hs); break; }     // settled: the caps used are these
    // (A partly held piece can reshape the tops a lot -- a rim ring held lets a banded deck become fewer tops -- so the held
    // set gets a few passes to settle before the fallback; pass 4 is then the final one.)
    if (hpass >= 3) {
        // Not settled (fringe pieces move between passes): keep the islands both passes hold, and find the tops once more
        // with exactly their caps.
        final_set.clear();
        for (HeldIsland &h : hs)
            if (std::any_of(prev_held.begin(), prev_held.end(), [&](const HeldIsland &q) { return same_island(h, q); }))
                final_set.push_back(std::move(h));
        // Held layers still run without a gap up to the host (a dropped fringe piece may have sat on one), and a dropped piece
        // prints normally beside the others: settle again.
        settle_held(final_set);
        set_caps(final_set);
        final_pass = true;
        continue;
    }
    prev_held = hs;
    held_sig  = sig;
    set_caps(hs);
    }
    if (patches.empty()) {
        skip = dropped_why ? dropped_why : "no top surface is gentle enough";
        size_t steep = 0, thin = 0, small = 0, blocked = 0;
        for (const Cell &cell : G.cells) {
            steep += cell.why == 3;
            thin += cell.why == 4;
            small += cell.why == 5;
            blocked += cell.why == 7;
        }
        skip += " (angle limit " + std::to_string(P.max_angle) + " degrees; steep cells " +
            std::to_string(steep) + ", thin cells " + std::to_string(thin) + ", flat or small cells " +
            std::to_string(small) + ", clearance cells " + std::to_string(blocked) + ")";
        return stats;
    }
    // ---- shingled seams. Where two tops at the same height meet (two height bands of one slope), the earlier one hands
    // its upper curved layers over to the later one across a strip: a node at distance d from the later top keeps its
    // layers k < ceil(d / step), the later top prints the rest over it. The layers overlap like roof tiles instead of
    // butting along one line through the whole shell, and the later top's deeper layers no longer ramp away from a
    // full-height shell beside them. A step is the tip face's radius plus a cell: the nozzle printing the later top's
    // layer k at its edge must not have the earlier top's layer k + 1 (one layer higher) under its tip face (with 1.2 mm
    // for 4 layers every handed-over layer collided and went back). The clearance is redone with the strip; a
    // handed-over layer that collides goes back.
    const auto t_patches = std::chrono::steady_clock::now();
    size_t n_shingled = 0;
    {
        const double     step   = P.tip_r + G.g;
        const double     kStrip = (P.n - 1) * step;
        const int        R      = int(std::ceil(kStrip / G.g - 1e-9));
        const double     tmax   = std::tan(P.max_angle * M_PI / 180.);
        for (size_t u = 0; u < NN; ++ u) {
            Cell &a = G.cells[u];
            if (! a.ok || a.patch < 0)
                continue;
            const double hra = patches[a.patch].host_ref;
            const int    i = G.ci(a), j = G.cj(a);
            double best = 1e30;
            int    bp   = -1;
            for (int dj = -R; dj <= R; ++ dj)
                for (int di = -R; di <= R; ++ di) {
                    const double d = G.g * std::hypot(double(di), double(dj));
                    if (d > kStrip + 1e-9 || d >= best || ! G.inside(i + di, j + dj))
                        continue;
                    for (int v = G.first(i + di, j + dj); v < G.last(i + di, j + dj); ++ v) {
                        const Cell &b = G.cells[v];
                        // the same surface, continued by a top printed later
                        if (! b.ok || b.patch < 0 || b.patch == a.patch || patches[b.patch].host_ref <= hra + 1e-6 ||
                            std::abs(double(b.s) - double(a.s)) >
                                (P.tilt > 0. ? P.tan_dir(P.max_angle, (b.s >= a.s ? 1. : -1.) * di, (b.s >= a.s ? 1. : -1.) * dj) : tmax) * d + 0.05)
                            continue;
                        best = d;
                        bp   = b.patch;
                    }
                }
            if (bp < 0)
                continue;
            const int kt = std::clamp(int(std::ceil(best / step - 1e-9)), 1, P.n);
            if (kt >= P.n)
                continue;
            cov_of[u] = bp;
            a.kmax    = kt;
            ++ n_shingled;
        }
        if (n_shingled > 0) {
            std::vector<int> kmin0(NN);
            for (size_t u = 0; u < NN; ++ u) kmin0[u] = G.cells[u].kmin;
            // Only the tops on either side of a strip start over (kmin 0); the clearance redoes the hosts whose columns hold
            // one of their nodes and, sweep by sweep, those near what changed (Benchy: 6.4 s -> 1.2 s for all calls).
            {
                std::vector<char> strip_host(patches.size(), 0);
                for (size_t u = 0; u < NN; ++ u)
                    if (cov_of[u] >= 0) { strip_host[size_t(G.cells[u].patch)] = 1; strip_host[size_t(cov_of[u])] = 1; }
                std::vector<int> changed;
                for (size_t u = 0; u < NN; ++ u) {
                    Cell &c = G.cells[u];
                    if (c.ok && c.patch >= 0 && strip_host[size_t(c.patch)]) { c.kmin = c.first_allowed; changed.push_back(int(u)); }
                }
                clearance(&changed);
            }
            // The strip only ever lowers what stands beside a top, so nothing that cleared before may fail now; if it
            // does anyway, keep the butt seams.
            bool worse = false;
            for (size_t u = 0; u < NN; ++ u) {
                const Cell &c = G.cells[u];
                if (c.ok && c.patch >= 0 && c.kmin >= P.n && kmin0[u] < P.n) worse = true;
            }
            n_shingled = 0;
            for (size_t u = 0; u < NN; ++ u) {
                Cell &c = G.cells[u];
                if (worse) { c.kmin = kmin0[u]; c.kmax = P.n; cov_of[u] = -1; }
                n_shingled += cov_of[u] >= 0;
            }
        }
    }
    for (Cell &c : G.cells) {
        c.kclip = c.kmin;
        if (! c.ok)
            continue;
        const int a = G.ci(c), b = G.cj(c);
        for (int dj = -1; dj <= 1; ++ dj)
            for (int di = -1; di <= 1; ++ di) {
                if (! G.inside(a + di, b + dj))
                    continue;
                for (int v = G.first(a + di, b + dj); v < G.last(a + di, b + dj); ++ v) {
                    const Cell &q = G.cells[v];
                    if (q.ok && q.patch == c.patch)
                        c.kclip = std::min(c.kclip, q.kmin);
                }
            }
    }
    // A patch whose surface has another top over it somewhere (a deck under a roof): its shell lifts to its own surface,
    // not to the topmost one.
    std::vector<char> patch_lower(patches.size(), 0);
    for (const Patch &p : patches)
        for (int u : p.cells)
            if (G.cells[u].level > 0) { patch_lower[&p - patches.data()] = 1; break; }

    // ---- footprints
    // Each patch occupies a small fraction of a long part's raster. Index
    // its row-major columns once: every layer, clip zone and shingle mask
    // then produces exactly the same row runs without scanning the whole bed.
    std::vector<std::vector<int>> patch_columns(patches.size()), handoff_columns(patches.size());
    std::vector<int> eligible_columns;
    auto index_column = [](std::vector<int> &columns, int col) {
        if (columns.empty() || columns.back() != col) columns.push_back(col);
    };
    for (size_t u = 0; u < NN; ++u) {
        const Cell &c = G.cells[u];
        if (c.ok && c.patch >= 0) {
            index_column(patch_columns[c.patch], c.col);
            index_column(eligible_columns, c.col);
        }
        if (cov_of[u] >= 0) index_column(handoff_columns[cov_of[u]], c.col);
    }
    std::vector<double> slice_zs;
    for (const Layer *l : layers) slice_zs.push_back(l->slice_z);
    std::vector<int> lay(G.cells.size(), -1);
    for (Patch &p : patches) {
        const int pid = int(&p - patches.data());
        // The outline under the patch: the lslices of the lowest layer the patch touches.
        if (progress) progress(CurvedTopPhase::BuildFootprints, size_t(pid), patches.size());
        const double zbot = p.smin - P.T + 0.5 * P.h;
        int lb = 0;
        while (lb < int(layers.size()) - 1 && layers[lb]->print_z <= zbot) ++ lb;
        // The cell raster is a staircase; its 0.25 mm steps showed as jogs in every wall loop (reported: "the loops
        // step at the seam", where the flattest point of a loop is such a step). Simplified to straight edges,
        // and pinholes left by the raster are closed.
        auto smooth = [&G](const ExPolygons &in) {
            ExPolygons out = expolygons_simplify(in, scale_(0.6 * G.g));
            for (ExPolygon &ex : out)
                ex.holes.erase(std::remove_if(ex.holes.begin(), ex.holes.end(),
                                              [&G](const Polygon &h) { return std::abs(h.area()) < sqr(scale_(2. * G.g)); }),
                               ex.holes.end());
            return out;
        };
        // Only a standalone finishing skin can move its boundary without
        // disturbing lower-course ramps or the handoff between height bands.
        // Retain the shared grid contour for stacked or tilted shells.
        ExPolygons tiles = cells_to_expolygons(G, [pid](const Cell &c) {
            return c.ok && c.patch == pid;
        }, &patch_columns[pid]);
        const bool finishing = P.n == 1 && P.tilt == 0.;
        if (finishing)
            for (ExPolygon &ex : tiles) {
                trace_patch_steps(ex.contour, coord_t(scale_(G.g)));
                for (Polygon &hole : ex.holes)
                    trace_patch_steps(hole, coord_t(scale_(G.g)));
            }
        tiles = smooth(tiles);
        if (finishing) {
            p.axis = finishing_axis(G, p, tiles, P.tip_r + .5 * nozzle, terrace_allowance);
            if (p.axis)
                trim_swept_steps(tiles, p.axis->span, G.g);
        }
        // The real outline of the top (0.1.9, thin tops): a column under a top is solid from its span's bottom up to S,
        // so near its edge the top lies inside the slice of the highest layer under S there. The lowest layer's
        // outline alone let a top that narrows upward (a bow tip) overhang its own wall.
        ExPolygons real;
        // The outline the cell raster grows out to: the slices of those same layers. The lowest layer's (lb) is narrower
        // than the top where the side flares out (a bow): the footprint stopped 0.25 mm short of the rim there, and the
        // planar top under the gap showed 0.2-0.4 mm low.
        ExPolygons outline;
        {
            std::vector<int> used;
            for (int u : p.cells) {
                const int L = int(std::upper_bound(slice_zs.begin(), slice_zs.end(), double(G.cells[u].s) - 1e-3) - slice_zs.begin()) - 1;
                lay[u] = std::max(0, L);
                used.push_back(lay[u]);
            }
            sort_remove_duplicates(used);
            for (int L : used) {
                const ExPolygons tl = cells_to_expolygons(G, [&](const Cell &c) { return c.patch == pid && c.ok && lay[&c - G.cells.data()] == L; }, &patch_columns[pid]);
                append(real, intersection_ex(offset_ex(tl, float(scale_(2. * G.g))), layers[L]->lslices));
                append(outline, layers[L]->lslices);
            }
            real    = union_ex(real);
            outline = union_ex(outline);
        }
        p.real      = real;
        p.footprint = smooth(opening_ex(intersection_ex(reach_outline(tiles, outline, 1.5 * G.g), real), float(scale_(0.5 * G.g))));
        if (p.axis && p.axis->crown)
            for (ExPolygon &tile : p.footprint)
                trim_crown_border(tile, p.axis->span, G.g);
        // Never over the cells of another top at about the same height (the next height band along a rim): growing to
        // the outline ran 0.4 mm along the rim's edges into the band printed before, 0.22 mm into it (0.1.9).
        {
            const double lo = p.smin - 1., hi = p.smax + 1.;
            const ExPolygons others = cells_to_expolygons(G, [pid, lo, hi](const Cell &c) { return c.ok && c.patch >= 0 && c.patch != pid && c.s >= lo && c.s <= hi; }, &eligible_columns);
            if (! others.empty())
                p.footprint = diff_ex(p.footprint, others);
        }
        p.layer_footprint.assign(P.n, ExPolygons());
        for (int k = 0; k < P.n; ++ k) {
            if (k == P.n - 1) {
                p.layer_footprint[k] = p.footprint;
                continue;
            }
            const ExPolygons tk = smooth(cells_to_expolygons(G, [pid, k](const Cell &c) {
                return c.ok && c.patch == pid && c.kmin <= k;
            }, &patch_columns[pid]));
            p.layer_footprint[k] = smooth(opening_ex(intersection_ex(reach_outline(tk, outline, 1.5 * G.g), p.footprint), float(scale_(0.5 * G.g))));
        }
        p.fp0       = p.footprint;
        p.outer     = p.footprint;
        p.smin_lift = p.smin;
        p.handoff.assign(P.n, ExPolygons());
    }
    // Shingled seams: the strip's layers from kmax up move from the earlier top's footprints to the later one's (the
    // "others" subtraction does not apply to them; they stay inside the earlier top's real outline). The clip keeps the
    // footprints from before: the band removed under the strip is the same [S - T, S] whichever top prints over it.
    if (n_shingled > 0) {
        const float fuse = float(scale_(0.02));
        for (Patch &pb : patches) {
            const int pid = int(&pb - patches.data());
            ExPolygons from; // the earlier tops' outlines
            std::vector<char> src(patches.size(), 0);
            for (size_t u = 0; u < NN; ++ u)
                if (cov_of[u] == pid && ! src[G.cells[u].patch]) {
                    src[G.cells[u].patch] = 1;
                    append(from, patches[G.cells[u].patch].fp0);
                    pb.smin_lift = std::min(pb.smin_lift, patches[G.cells[u].patch].smin);
                }
            if (from.empty())
                continue;
            from = offset_ex(union_ex(from), fuse);
            auto strip = [&](int k) {
                return intersection_ex(offset_ex(cells_to_expolygons(G, [&](const Cell &c) {
                    const size_t u = size_t(&c - G.cells.data());
                    return cov_of[u] == pid && c.kmax <= k; }, &handoff_columns[pid]), fuse), from);
            };
            const ExPolygons all = strip(P.n - 1);
            for (int k = 0; k < P.n; ++ k) {
                const ExPolygons sk = k == P.n - 1 ? all : strip(k);
                if (! sk.empty())
                    pb.layer_footprint[k] = union_ex(pb.layer_footprint[k], sk);
                pb.handoff[k] = diff_ex(all, sk); // the earlier top prints layer k there
            }
            pb.footprint = pb.layer_footprint[P.n - 1];
            pb.outer     = union_ex(pb.outer, all);
        }
        for (Patch &pa : patches) {
            const int pid = int(&pa - patches.data());
            for (int k = 0; k < P.n; ++ k) {
                const ExPolygons sk = offset_ex(cells_to_expolygons(G, [&](const Cell &c) {
                    const size_t u = size_t(&c - G.cells.data());
                    return c.ok && c.patch == pid && cov_of[u] >= 0 && c.kmax <= k; }, &patch_columns[pid]), fuse);
                if (sk.empty())
                    continue;
                pa.layer_footprint[k] = opening_ex(diff_ex(pa.layer_footprint[k], sk), float(scale_(0.5 * G.g)));
                pa.handoff[k]         = intersection_ex(sk, pa.fp0); // the later top prints layer k there
            }
            pa.footprint = pa.layer_footprint[P.n - 1];
        }
    }
    // Outline smoothing must not grow a candidate back into a rejected patch.
    for (Patch &patch : patches) {
        ExPolygons excluded;
        for (const CurvedDomain &domain : rejected)
            if (domain.first_allowed >= P.n && patch.smin <= domain.max_z && patch.smax >= domain.min_z)
                append(excluded, domain.footprint);
        if (excluded.empty()) continue;
        excluded = union_ex(excluded);
        patch.footprint = diff_ex(patch.footprint, excluded);
        patch.fp0 = diff_ex(patch.fp0, excluded);
        patch.outer = diff_ex(patch.outer, excluded);
        for (ExPolygons &course : patch.layer_footprint) course = diff_ex(course, excluded);
        for (ExPolygons &handoff : patch.handoff) handoff = diff_ex(handoff, excluded);
    }

    // A complete curved patch belongs to one material region through its
    // replacement band and supporting column. Do not assign the whole
    // object to the first enabled region: that recolors material and removes
    // slices which the replacement shell does not own. Crossing interfaces
    // remain planar until region-split curved courses can preserve that seam.
    std::vector<int> patch_regions(patches.size(), -1);
    if (object.num_printing_regions() > 1) {
        for (size_t pi = 0; pi < patches.size(); ++pi) {
            const Patch &patch = patches[pi];
            if (patch.outer.empty()) continue;
            const ExPolygons footprint = offset_ex(patch.outer, float(scale_(2. * P.tip_r + 2. * G.g)));
            for (const Layer *layer : layers) {
                if (layer->id() > patch.host) continue;
                for (size_t ri = 0; ri < layer->regions().size(); ++ri) {
                    const auto *region = layer->regions()[ri];
                    if (intersection_ex(to_expolygons(region->slices.surfaces), footprint).empty()) continue;
                    if (!region->region().config().nonplanar_layers.value ||
                        (patch_regions[pi] >= 0 && patch_regions[pi] != int(ri))) {
                        skip = "a curved patch crosses a material or modifier boundary; planar material was retained";
                        return stats;
                    }
                    patch_regions[pi] = int(ri);
                }
            }
            if (patch_regions[pi] < 0) {
                skip = "a curved patch has no unambiguous material owner";
                return stats;
            }
        }
    }

    // Analyse and clip a single continuous skin. Only inside the crest
    // do we replace extra native layers, using their exact section planes.
    // The common shell depth elsewhere (also used for solid backing) is one.
    const int courses = graded ? std::min(3, nonplanar_layer_count(rc, P.h)) : P.n;
    const GradedCrown crown{print_zs.back(), P.h, courses};
    const auto t_shell = std::chrono::steady_clock::now();

    // ---- curved shells. Built BEFORE the clipping: planar material is removed only where the top
    // curved layer really covers it (its beads, not just the footprint), so no clipped area is ever
    // left open even if a fill fails or a footprint sliver is too thin to fill.
    // The patch's own surface at p: the topmost hit if it lies within [lo, hi]; for a top under another one, the highest
    // up-facing hit within [lo, hi]. NaN if none.
    auto surface_in = [&surf, &mesh](const Vec2d &p, double lo, double hi, bool lower) -> double {
        const Surface3::Hit h = surf.down(p.x(), p.y());
        if (h.hit) {
            const double s = surf.to_print(h.z);
            if (s >= lo && s <= hi) return s;
        }
        if (lower)
            for (const auto &hh : mesh.query_ray_hits(Vec3d(p.x() + 1.3e-4, p.y() + 0.7e-4, surf.top), -Vec3d::UnitZ())) {
                if (! hh.is_hit() || hh.normal().z() <= 1e-6 * hh.normal().norm()) continue;
                const double s = surf.to_print(surf.top - hh.distance());
                if (s >= lo && s <= hi) return s;
            }
        return std::numeric_limits<double>::quiet_NaN();
    };

    // mm3 / width / height > 0 override the flow (ironing).
    struct Job { Points pts; int k; ExtrusionRole role; const Flow *flow; double flow_scale; bool closed; double mm3 = 0.; float width = 0.f; float height = 0.f; bool gap = false; };
    std::vector<std::pair<LayerRegion *, std::unique_ptr<ExtrusionEntityCollection>>> shells;
    std::vector<int> shell_pid; // the top of each entry in shells
    std::vector<ExPolygons> patch_cover(patches.size()); // per top: what its top curved layer covers
    std::vector<std::map<size_t, Polygons>> transition_corridors(layers.size());
    const auto corridor_bands = nonplanar_corridor_bands(gantry);
    // Validation allows sub-EPSILON inversions; only exact ordering proves
    // that an unreachable band and everything after it can be skipped.
    const bool ordered_bands = std::is_sorted(gantry.slices.begin(), gantry.slices.end(),
        [](const auto &a, const auto &b) { return a.height < b.height; });

    for (Patch &p : patches) {
        if (progress) progress(CurvedTopPhase::BuildShells, size_t(&p - patches.data()), patches.size());
        if (p.outer.empty())
            continue;
        const int    pid    = int(&p - patches.data());
        Layer       *host   = layers[p.host];
        LayerRegion *layerm = nullptr;
        if (patch_regions[size_t(pid)] >= 0)
            layerm = host->regions()[size_t(patch_regions[size_t(pid)])];
        else
            for (LayerRegion *lr : host->regions())
                if (lr->region().config().nonplanar_layers.value) { layerm = lr; break; }
        if (layerm == nullptr && ! host->regions().empty())
            layerm = host->regions().front();
        if (layerm == nullptr)
            continue;
        const PrintRegionConfig &cfg = layerm->region().config();
        const double hz = host->print_z;

        const Flow ext_flow   = layerm->flow(frExternalPerimeter, P.h);
        const Flow perim_flow = layerm->flow(frPerimeter, P.h);
        const Flow solid_flow = layerm->flow(frSolidInfill, P.h);
        const Flow top_flow   = layerm->flow(frTopSolidInfill, P.h);

        // Every curved layer is built like a planar top-shell layer: wall_loops loops along its footprint
        // (outer wall + inner walls, so a patch that reaches the object's side carries the same walls as
        // the planar layers under it, lifted onto the surface) and solid lines inside them.
        const int n_loops = std::max(1, cfg.wall_loops.value);
        std::vector<double> loop_offset; // centreline inset from the footprint edge, scaled
        {
            double d = 0.5 * ext_flow.scaled_width();
            loop_offset.push_back(d);
            for (int i = 1; i < n_loops; ++ i) {
                d += i == 1 ? 0.5 * (ext_flow.scaled_spacing() + perim_flow.scaled_spacing()) : perim_flow.scaled_spacing();
                loop_offset.push_back(d);
            }
        }
        const Flow &last_loop_flow = n_loops == 1 ? ext_flow : perim_flow;
        // Fill bead edge overlaps the last loop's bead edge by 15 % of a solid line.
        auto fill_inset_for = [&](const Flow &fill) {
            return float(loop_offset.back() + 0.5 * last_loop_flow.scaled_width() + 0.5 * fill.scaled_width() - 0.15 * fill.scaled_width());
        };
        if (P.n == 1 && P.tilt == 0. && cfg.nonplanar_max_angle.value == 0. &&
            trim_finishing_notches(p.footprint, float(loop_offset.front()), fill_inset_for(top_flow) + .5f * top_flow.scaled_spacing())) {
            if (p.footprint.empty())
                continue;
            // Keep every footprint tied to the accepted, connected core.
            p.layer_footprint.back() = p.outer = p.fp0 = p.footprint;
        }
        if (graded) {
            // Nest the ramps only after the edge of the final skin is fixed.
            // Each lower cap replaces the native terrace it starts from.
            if (courses < 2 || patches.size() != 1 || !p.axis ||
                p.host != int(layers.size()) - 1 || patch_lower.front() || !held_islands.empty() ||
                p.footprint.size() != 1 || !p.footprint.front().holes.empty()) {
                skip = "no single exposed crest";
                return stats;
            }
            MeshSlicingParamsEx cap_params;
            cap_params.closing_radius = object.config().slice_closing_radius.value;
            const auto caps = slice_mesh_ex(its, {float(crown.edge() - zmin)}, cap_params, check_cancel);
            if (caps.empty()) {
                skip = "no material at the crest";
                return stats;
            }
            const ExPolygons cap = intersection_ex(caps.front(), p.footprint);
            if (cap.size() != 1 || !cap.front().holes.empty() || offset_ex(cap, -float(scale_(nozzle))).empty()) {
                skip = "the crest has no continuous interior";
                return stats;
            }
            for (int depth = 1; depth < courses; ++depth) {
                const auto &support = layers[size_t(p.host - depth - 1)]->lslices;
                // The cap and native layers scale and rotate float vertices
                // in different orders. Ignore rounding slivers on coincident
                // edges here, without changing the cap or the clearance test.
                if (!diff_ex(cap, support, ApplySafetyOffset::Yes).empty()) {
                    skip = "the crest has insufficient solid backing";
                    return stats;
                }
                p.layer_footprint.insert(p.layer_footprint.begin(), cap);
            }
            p.handoff.resize(courses);
            out.graded_courses = courses;
        }

        double top_angle = cfg.top_layer_direction.value >= 0. ? cfg.top_layer_direction.value : cfg.solid_infill_direction.value;
        if (cfg.nonplanar_top_surface_direction_enable.value)
            top_angle = cfg.nonplanar_top_surface_direction.value;
        auto line_pattern = [](InfillPattern p) {
            return (p == ipMonotonic || p == ipMonotonicLine || p == ipRectilinear || p == ipAlignedRectilinear || p == ipConcentric) ? p : ipMonotonic;
        };
        const InfillPattern top_pattern   = line_pattern(cfg.top_surface_pattern.value);
        const InfillPattern solid_pattern = line_pattern(cfg.internal_solid_infill_pattern.value);
        const bool auto_axis = p.axis && top_pattern != ipConcentric &&
            !cfg.nonplanar_top_surface_direction_enable.value && cfg.top_layer_direction.value < 0. &&
            cfg.solid_infill_direction.value == PrintRegionConfig::defaults().solid_infill_direction.value;
        if (auto_axis)
            top_angle = Geometry::rad2deg(p.axis->span) + (p.axis->crown ? 90. : 0.);
        const CrownRails rails = auto_axis && !graded && cfg.nonplanar_max_angle.value == 0. && n_loops > 1 ?
            crown_rails(p, fill_inset_for(top_flow), top_flow.scaled_spacing(), coord_t(loop_offset.front())) : CrownRails{};
        const auto &chord = rails.chord, &flank = rails.flank;
        const int extra = flank.empty() ? 0 : 1;
        const int keep = chord.empty() ? n_loops : (flank.empty() ? 1 : n_loops - extra);
        double top_flow_scale = 1.;
        if (cfg.nonplanar_top_surface_flow_ratio_enable.value && cfg.top_solid_infill_flow_ratio.get_at(0) > EPSILON)
            top_flow_scale = cfg.nonplanar_top_surface_flow_ratio.value / cfg.top_solid_infill_flow_ratio.get_at(0);

        // 2D toolpaths of every curved layer, in print order. Only the outermost curved layer is the top
        // surface (top pattern, speed and flow); the ones under it are internal solid infill, alternating
        // direction, exactly like the planar top shell they replace.
        std::vector<Job> jobs;
        Polylines        top_fill_lines, top_loop_lines;
        // Walls only along the patch's outer edge (the object's side or the seam against the planar stairs).
        // A deeper curved layer ends early where the kmin ramp starts; that edge runs across the inside of the
        // surface, and loops along it showed through the top layer as a diagonal band of inner wall.
        const ExPolygons wall_band = diff_ex(offset_ex(p.outer, float(scale_(0.05))),
                                             offset_ex(p.outer, -float(loop_offset.back() + 0.75 * perim_flow.scaled_spacing())));
        // The fills of a band can throw instead of coming back empty: a sliver of a curved layer's footprint reaches
        // the Voronoi code's resolution limit and the gap fill's medial axis gives up (Slic3r::OutOfRange out of
        // VoronoiUtils). That must cost this top its curved band, never the slice: the band is dropped here and the
        // planar top surface it would have replaced stays, exactly as for a top that was never eligible.
        // CriticalException is the common base of InfillFailedException (a RuntimeError) and of the Voronoi
        // OutOfRange / InvalidArgument (LogicErrors), so one catch covers every failure these fills can raise. Do NOT
        // widen it to std::exception: CanceledException (PrintBase.hpp) and SlicingError are not CriticalException,
        // and both must keep propagating -- a cancel and a deliberate slicing error are not ours to swallow.
        // The whole band goes, not just the layer that failed: the planar part is clipped by what the TOP curved layer
        // covers (patch_cover below), so a band missing a layer would either print its deeper curved layers into uncut
        // planar material or leave a void under its top one.
        bool band_failed = false;
        try {
            for (int k = 0; k < courses; ++ k) {
                const bool top = k == courses - 1;
                for (int li = 0; li < n_loops + extra; ++ li) {
                    const double        inset = li < n_loops ? loop_offset[li] : loop_offset.back() + perim_flow.scaled_spacing();
                    const ExPolygons    loops = offset_ex(p.layer_footprint[k], -float(inset));
                    const ExtrusionRole role  = li == 0 ? erExternalPerimeter : erPerimeter;
                    const Flow         *lf    = li == 0 ? &ext_flow : &perim_flow;
                    auto add_loop = [&](const Polygon &poly) {
                        Polyline closed(poly.points);
                        closed.points.push_back(poly.points.front());
                        if ((top && li < keep) || (graded && !top && li == 0)) {
                            jobs.push_back({ poly.points, k, role, lf, 1., true });
                            if (top) top_loop_lines.push_back(std::move(closed));
                            return;
                        }
                        Polylines kept;
                        if (!top)               kept = intersection_pl(Polylines{closed}, wall_band);
                        else if (li == n_loops) kept = intersection_pl(Polylines{closed}, flank);
                        else                    kept = diff_pl(Polylines{closed}, chord);
                        if (kept.size() == 1 && std::abs(kept.front().length() - closed.length()) < scale_(0.01)) {
                            jobs.push_back({ poly.points, k, role, lf, 1., true });
                            if (top) top_loop_lines.push_back(std::move(closed));
                            return;
                        }
                        for (Polyline &pl : kept)
                            if (pl.length() > scale_(0.8)) {
                                jobs.push_back({ pl.points, k, role, lf, 1., false });
                                if (top) top_loop_lines.push_back(std::move(pl));
                            }
                    };
                    for (const ExPolygon &ex : loops) {
                        add_loop(ex.contour);
                        for (const Polygon &hole : ex.holes)
                            add_loop(hole);
                    }
                }
                const Flow      &flow      = top ? top_flow : solid_flow;
                // Inside the wall band the fill stops at the last loop; at an inner (kmin ramp) edge it runs to the edge.
                ExPolygons fill_area = top ? offset_ex(p.layer_footprint[k], -fill_inset_for(flow)) :
                    intersection_ex(offset_ex(p.layer_footprint[k], -float(0.5 * flow.scaled_spacing())), offset_ex(p.outer, -fill_inset_for(flow)));
                if (graded && !top)
                    fill_area = intersection_ex(fill_area,
                        offset_ex(p.layer_footprint[k], -float(ext_flow.scaled_width() + .35 * flow.scaled_width())));
                if (top && !chord.empty()) {
                    const float inset = float(loop_offset[keep - 1] +
                        .5 * (keep == 1 ? ext_flow : perim_flow).scaled_width() + .35 * flow.scaled_width());
                    fill_area = union_ex(fill_area, intersection_ex(chord, offset_ex(p.footprint, -inset)));
                    if (!flank.empty()) {
                        const float inner = fill_inset_for(flow) + perim_flow.scaled_spacing();
                        fill_area = diff_ex(fill_area, diff_ex(flank, offset_ex(p.footprint, -inner)));
                    }
                }
                if (graded && top && auto_axis && p.axis->crown && !p.axis->shallow) {
                    const auto spacing = float(flow.scaled_spacing());
                    const auto span = get_extents_rotated(p.footprint.front().contour, -p.axis->span).size().x();
                    // Run across the crown but stay one tip and a bead
                    // radius clear of the average steep shoulder. Crossing
                    // that slope requires frequent sub-bead restarts.
                    const double shoulder = span > 0 ?
                        .5 * (Slic3r::area(p.footprint) - Slic3r::area(p.layer_footprint[courses - 2])) / span : 0.;
                    const double rail_width = shoulder + scale_(P.tip_r + .5 * flow.width());
                    for (int i = 1; i <= 12 && fill_inset_for(flow) + i * spacing <= rail_width; ++i) {
                        auto next = offset_ex(p.footprint, -fill_inset_for(flow) - spacing * i);
                        if (next.size() != 1 || !next.front().holes.empty()) break;
                        for (const auto &ex : fill_area) {
                            jobs.push_back({ex.contour.points, k, erTopSolidInfill, &flow, top_flow_scale, true});
                            top_fill_lines.emplace_back(ex.contour.points);
                            top_fill_lines.back().points.push_back(ex.contour.points.front());
                        }
                        fill_area = std::move(next);
                    }
                }
                const double     angle     = top_angle + (((courses - 1 - k) % 2) ? 90. : 0.);
                for (const ExPolygon &ex : fill_area) {
                    Polylines lines;
                    // The configured pattern first; a fill that comes back empty or throws falls back to plain monotonic lines.
                    for (InfillPattern pat : { top ? top_pattern : solid_pattern, ipMonotonic, ipRectilinear }) {
                        std::unique_ptr<Fill> f(Fill::new_from_type(pat));
                        f->set_bounding_box(object.bounding_box());
                        f->layer_id        = host->id();
                        f->z               = hz;
                        f->spacing         = flow.spacing();
                        f->angle           = float(Geometry::deg2rad(angle));
                        f->fixed_angle     = true;
                        f->link_max_length = coord_t(scale_(3. * f->spacing));
                        f->overlap         = 0;
                        FillParams fp;
                        fp.density   = 1.f;
                        fp.monotonic = true;
                        Surface s(top ? stTop : stInternalSolid, ex);
                        try { lines = f->fill_surface(&s, fp); } catch (const Slic3r::CriticalException &) { lines.clear(); }
                        if (! lines.empty())
                            break;
                    }
                    for (const Polyline &pl : lines) {
                        jobs.push_back({ pl.points, k, top ? erTopSolidInfill : erSolidInfill, &flow, top ? top_flow_scale : 1., false });
                        if (top) top_fill_lines.push_back(pl);
                    }
                }
            }

            // Gap fill: a neck or a small hole of the footprint leaves strips between the loops and the fill lines too
            // narrow for a line, and the planar top under them is cut (tt_5: 20 mm2 of internal solid showing). Medial-axis
            // lines, metered to the strip width, like a planar gap fill. On every curved layer (0.1.9, thin tops: a rim
            // narrower than two walls gets the loops that fit and a centre line where none does).
            for (int k = courses - 1; k >= 0; -- k) {
                if (nonplanar_top_band_test_hook != nullptr)
                    nonplanar_top_band_test_hook();
                const bool top = k == courses - 1;
                const Flow &gflow = top ? top_flow : solid_flow;
                Polygons beads;
                if (top) {
                    // Chord endpoints are round beads. Butt caps leave a
                    // false gap-fill zigzag along the entire curved seam.
                    beads = offset(top_fill_lines, float(0.5 * top_flow.scaled_width()), DefaultLineJoinType,
                                   DefaultLineMiterLimit, chord.empty() ? DefaultEndType : etOpenRound);
                    append(beads, offset(top_loop_lines, float(0.5 * perim_flow.scaled_width())));
                } else
                    for (const Job &job : jobs)
                        if (job.k == k && job.pts.size() >= 2) {
                            Polyline pl(job.pts);
                            if (job.closed) pl.points.push_back(job.pts.front());
                            append(beads, offset(Polylines{ pl }, float(0.5 * job.flow->scaled_width())));
                        }
                ExPolygons gap_area = diff_ex(top ? p.footprint : p.layer_footprint[k], union_(beads));
                // A deeper layer ends early on the clearance ramp, where the planar part stands higher: its gap fill keeps a
                // bead away from that edge (it ran 0.12 mm under Benchy's planar wall there).
                if (!top && !graded && !gap_area.empty())
                    gap_area = diff_ex(gap_area, offset_ex(diff_ex(p.outer, p.handoff[k].empty() ? p.layer_footprint[k] :
                                                                   union_ex(p.layer_footprint[k], p.handoff[k])), float(gflow.scaled_width())));
                const ExPolygons gaps = opening_ex(gap_area, float(scale_(0.05)));
                const auto append_gap = [&](const ThickPolylines &tps) {
                    for (const ThickPolyline &tp : tps) {
                        if (tp.points.size() < 2 || tp.length() < scale_(0.3))
                            continue;
                        double w = 0.;
                        for (coordf_t v : tp.width) w += v;
                        w = tp.width.empty() ? gflow.scaled_width() : w / tp.width.size();
                        const double scale_w = std::clamp(w / gflow.scaled_width(), 0.25, 1.5);
                        jobs.push_back({ tp.points, k, top ? erTopSolidInfill : erSolidInfill, &gflow, (top ? top_flow_scale : 1.) * scale_w, false });
                        jobs.back().gap = true;
                        if (top) top_fill_lines.push_back(Polyline(tp.points));
                    }
                };
                // Voronoi work is independent between gap islands. Bound the
                // number in flight and commit paths and failures in their
                // original order so the whole-band fallback is unchanged.
                constexpr size_t axis_batch = 8;
                for (size_t first = 0; first < gaps.size(); first += axis_batch) {
                    const size_t count = std::min(axis_batch, gaps.size() - first);
                    std::array<ThickPolylines, axis_batch> axes;
                    std::array<std::exception_ptr, axis_batch> failures;
                    const auto compute_axis = [&](size_t i) {
                        try {
                            gaps[first + i].medial_axis(scale_(0.1), scale_(1.2), &axes[i]);
                        } catch (const Slic3r::CriticalException &) {
                            failures[i] = std::current_exception();
                        }
                    };
#ifdef SLIC3R_DEBUG
                    // MedialAxis writes numbered SVG dumps using a static counter.
                    for (size_t i = 0; i < count; ++i) compute_axis(i);
#else
                    if (count == 1) compute_axis(0);
                    else tbb::parallel_for(size_t(0), count, compute_axis);
#endif
                    for (size_t i = 0; i < count; ++i) {
                        if (failures[i]) std::rethrow_exception(failures[i]);
                        append_gap(axes[i]);
                    }
                }
            }
        } catch (const Slic3r::CriticalException &ex) {
            BOOST_LOG_TRIVIAL(error) << "Nonplanar layers: the band of the curved top printed at z " << hz << " failed to fill ("
                                     << ex.what() << "); it is dropped and the planar top surface is kept there.";
            band_failed = true;
        }
        if (band_failed) {
            // Nothing of this top has been committed yet: its shells, its cover and its clip all come below.
            ++ stats.skipped_tops;
            continue;
        }

        // Ironing over the top curved layer, on the surface itself, after it (in its layer). Same parameters as
        // planar ironing (Layer::make_ironing): spacing, inset, flow as a fraction of the layer height, angle.
        if (cfg.ironing_type.value != IroningType::NoIroning) {
            const double nozzle = top_flow.nozzle_diameter();
            const double spacing = std::max(0.02, cfg.ironing_spacing.value);
            const double ih      = P.h * 0.01 * cfg.ironing_flow.value * spacing / nozzle;
            if (ih > EPSILON) {
                const double inset = cfg.ironing_inset.value == 0. ? 0.5 * nozzle : cfg.ironing_inset.value;
                const double angle = (cfg.ironing_angle_fixed.value ? 0. : top_angle) + cfg.ironing_angle.value;
                for (const ExPolygon &ex : offset_ex(p.footprint, -float(scale_(inset)))) {
                    std::unique_ptr<Fill> f(Fill::new_from_type(line_pattern(cfg.ironing_pattern.value)));
                    f->set_bounding_box(object.bounding_box());
                    f->layer_id    = host->id();
                    f->z           = hz;
                    f->spacing     = spacing;
                    f->angle       = float(Geometry::deg2rad(angle));
                    f->fixed_angle = true;
                    f->link_max_length = coord_t(scale_(3. * spacing));
                    FillParams fp;
                    fp.density   = 1.f;
                    fp.monotonic = true;
                    Surface sf(stTop, ex);
                    Polylines lines;
                    try { lines = f->fill_surface(&sf, fp); } catch (const Slic3r::CriticalException &) { lines.clear(); }
                    for (const Polyline &pl : lines) {
                        Job j{ pl.points, courses - 1, erIroning, &top_flow, 1., false };
                        j.mm3    = nozzle * ih;
                        j.width  = Flow::rounded_rectangle_extrusion_width_from_spacing(float(nozzle), float(ih));
                        j.height = float(ih);
                        jobs.push_back(std::move(j));
                    }
                }
            }
        }

        // Seams (audit P2): a closed loop starts near the seam of the loop printed before it (aligned / nearest / back), or
        // at its rearmost point for the first one and for "rear"; it ends a seam gap short of its start, like a planar loop.
        {
            const SeamPosition sp     = object.config().seam_position.value;
            const double nozzle = perim_flow.nozzle_diameter();
            const double       gap    = std::max(0., cfg.seam_gap.get_abs_value(nozzle));
            bool  have_prev = false;
            Point prev;
            for (Job &job : jobs) {
                if (! job.closed || job.pts.size() < 3)
                    continue;
                size_t best = 0;
                if (sp == spRear || ! have_prev) {
                    for (size_t i = 1; i < job.pts.size(); ++ i)
                        if (job.pts[i].y() > job.pts[best].y() || (job.pts[i].y() == job.pts[best].y() && job.pts[i].x() < job.pts[best].x())) best = i;
                } else if (sp != spRandom) {
                    double bd = std::numeric_limits<double>::max();
                    for (size_t i = 0; i < job.pts.size(); ++ i) {
                        const double d = (job.pts[i] - prev).cast<double>().squaredNorm();
                        if (d < bd) { bd = d; best = i; }
                    }
                }
                std::rotate(job.pts.begin(), job.pts.begin() + best, job.pts.end());
                prev = job.pts.front(); have_prev = true;
                // Open it: the closing point, minus the seam gap.
                Polyline pl(job.pts);
                pl.points.push_back(job.pts.front());
                if (gap > EPSILON && pl.length() > scale_(4. * gap))
                    pl.clip_end(scale_(gap));
                job.pts    = pl.points;
                job.closed = false;
            }
        }

        // Lift every toolpath (in parallel): samples and heights first, then one path per toolpath, metered per segment.
        std::vector<std::vector<std::unique_ptr<ExtrusionPath>>> lifted(jobs.size());
        std::vector<std::vector<char>>              job_keep(jobs.size()); // empty: every sample is printed
        std::vector<std::vector<Vec2d>>             job_xy(jobs.size());
        std::vector<std::vector<double>>            job_z(jobs.size());
        const double tlim_env = std::tan(std::min(89., P.max_angle + 3.) * M_PI / 180.);
        // (after a raise the envelope is a little flatter: a raised run lies on the envelope slope over its whole
        // length, and the G-code rounding of a long chord must not tip it over the limit)
        const double tlim_raise = std::tan(std::min(89., P.max_angle + 2.5) * M_PI / 180.);
        auto upper_envelope = [](const std::vector<Vec2d> &xy, std::vector<double> &z, double tlim) {
            for (size_t i = 1; i < xy.size(); ++ i)
                z[i] = std::max(z[i], z[i - 1] - tlim * (xy[i] - xy[i - 1]).norm());
            for (size_t i = xy.size() - 1; i -- > 0;)
                z[i] = std::max(z[i], z[i + 1] - tlim * (xy[i + 1] - xy[i]).norm());
        };
        tbb::parallel_for(tbb::blocked_range<size_t>(0, jobs.size()), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t j = range.begin(); j < range.end(); ++ j) {
                const Job   &job   = jobs[j];
                const int    k     = job.k;
                const double depth = (courses - 1 - k) * P.h;
                Points pts = job.pts;
                if (job.closed && ! pts.empty()) pts.push_back(pts.front());
                if (pts.size() < 2)
                    continue;
                std::vector<Vec2d> &xy = job_xy[j];
                for (size_t i = 0; i + 1 < pts.size(); ++ i) {
                    const Vec2d a = unscale(pts[i]), b = unscale(pts[i + 1]);
                    const int   ns = std::max(1, int(std::ceil((b - a).norm() / kResample)));
                    for (int s = 0; s < ns; ++ s) xy.push_back(a + (b - a) * (double(s) / ns));
                }
                xy.push_back(unscale(pts.back()));
                // A point on the very outline can graze the side wall and hit the BOTTOM face (seen on a test part:
                // a loop point at the object's edge read S = 0 and was lifted to z = -0.6). Only a hit within
                // this patch's own surface range counts; a miss or a stray hit takes the nearest good one.
                std::vector<double> &z = job_z[j];
                z.assign(xy.size(), 0.);
                std::vector<char>   good(xy.size(), 0);
                const double        s_lo = p.smin_lift - P.h, s_hi = p.smax + P.h;
                for (size_t i = 0; i < xy.size(); ++ i) {
                    const double s = surface_in(xy[i], s_lo, s_hi, patch_lower[pid] != 0);
                    if (! std::isnan(s) && s >= s_lo && s <= s_hi) { z[i] = s; good[i] = 1; }
                }
                {
                    double last = std::numeric_limits<double>::quiet_NaN();
                    for (size_t i = 0; i < xy.size(); ++ i) {          // forward: carry the last good height
                        if (good[i]) last = z[i]; else z[i] = last;
                    }
                    last = std::numeric_limits<double>::quiet_NaN();
                    for (size_t i = xy.size(); i -- > 0;) {           // backward: fill a bad start
                        if (good[i]) last = z[i]; else if (std::isnan(z[i])) z[i] = last;
                    }
                }
                for (double &v : z)
                    if (std::isnan(v)) v = p.smax;
                // Spikes (audit P0: an outline sample hit a higher part of the same top, 0.33-0.40 mm over 0.1 mm): a sample
                // is checked against the top's own cells around it and against its neighbours on the path, and an outlier
                // is re-interpolated from the good samples either side.
                {
                    const double tmax = std::tan(P.max_angle * M_PI / 180.);
                    std::vector<char> bad(xy.size(), 0);
                    for (size_t i = 0; i < xy.size(); ++ i) {
                        const int ci = int(std::lround((xy[i].x() - G.x0) / G.g)), cj = int(std::lround((xy[i].y() - G.y0) / G.g));
                        double best_d = 1e30, ref = 0.;
                        for (int dj = -2; dj <= 2; ++ dj)
                            for (int di = -2; di <= 2; ++ di) {
                                const int qa = ci + di, qb = cj + dj;
                                if (qa < 0 || qa >= G.nx || qb < 0 || qb >= G.ny) continue;
                                for (int v = G.first(qa, qb); v < G.last(qa, qb); ++ v) {
                                    const Cell &q = G.cells[v];
                                    if (! q.ok || (q.patch != pid && cov_of[size_t(v)] != pid)) continue;
                                    const double d = std::hypot(G.cx(qa) - xy[i].x(), G.cy(qb) - xy[i].y());
                                    if (d < best_d) { best_d = d; ref = q.s; }
                                }
                            }
                        if (best_d < 1e29 && std::abs(z[i] - ref) > 0.5 * P.h + tmax * best_d)
                            bad[i] = 1;
                        // Past the top's edge the surface falls away more steeply than the top; a sample there stays
                        // within the top's slope of its nearest cell (dome: a gap-fill end dipped 0.05 mm under the
                        // neighbouring line).
                        else if (best_d < 1e29 && best_d > 0.5 * G.g)
                            z[i] = std::max(z[i], ref - tmax * best_d);
                    }
                    for (size_t i = 1; i + 1 < xy.size(); ++ i) {
                        if (bad[i]) continue;
                        const double d0 = (xy[i] - xy[i - 1]).norm(), d1 = (xy[i + 1] - xy[i]).norm();
                        const double e0 = z[i] - z[i - 1], e1 = z[i] - z[i + 1];
                        // above (or below) both neighbours by more than the slope allows: a spike
                        if ((e0 > tmax * d0 + 0.1 * P.h && e1 > tmax * d1 + 0.1 * P.h) || (e0 < -(tmax * d0 + 0.1 * P.h) && e1 < -(tmax * d1 + 0.1 * P.h)))
                            bad[i] = 1;
                    }
                    if (std::count(bad.begin(), bad.end(), char(1)) < std::ptrdiff_t(xy.size())) {
                        std::vector<double> s(xy.size(), 0.);
                        for (size_t i = 1; i < xy.size(); ++ i) s[i] = s[i - 1] + (xy[i] - xy[i - 1]).norm();
                        for (size_t i = 0; i < xy.size(); ++ i) {
                            if (! bad[i]) continue;
                            size_t a = i, b = i;
                            while (a > 0 && bad[a]) -- a;
                            while (b + 1 < xy.size() && bad[b]) ++ b;
                            if (bad[a]) z[i] = z[b];
                            else if (bad[b]) z[i] = z[a];
                            else z[i] = z[a] + (z[b] - z[a]) * (s[i] - s[a]) / std::max(1e-9, s[b] - s[a]);
                        }
                    }
                }
                // Steps (audit: Benchy 98 segments at 50-60 deg, +-0.11-0.15 mm over 0.09 mm, where an outline sample reads
                // another part of the surface): no segment may be steeper than the max angle + 3 deg. Only ever raised (the
                // upper envelope), so a step is bridged a little above the surface instead of dipping into material.
                upper_envelope(xy, z, tlim_env);
                for (double &v : z)
                    v = graded ? crown.lift(v, courses - 1 - k) : v - depth;
                // A closed loop starts (and ends) at its flattest point: a seam on a slope shows as a step
                // where the start and the end of the bead meet at different heights in the preview.
                if (job.closed && xy.size() > 3) {
                    const size_t m = xy.size() - 1; // xy.back() == xy.front()
                    size_t best = 0;
                    double best_s = std::numeric_limits<double>::max();
                    for (size_t i = 0; i < m; ++ i) {
                        const double s = std::abs(z[(i + 1) % m] - z[(i + m - 1) % m]);
                        if (s < best_s - 1e-9) { best_s = s; best = i; }
                    }
                    if (best != 0) {
                        std::vector<Vec2d>  xy2;
                        std::vector<double> z2;
                        for (size_t i = 0; i <= m; ++ i) { xy2.push_back(xy[(best + i) % m]); z2.push_back(z[(best + i) % m]); }
                        xy.swap(xy2);
                        z.swap(z2);
                    }
                }
            }
        });

        // Within one curved layer, on a slope, a line closer to an earlier bead of that layer than the line spacing lies
        // lower than that bead, and the nozzle face presses into it (Benchy roof and bow, 0.05-0.07 mm). A gap-fill line
        // within 0.75 of its width of an earlier bead (lower by more than a small tolerance) is trimmed there in the top
        // curved layer (the gap beside the bead is narrower than a line) and raised to it in the layers under the top. Any
        // other path whose centre runs over an earlier bead (within half its width) is raised to it (never lowered, by at
        // most half a layer), then the upper slope envelope again.
        tbb::parallel_for(tbb::blocked_range<int>(0, courses), [&](const tbb::blocked_range<int> &range) {
            constexpr double cg = 0.1; // mm, height map cell
            const double     tol = 0.03, max_raise = 0.5 * P.h;
            for (int k = range.begin(); k < range.end(); ++ k) {
                BoundingBoxf bb;
                for (size_t j = 0; j < jobs.size(); ++ j)
                    if (jobs[j].k == k)
                        for (const Vec2d &q : job_xy[j]) bb.merge(q);
                if (! bb.defined)
                    continue;
                const double ox = bb.min.x() - 1., oy = bb.min.y() - 1.;
                const int    nx = int(std::ceil((bb.max.x() - ox + 1.) / cg)) + 1, ny = int(std::ceil((bb.max.y() - oy + 1.) / cg)) + 1;
                std::vector<float> hm(size_t(nx) * size_t(ny), -std::numeric_limits<float>::max());
                for (size_t j = 0; j < jobs.size(); ++ j) {
                    const Job &job = jobs[j];
                    if (job.k != k || job.role == erIroning || job_xy[j].empty())
                        continue;
                    const std::vector<Vec2d> &xy = job_xy[j];
                    std::vector<double>      &z  = job_z[j];
                    // A short piece (a wall fragment of a speck of footprint, under 2 mm) is trimmed like a gap fill.
                    double len = 0.;
                    for (size_t i = 0; i + 1 < xy.size() && len < 2.; ++ i) len += (xy[i + 1] - xy[i]).norm();
                    // Only the top curved layer is trimmed: under it a trimmed gap fill leaves a void that nothing fills
                    // (a whole layer missing along a shingled band seam), while a raised one is just covered by the
                    // next curved layer.
                    const bool   thin = job.gap || len < 2.;
                    const bool   trim = thin && k == courses - 1;
                    const double r  = (thin ? 0.75 : 0.5) * (job.width > 0.f ? double(job.width) : job.flow->width());
                    const int    rc = int(std::ceil(r / cg));
                    bool raised = false;
                    std::vector<char> keep;
                    for (size_t i = 0; i < xy.size(); ++ i) {
                        const int ci = int((xy[i].x() - ox) / cg), cj = int((xy[i].y() - oy) / cg);
                        float m = -std::numeric_limits<float>::max();
                        for (int dj = -rc; dj <= rc; ++ dj)
                            for (int di = -rc; di <= rc; ++ di) {
                                const int a = ci + di, b = cj + dj;
                                if (a < 0 || b < 0 || a >= nx || b >= ny) continue;
                                if (std::hypot(ox + (a + 0.5) * cg - xy[i].x(), oy + (b + 0.5) * cg - xy[i].y()) > r) continue;
                                m = std::max(m, hm[size_t(a) * ny + b]);
                            }
                        if (m > -1e30f && z[i] < double(m) - tol) {
                            if (trim) {
                                if (keep.empty()) keep.assign(xy.size(), 1);
                                keep[i] = 0;
                            } else {
                                z[i] = std::max(z[i], std::min(double(m) - tol, z[i] + max_raise));
                                raised = true;
                            }
                        }
                    }
                    if (raised)
                        upper_envelope(xy, z, tlim_raise);
                    job_keep[j] = keep;
                    for (size_t i = 0; i < xy.size(); ++ i) {
                        if (! keep.empty() && ! keep[i])
                            continue;
                        const int ci = std::clamp(int((xy[i].x() - ox) / cg), 0, nx - 1), cj = std::clamp(int((xy[i].y() - oy) / cg), 0, ny - 1);
                        float &h = hm[size_t(ci) * ny + cj];
                        h = std::max(h, float(z[i]));
                    }
                }
            }
        });

        tbb::parallel_for(tbb::blocked_range<size_t>(0, jobs.size()), [&](const tbb::blocked_range<size_t> &range) {
            for (size_t j = range.begin(); j < range.end(); ++ j) {
                const Job                 &job    = jobs[j];
                const std::vector<Vec2d>  &xy_all = job_xy[j];
                const std::vector<double> &z_all  = job_z[j];
                const std::vector<char>   &keep   = job_keep[j];
                // The kept runs of samples (a trimmed gap fill can fall apart; pieces under 0.3 mm are dropped).
                for (size_t i0 = 0; i0 < xy_all.size();) {
                    if (! keep.empty() && ! keep[i0]) { ++ i0; continue; }
                    size_t i1 = i0;
                    while (i1 + 1 < xy_all.size() && (keep.empty() || keep[i1 + 1])) ++ i1;
                    const size_t ra = i0, rb = i1;
                    i0 = i1 + 1;
                    if (rb == ra)
                        continue;
                    if (! keep.empty()) {
                        double len = 0.;
                        for (size_t i = ra; i < rb; ++ i) len += (xy_all[i + 1] - xy_all[i]).norm();
                        if (len < 0.3)
                            continue;
                    }
                    const std::vector<Vec2d>  xy(xy_all.begin() + ra, xy_all.begin() + rb + 1);
                    const std::vector<double> z(z_all.begin() + ra, z_all.begin() + rb + 1);
                    auto seg_ratio = [](size_t) { return 1.; };
                    // Vertices + per-segment flow; a vertex is dropped only if every sample its chord replaces
                    // stays within kCollinearTol and the flow on both sides agrees within kFlowStep.
                    std::vector<Vec3d> run{ Vec3d(xy[0].x(), xy[0].y(), z[0]) };
                    std::vector<float> flows;
                    std::vector<Vec3d> skipped;
                    for (size_t i = 0; i + 1 < xy.size(); ++ i) {
                        const double r = seg_ratio(i);
                        const Vec3d  q(xy[i + 1].x(), xy[i + 1].y(), z[i + 1]);
                        bool merge = false;
                        if (run.size() >= 2 && skipped.size() < 400 && std::abs(flows.back() - r) <= kFlowStep) {
                            const Vec3d &anchor = run[run.size() - 2];
                            if ((q - anchor).dot(run.back() - anchor) > 0 && (q - anchor).squaredNorm() > 0.) {
                                merge = Linef3::distance_to_infinite_squared(run.back(), anchor, q) < kCollinearTol * kCollinearTol;
                                for (size_t s = 0; merge && s < skipped.size(); ++ s)
                                    merge = Linef3::distance_to_infinite_squared(skipped[s], anchor, q) < kCollinearTol * kCollinearTol;
                            }
                        }
                        if (merge) {
                            skipped.push_back(run.back());
                            run.back() = q;
                        } else {
                            run.push_back(q);
                            flows.push_back(float(r));
                            skipped.clear();
                        }
                    }
                    if (run.size() < 2)
                        continue;
                    const double base_mm3 = job.mm3 > 0. ? job.mm3 : job.flow->mm3_per_mm() * job.flow_scale;
                    auto path = std::make_unique<ExtrusionPath>(job.role, base_mm3, job.width > 0.f ? job.width : float(job.flow->width()),
                                                                job.height > 0.f ? job.height : float(P.h));
                    Polyline3 pl3;
                    for (const Vec3d &q : run)
                        pl3.append(Point3(coord_t(scale_(q.x())), coord_t(scale_(q.y())), coord_t(scale_(q.z() - hz))));
                    path->polyline        = std::move(pl3);
                    path->z_contoured     = true;
                    path->nonplanar_shell = true;
                    if (std::any_of(flows.begin(), flows.end(), [](float f) { return std::abs(f - 1.f) > 1e-4f; }))
                        path->np_flow = std::move(flows);
                    if (orient_nonplanar_path_uphill(*path)) {
                        // Preserve the original seam/travel direction unless
                        // its own deposited prefix proves that direction unsafe.
                        // Quantized relative XYZ is sufficient: self-clearance
                        // is invariant under the host layer's Z translation.
                        std::vector<Vec3d> original_points;
                        original_points.reserve(path->polyline.points.size());
                        for (auto it = path->polyline.points.rbegin(); it != path->polyline.points.rend(); ++it)
                            original_points.emplace_back(unscale<double>(it->x()), unscale<double>(it->y()),
                                                         unscale<double>(it->z()));
                        if (!self_check.check(original_points, path->width, path->height,
                                nullptr, [&object] {
                                    if (object.print()->canceled()) throw CanceledException();
                                }))
                            path->reverse();
                    }
                    lifted[j].push_back(std::move(path));
                }
            }
        });

        // One child collection per curved layer k, in print order: the G-code writes each as its own layer.
        auto shell = std::make_unique<ExtrusionEntityCollection>();
        shell->no_sort = true;
        for (int k = 0; k < courses; ++ k) {
            auto layer_k = new ExtrusionEntityCollection();
            layer_k->no_sort = true;
            shell->entities.push_back(layer_k);
        }
        // Recheck the actual finishing roads. A large eligible raster patch
        // can shrink to isolated dots during clearance trimming and lifting.
        // Decide before assigning any paths or cutting the planar foundation.
        Polygons retained_top_beads;
        for (size_t j = 0; j < lifted.size(); ++ j)
            if (jobs[j].k == courses - 1)
                for (const auto &path : lifted[j]) {
                    if (path->role() == erIroning) continue;
                    append(retained_top_beads, offset(Polylines{path->polyline.to_polyline()}, float(scale_(0.5 * path->width)),
                        jtRound, DefaultLineMiterLimit, etOpenRound));
                }
        if (cfg.nonplanar_max_angle.value == 0. && P.tilt == 0. &&
            std::all_of(p.handoff.begin(), p.handoff.end(), [](const ExPolygons &area) { return area.empty(); })) {
            // In a fragmented automatic result require space for a small
            // continuous skin or a long ridge. Do not discard individual
            // segments of a complete surface or one side of a shared seam.
            // Test islands before closing the half-line gaps: closing may
            // otherwise hide a disconnected dot next to a sound skin.
            ExPolygons islands = union_ex(retained_top_beads);
            const double bead = top_flow.scaled_width();
            const auto useful = [&](const ExPolygon &island) {
                check_cancel();
                const double area = island.area();
                if (area < kMinimumPatchArea * sqr(scale_(1.))) return false;
                const BoundingBox box = get_extents(island);
                if ((patches.size() > 1 || islands.size() > 1) &&
                    area < sqr(8. * bead) && box.size().cast<double>().norm() < 24. * bead)
                    return false;
                // Two flat remnants at different heights are not a slope.
                // A non-ironing road lies entirely in one connected bead
                // union, so a single point identifies the owning island.
                coord_t low = std::numeric_limits<coord_t>::max(), high = std::numeric_limits<coord_t>::lowest();
                for (size_t j = 0; j < lifted.size(); ++j) {
                    if (jobs[j].k != courses - 1 || jobs[j].role == erIroning) continue;
                    for (const auto &path : lifted[j]) {
                        if (islands.size() > 1 && (!box.contains(path->first_point()) || !island.contains(path->first_point())))
                            continue;
                        for (const Point3 &point : path->polyline.points) {
                            low = std::min(low, point.z());
                            high = std::max(high, point.z());
                        }
                        if (double(high) - double(low) > scale_(kMinimumPatchRiseLayers * P.h))
                            return true;
                    }
                }
                return false;
            };
            const auto rejected_first = std::partition(islands.begin(), islands.end(), useful);
            if (rejected_first == islands.begin())
                continue;
            // On a single finishing pass a detached island owns no lower
            // courses. Every non-ironing path belongs to one bead union.
            if (courses == 1 && rejected_first != islands.end()) {
                for (auto &paths : lifted)
                    paths.erase(std::remove_if(paths.begin(), paths.end(), [&](const auto &path) {
                        return std::any_of(rejected_first, islands.end(),
                            [&](const ExPolygon &e) { return e.contains(path->first_point()); });
                    }), paths.end());
                islands.erase(rejected_first, islands.end());
                retained_top_beads = to_polygons(islands);
            }
        }
        if (graded) {
            // A missing ramp is not an optional fill: its successor
            // depends on this backing for both support and metering.
            for (int k = 0; k < courses; ++k) {
                check_cancel();
                Polygons beads;
                for (size_t j = 0; j < lifted.size(); ++j)
                    if (jobs[j].k == k && jobs[j].role != erIroning)
                        for (const auto &path : lifted[j])
                            append(beads, offset(Polylines{path->polyline.to_polyline()}, float(scale_(.5 * path->width)),
                                                 jtRound, DefaultLineMiterLimit, etOpenRound));
                const auto rest = diff_ex(p.layer_footprint[k], union_(beads));
                const double area = Slic3r::area(p.layer_footprint[k]);
                if (area <= 0. || Slic3r::area(rest) > .03 * area || !offset_ex(rest, -float(scale_(.5 * nozzle))).empty()) {
                    skip = "the slanted layer would leave a gap under the crest";
                    return stats;
                }
                BOOST_LOG_TRIVIAL(debug) << "Graded course " << k << " size " << area * sqr(SCALING_FACTOR)
                    << " unfilled " << Slic3r::area(rest) * sqr(SCALING_FACTOR);
            }
        }
        bool any = false;
        for (size_t j = 0; j < lifted.size(); ++ j)
            for (std::unique_ptr<ExtrusionPath> &path : lifted[j]) {
                for (const Point3 &point : path->polyline.points)
                    stats.max_shell_z = std::max(stats.max_shell_z, hz + unscale<double>(point.z()));
                out.path_domains.emplace(path.get(), NpCached::Origin{out.domains.size(), jobs[j].k});
                static_cast<ExtrusionEntityCollection *>(shell->entities[jobs[j].k])->entities.push_back(path.release());
                ++ stats.shell_paths;
                any = true;
            }
        if (! any)
            continue;
        out.domains.push_back({offset_ex(p.fp0, float(scale_(G.g))), p.smin - P.h, p.smax + P.h, size_t(p.host)});
        // Only planar layers already present when this shell prints can
        // obstruct it. Track the actual path segments near those layers,
        // rather than projecting the entire roof down through the object.
        std::vector<const ExtrusionPath *> transition_paths;
        collect_paths(shell.get(), transition_paths);
        // A perimeter can span thousands of samples. Divide its independent
        // sweeps into short runs to bound memory and avoid a single long
        // path blocking all the other workers. Collect in source order:
        // Clipper's shared-edge rounding can depend on polygon order.
        using PathMasks = std::map<size_t, Polygons>;
        struct SweepRun { const Points3 *points; size_t first, end; };
        const auto sweep = [&](const SweepRun &run, PathMasks &masks) {
            const auto &points = *run.points;
            for (size_t i = run.first; i < run.end; ++i) {
                check_cancel();
                const double lowest_z = hz + unscale<double>(std::min(points[i-1].z(), points[i].z()));
                const auto first = std::upper_bound(print_zs.begin(), print_zs.end(), lowest_z);
                if (first == print_zs.end() || size_t(first - print_zs.begin()) > size_t(p.native_host)) continue;
                const Point from(points[i-1].x(), points[i-1].y()), to(points[i].x(), points[i].y());
                const auto last = print_zs.begin() + p.native_host + 1;
                std::vector<std::pair<size_t, Polygons>> band_sweeps;
                auto first_reachable = first;
                for (size_t b = 0; b < corridor_bands.size(); ++b) {
                    const auto &band = corridor_bands[b];
                    first_reachable = std::upper_bound(ordered_bands ? first_reachable : first, last, lowest_z + band.height);
                    if (ordered_bands && first_reachable == last) break;
                    if (first_reachable == last || lowest_z + band.ceiling < *first_reachable) continue;
                    Polygons swept;
                    swept.reserve(band.hulls.size());
                    for (const Polygon &shape : band.hulls)
                        swept.push_back(swept_toolhead_polygon(shape, from, to));
                    band_sweeps.emplace_back(b, std::move(swept));
                }
                for (size_t l = size_t(first - print_zs.begin()); l <= size_t(p.native_host); ++l) {
                    Polygons swept;
                    for (const auto &[b, polygons] : band_sweeps)
                        if (lowest_z + corridor_bands[b].height < print_zs[l] && lowest_z + corridor_bands[b].ceiling >= print_zs[l])
                            append(swept, polygons);
                    // Bound integer rounding and make_slices()'s region-union
                    // safety offset. This expands the correction mask, never
                    // the permitted tool/material contact or modeled cut. Use
                    // the physical XY sweep, not a circumscribed radial reach:
                    // a wide Y gantry must not shave an untouched X neighbor.
                    if (swept.size() > 1) swept = union_(swept);
                    append(masks[l], offset(swept, float(2. * ClipperSafetyOffset + 4.), jtSquare));
                }
            }
        };
        std::array<SweepRun, 64> runs;
        size_t run_count = 0;
        const auto flush_runs = [&] {
            std::vector<PathMasks> masks(run_count);
            tbb::parallel_for(size_t(0), masks.size(), [&](size_t i) {
                sweep(runs[i], masks[i]);
            });
            const size_t region_id = size_t(std::max(0, patch_regions[pid]));
            for (auto &path_masks : masks)
                for (auto &[layer, polygons] : path_masks)
                    append(transition_corridors[layer][region_id], std::move(polygons));
            run_count = 0;
        };
        constexpr size_t run_length = 8;
        for (const auto *path : transition_paths) {
            const auto &points = path->polyline.points;
            for (size_t i = 1; i < points.size(); i += run_length) {
                runs[run_count++] = {&points, i, std::min(points.size(), i + run_length)};
                if (run_count == runs.size()) flush_runs();
            }
        }
        if (run_count) flush_runs();
        {
            // What the top curved layer covers: only there is the planar part "under the shell" (no top of its own).
            // Lifting can trim short top paths. Only retained beads may own
            // replacement material; source fill lines include discarded runs.
            patch_cover[pid] = closing_ex(retained_top_beads, float(0.5 * top_flow.scaled_spacing()));
            append(out.cover, patch_cover[pid]);
            out.fill_inset = fill_inset_for(top_flow);
        }
        shells.emplace_back(layerm, std::move(shell));
        BOOST_LOG_TRIVIAL(info) << "Curved patch " << pid << " surface " << p.smin << ".." << p.smax
            << " lift minimum " << p.smin_lift << " host " << p.host << " angle " << P.max_angle << " tip " << P.tip_r;
        shell_pid.push_back(pid);
        ++ stats.patches;
        stats.curved_layers = std::max<size_t>(stats.curved_layers, size_t(courses));
    }

    const auto t_clip = std::chrono::steady_clock::now();

    // ---- the planar part: the model as if its top were T lower, clipped at SLICE level (before perimeters and
    // infill, so every planar layer gets its normal closed walls, infill and its own top layers). Requirement: "all the
    // printing before that must be the same as if a thickness were simply taken off the top of the model".
    // Inside the footprint, a layer keeps material where the surface is at least (n - kclip) h above its slice
    // plane: that is the model's cross-section (n - kclip) h higher up, which for one top surface with nothing
    // above it is exactly the slice of the model offset down by T (kclip > 0 only on the clearance ramp).
    std::vector<ExPolygons> cut(layers.size());
    // Flat modeled caps aligned with a layer must not lose their visible
    // surface to the padding used for lower curved-course foundations.
    std::vector<Polygons> flat_caps(layers.size());
    for (const auto &face : its.indices) {
        const Vec3f &a = its.vertices[face[0]], &b = its.vertices[face[1]], &c = its.vertices[face[2]];
        if (std::max({a.z(), b.z(), c.z()}) - std::min({a.z(), b.z(), c.z()}) > EPSILON ||
            (b - a).cross(c - a).z() <= 0.) continue;
        const double z = double(a.z()) + zmin;
        const auto layer = std::lower_bound(print_zs.begin(), print_zs.end(), z - EPSILON);
        if (layer == print_zs.end() || std::abs(*layer - z) > EPSILON) continue;
        flat_caps[size_t(layer - print_zs.begin())].emplace_back(Points{
            Point::new_scale(a.x(), a.y()), Point::new_scale(b.x(), b.y()), Point::new_scale(c.x(), c.y())});
    }
    for (auto &caps : flat_caps) caps = union_(caps);
    // XY ownership alone is insufficient at a flat/sloped junction: a top
    // bead below the cap must not authorize removing its visible surface.
    // Use retained top-course paths, clipped to the simplifier's height
    // error budget, rather than the original (possibly trimmed) fill jobs.
    std::vector<std::map<size_t, ExPolygons>> flat_cap_cover(patches.size());
    for (size_t si = 0; si < shells.size(); ++si) {
        check_cancel();
        const auto &[layerm, shell] = shells[si];
        if (shell->entities.empty()) continue;
        std::vector<const ExtrusionPath *> paths;
        collect_paths(shell->entities.back(), paths);
        const double host_z = layerm->layer()->print_z;
        const size_t pid = size_t(shell_pid[si]);
        double top_min_z = std::numeric_limits<double>::infinity();
        double top_max_z = -std::numeric_limits<double>::infinity();
        for (const ExtrusionPath *path : paths) {
            check_cancel();
            if (path->role() == erIroning) continue;
            for (const Point3 &point : path->polyline.points) {
                const double z = host_z + unscale<double>(point.z());
                top_min_z = std::min(top_min_z, z);
                top_max_z = std::max(top_max_z, z);
            }
        }
        for (size_t l = 0; l < flat_caps.size(); ++l) {
            if (flat_caps[l].empty() || print_zs[l] < top_min_z - kCollinearTol ||
                print_zs[l] > top_max_z + kCollinearTol) continue;
            check_cancel();
            Polygons beads;
            double spacing = 0.;
            for (const ExtrusionPath *path : paths) {
                check_cancel();
                if (path->role() == erIroning) continue;
                Polylines runs;
                const auto &points = path->polyline.points;
                for (size_t i = 1; i < points.size(); ++i) {
                    const double za = host_z + unscale<double>(points[i-1].z());
                    const double zb = host_z + unscale<double>(points[i].z());
                    double begin = 0., end = 1.;
                    if (std::abs(zb - za) < 1e-12) {
                        if (std::abs(za - print_zs[l]) > kCollinearTol) continue;
                    } else {
                        const double t0 = (print_zs[l] - kCollinearTol - za) / (zb - za);
                        const double t1 = (print_zs[l] + kCollinearTol - za) / (zb - za);
                        begin = std::max(0., std::min(t0, t1));
                        end = std::min(1., std::max(t0, t1));
                        if (begin >= end) continue;
                    }
                    const Vec2d start = unscale(points[i-1].to_point());
                    const Vec2d delta = unscale(points[i].to_point()) - start;
                    const Point first = Point::new_scale(start.x() + begin * delta.x(), start.y() + begin * delta.y());
                    const Point last = Point::new_scale(start.x() + end * delta.x(), start.y() + end * delta.y());
                    if (first == last) continue;
                    if (!runs.empty() && runs.back().points.back() == first)
                        runs.back().points.push_back(last);
                    else
                        runs.emplace_back(Points{first, last});
                }
                if (runs.empty()) continue;
                append(beads, offset(runs, float(scale_(0.5 * path->width)), jtRound, DefaultLineMiterLimit, etOpenRound));
                spacing = std::max(spacing, double(layerm->flow(frTopSolidInfill, path->height).spacing()));
            }
            flat_cap_cover[pid][l] = intersection_ex(patch_cover[pid], closing_ex(beads, float(scale_(0.5 * spacing))));
        }
    }
    // Retain the conventional staircase foundation under each curved shell.
    // Legacy Z contouring only owns paths outside its XY footprint; it does
    // not lower this foundation to a second, independently computed surface.
    const auto foundation_slice_z = [zmin](const Layer &layer) {
        return layer.print_z - zmin - 0.5 * layer.height;
    };
    // Every top's cut planes, sliced in one go (they mostly coincide: the same layers, the same kclip values).
    std::vector<float> zs_sorted;
    for (const Patch &p : patches) {
        std::vector<int> kv;
        for (int u : p.cells) kv.push_back(G.cells[u].kclip);
        sort_remove_duplicates(kv);
        for (int l = 0; l <= p.native_host && l < int(layers.size()); ++ l)
            for (int kq : kv) {
                const double zc = foundation_slice_z(*layers[l]) + (P.n - kq) * P.h;
                if (zc > p.smin - 1e-6) zs_sorted.push_back(float(zc));
            }
    }
    sort_remove_duplicates(zs_sorted);
    MeshSlicingParamsEx sp;
    sp.closing_radius = object.config().slice_closing_radius.value;
    const std::vector<ExPolygons> sec = zs_sorted.empty() ? std::vector<ExPolygons>() : slice_mesh_ex(its, zs_sorted, sp);
    for (const Patch &p : patches) {
        const int    pid = int(&p - patches.data());
        std::vector<int> kvals;
        for (int u : p.cells) kvals.push_back(G.cells[u].kclip);
        sort_remove_duplicates(kvals);
        // The cell raster per kclip; kclip 0 takes the whole footprint (grown past the outline) less the others.
        // Grown past the outline only (nothing to cut there): inside the top the clip never reaches past what the top
        // curved layer covers.
        // Nor past what the top curved layer covers: at a narrow tip the loops end short of the footprint's tip, and the
        // planar layers there are not cut.
        ExPolygons fp_plus = union_ex(p.fp0, diff_ex(offset_ex(p.fp0, float(scale_(0.5 * G.g))), p.real));
        {
            // Lower courses may span raster gaps inside the top outline.
            // The visible top itself is restricted to actual bead coverage
            // when applying each layer's cut below.
            ExPolygons mask;
            for (const ExPolygon &e : patch_cover[pid]) mask.emplace_back(e.contour);
            for (const ExPolygons &h : p.handoff)
                append(mask, h);
            fp_plus = intersection_ex(fp_plus, offset_ex(union_ex(mask), float(scale_(0.5 * G.g))));
        }
        std::vector<ExPolygons> zone(kvals.size());
        ExPolygons ramp;
        for (size_t q = 0; q < kvals.size(); ++ q) {
            if (kvals[q] == 0) continue;
            const int kq = kvals[q];
            zone[q] = intersection_ex(cells_to_expolygons(G, [pid, kq](const Cell &c) { return c.ok && c.patch == pid && c.kclip == kq; }, &patch_columns[pid]), fp_plus);
            append(ramp, zone[q]);
        }
        for (size_t q = 0; q < kvals.size(); ++ q)
            if (kvals[q] == 0) zone[q] = diff_ex(fp_plus, ramp);
        if (! kvals.empty() && kvals.front() > 0) {
            // No kclip-0 cell (a small top where only the upper curved layers clear, Benchy's helm under the roof): the
            // footprint past the cell raster, out to the outline where the edge loop runs, would belong to no zone and
            // its planar layers would stand over the edge loop. It goes to the zone of the cells beside it (the highest
            // kclip first: never cut deeper than the curved layers that print there). Only under the top layer's beads:
            // a planar wall beside the edge loop is not the top's to cut (Benchy's rim lost a layer there, 0.12 mm).
            ExPolygons rest = intersection_ex(diff_ex(fp_plus, ramp), patch_cover[pid]);
            for (size_t q = kvals.size(); q -- > 0 && ! rest.empty();) {
                const int        kq   = kvals[q];
                const ExPolygons part = intersection_ex(rest, offset_ex(cells_to_expolygons(G, [pid, kq](const Cell &c) { return c.ok && c.patch == pid && c.kclip == kq; }, &patch_columns[pid]),
                                                                        float(scale_(3. * G.g))));
                if (part.empty()) continue;
                zone[q] = union_ex(zone[q], part);
                rest    = diff_ex(rest, part);
            }
        }
        // Slice planes to cut at.
        std::vector<float>               zs;
        std::vector<std::pair<int, int>> want; // (layer, zone)
        for (int l = 0; l <= p.native_host && l < int(layers.size()); ++ l)
            for (size_t q = 0; q < kvals.size(); ++ q) {
                const double zc = foundation_slice_z(*layers[l]) + (P.n - kvals[q]) * P.h;
                if (zc <= p.smin - 1e-6 || zone[q].empty()) continue; // the whole footprint is above: nothing to cut
                zs.push_back(float(zc));
                want.emplace_back(l, int(q));
            }
        // A top with a hollow under it (a roof over a cabin, a shelf): below its span's bottom the section T higher can be
        // air while the layer holds other material (the deck), which is not this top's to cut. Columns whose span starts
        // above the layer are left alone there (grown over the footprint's reach past the cells, never into cells that
        // are cut).
        float max_bot = -1e30f;
        for (int u : p.cells) max_bot = std::max(max_bot, G.cells[u].bot);
        const ExPolygons pcells = cells_to_expolygons(G, [pid](const Cell &c) { return c.ok && c.patch == pid; }, &patch_columns[pid]);
        int excl_layer = -1;
        ExPolygons excl;
        for (size_t w = 0; w < want.size(); ++ w) {
            const auto [l, q] = want[w];
            const size_t si = size_t(std::lower_bound(zs_sorted.begin(), zs_sorted.end(), zs[w]) - zs_sorted.begin());
            ExPolygons c = diff_ex(zone[q], si < sec.size() && zs_sorted[si] == zs[w] ? sec[si] : ExPolygons());
            if (double(max_bot) > layers[l]->slice_z - 1e-6 && ! c.empty()) {
                if (excl_layer != l) {
                    excl_layer = l;
                    const double sz = layers[l]->slice_z;
                    const ExPolygons hollow = cells_to_expolygons(G, [pid, sz](const Cell &cc) { return cc.ok && cc.patch == pid && double(cc.bot) > sz - 1e-6; }, &patch_columns[pid]);
                    excl.clear();
                    if (! hollow.empty()) {
                        excl = diff_ex(offset_ex(hollow, float(scale_(1.5 * G.g))), diff_ex(pcells, hollow));
                        append(excl, hollow);
                        excl = union_ex(excl);
                    }
                }
                if (! excl.empty())
                    c = diff_ex(c, excl);
            }
            if (!flat_caps[l].empty())
                c = diff_ex(c, diff_ex(flat_caps[l], flat_cap_cover[pid][size_t(l)]));
            append(cut[l], std::move(c));
        }
    }
    if (graded && !shells.empty()) {
        const Patch &crest = patches.front();
        for (int depth = 1; depth < courses; ++depth)
            append(cut[crest.host - depth], crest.layer_footprint[courses - 1 - depth]);
    }
    // Hold-back: a held island leaves its layer (it is printed after its top's shell, see below). Only for a top that got a
    // shell: otherwise nothing would print it.
    {
        std::vector<char> has_shell(patches.size(), 0);
        for (int pid : shell_pid) has_shell[size_t(pid)] = 1;
        held_islands.erase(std::remove_if(held_islands.begin(), held_islands.end(), [&](const HeldIsland &h) { return ! has_shell[size_t(h.pid)]; }),
                           held_islands.end());
        for (const HeldIsland &h : held_islands) {
            append(cut[h.layer], ExPolygons{ h.area });
            // the layer under a held island pauses there: its surface is covered later, so it is not ironed
            if (h.layer > 0) {
                out.held_above.resize(layers.size());
                out.held_above[h.layer - 1].push_back(h.area);
            }
            // the layer over the host stands on the island's last held layer
            const int host = patches[h.pid].host;
            if (h.layer == host && host + 1 < int(layers.size())) {
                out.held_under.resize(layers.size());
                out.held_under[host + 1].push_back(h.area);
            }
        }
    }
    // Clearance must not be obtained by shaving modeled material beside a
    // curved patch. Only staircase overshoot outside the true section is
    // removed below; remaining collisions reject the candidate transaction.
    out.cut.assign(layers.size(), ExPolygons());
    // At a curved boundary the neighboring planar stair must not protrude
    // above the modeled surface. Sample the deposited top, not slice_z (which
    // may be a midpoint or the legacy Z-contouring layer bottom). Use the
    // interior side of coplanar caps so an exact top is not discarded.
    std::vector<float> transition_z;
    std::vector<size_t> transition_section_index(layers.size(), size_t(-1));
    for (size_t l = 0; l < layers.size(); ++l)
        if (!transition_corridors[l].empty()) {
            transition_section_index[l] = transition_z.size();
            transition_z.push_back(float(layers[l]->print_z - zmin - 1e-4));
        }
    check_cancel();
    auto transition_sections = transition_z.empty() ? std::vector<ExPolygons>() :
        slice_mesh_ex(its, transition_z, sp, check_cancel);
    // Thousands of overlapping head sweeps can make a single polygon union
    // quadratic. Reduce nearby sweeps in groups, but never separate a hole
    // from its parent contour. Final clearance still uses the original head.
    const auto merge_corridor = [&](Polygons &masks) {
        constexpr size_t batch = 64;
        if (masks.size() <= 4 * batch ||
            std::any_of(masks.begin(), masks.end(), [](const Polygon &p) { return p.area() <= 0.; }))
            return union_ex(masks);
        Polygons reduced, group;
        group.reserve(batch);
        for (Polygon &mask : masks) {
            group.push_back(std::move(mask));
            if (group.size() == batch) {
                check_cancel();
                append(reduced, union_(group));
                group.clear();
            }
        }
        append(reduced, std::move(group));
        return union_ex(reduced);
    };
    out.transition_corridors.resize(layers.size());
    out.transition_sections.resize(layers.size());
    for (size_t l = 0; l < layers.size(); ++l)
        if (transition_section_index[l] != size_t(-1))
            out.transition_sections[l] = std::move(transition_sections.at(transition_section_index[l]));
    {
        std::atomic<size_t> nclipped(0);
        tbb::parallel_for(tbb::blocked_range<int>(0, int(layers.size())), [&](const tbb::blocked_range<int> &range) {
            check_cancel();
            for (int l = range.begin(); l < range.end(); ++ l) {
                check_cancel();
                if (cut[l].empty() && transition_corridors[l].empty()) continue;
                // Preserve the exact replacement boundary. Opening the cut
                // creates retained slivers beneath already planned shell paths.
                const ExPolygons base_cut = union_ex(cut[l]);
                // Apply against each original region below, not an already
                // merged layer outline: a rounded union can omit tiny region
                // wedges and otherwise leave them outside the correction.
                // Mesh sections pass through float coordinates before integer
                // clipping. Round inward by the standard geometric epsilon
                // so those conversions cannot leave an outward stair sliver.
                // This does not relax the tool/material collision test.
                const ExPolygons section = transition_section_index[l] == size_t(-1) ? ExPolygons() :
                    offset_ex(out.transition_sections[l], -float(SCALED_EPSILON));
                out.cut[l].clear();
                bool any = false;
                Polygons retained_regions;
                for (size_t ri = 0; ri < layers[l]->regions().size(); ++ri) {
                    LayerRegion *layerm = layers[l]->regions()[ri];
                    const auto corridor = transition_corridors[l].find(ri);
                    // A wide gantry band may sweep over another material or
                    // a disabled modifier. It is an obstacle, not permission
                    // to change that region's planar geometry.
                    ExPolygons seam;
                    if (corridor != transition_corridors[l].end()) {
                        auto &combined = out.transition_corridors[l][ri];
                        combined = merge_corridor(corridor->second);
                        seam = closing_ex(combined, float(SCALED_EPSILON));
                    }
                    if (seam.empty() && intersection_ex(to_expolygons(layerm->slices.surfaces), base_cut).empty()) {
                        append(retained_regions, to_polygons(layerm->slices.surfaces));
                        continue;
                    }
                    Surfaces kept;
                    for (const Surface &surf : layerm->slices.surfaces) {
                        const ExPolygons foundation = diff_ex(surf.expolygon, base_cut);
                        // Keep the exact model intersection directly instead
                        // of subtracting a difference twice. Repeated clipping
                        // at a shared edge can leave a numerical stair sliver.
                        ExPolygons retained = union_ex(diff_ex(foundation, seam),
                            intersection_ex(foundation, section));
                        append(out.cut[l], diff_ex(surf.expolygon, retained));
                        for (ExPolygon &ex : retained) {
                            // Only a fragment wholly owned by retained top beads
                            // may join the nearby replacement cut. Uncovered
                            // small features must remain modeled material.
                            if (std::abs(ex.area()) * SCALING_FACTOR * SCALING_FACTOR < 0.1 &&
                                diff_ex(ex, out.cover).empty() &&
                                intersection_ex(ex, flat_caps[l]).empty() &&
                                !intersection_ex(offset_ex(ex, float(scale_(0.05))), base_cut).empty()) {
                                out.cut[l].push_back(std::move(ex));
                                continue;
                            }
                            kept.emplace_back(surf, std::move(ex));
                        }
                    }
                    layerm->slices.surfaces = std::move(kept);
                    append(retained_regions, to_polygons(layerm->slices.surfaces));
                    any = true;
                }
                if (any) {
                    // make_slices() expands multi-region unions by a safety
                    // offset. Do not grow that numerical skirt back into the
                    // precisely cleared tool envelope after clipping.
                    layers[l]->lslices = union_ex(retained_regions);
                    layers[l]->lslices_bboxes.clear();
                    for (const ExPolygon &slice : layers[l]->lslices)
                        layers[l]->lslices_bboxes.push_back(get_extents(slice));
                    ++ nclipped;
                }
            }
        });
        stats.clipped_layers = nclipped;
    }

    // Held islands: after the shell of their top, one more child collection per layer (the G-code writes every child as its own
    // layer), flat at the layer's own print_z, on the island's layer below: walls and solid lines.
    for (size_t si = 0; si < shells.size() && ! held_islands.empty(); ++ si) {
        const int    pid    = shell_pid[si];
        LayerRegion *layerm = shells[si].first;
        const double hz     = layerm->layer()->print_z;
        const Flow   ext_flow   = layerm->flow(frExternalPerimeter, P.h);
        const Flow   perim_flow = layerm->flow(frPerimeter, P.h);
        const Flow   solid_flow = layerm->flow(frSolidInfill, P.h);
        const int    n_loops    = std::max(1, layerm->region().config().wall_loops.value);
        std::map<int, ExPolygons> by_layer;
        for (const HeldIsland &h : held_islands)
            if (h.pid == pid) by_layer[h.layer].push_back(h.area);
        for (const auto &[l, areas] : by_layer) {
            const double pz = layers[l]->print_z;
            struct HJob { Polyline pl; ExtrusionRole role; const Flow *flow; };
            std::vector<HJob> hj;
            double d = 0.5 * ext_flow.scaled_width();
            for (int li = 0; li < n_loops; ++ li) {
                if (li == 1) d += 0.5 * (ext_flow.scaled_spacing() + perim_flow.scaled_spacing());
                else if (li > 1) d += perim_flow.scaled_spacing();
                const ExPolygons loops = offset_ex(areas, -float(d));
                if (loops.empty()) break;
                for (const ExPolygon &ex : loops)
                    for (const Polygon &pg : to_polygons(ex))
                        hj.push_back({ pg.split_at_first_point(), li == 0 ? erExternalPerimeter : erPerimeter, li == 0 ? &ext_flow : &perim_flow });
            }
            const Flow &last_flow = n_loops == 1 ? ext_flow : perim_flow;
            for (const ExPolygon &ex : offset_ex(areas, -float(d + 0.5 * last_flow.scaled_width() + 0.35 * solid_flow.scaled_width()))) {
                std::unique_ptr<Fill> fl(Fill::new_from_type(ipMonotonic));
                fl->set_bounding_box(object.bounding_box());
                fl->layer_id        = l;
                fl->z               = pz;
                fl->spacing         = solid_flow.spacing();
                fl->angle           = float(Geometry::deg2rad(45. + 90. * (l % 2)));
                fl->fixed_angle     = true;
                fl->link_max_length = coord_t(scale_(3. * fl->spacing));
                fl->overlap         = 0;
                FillParams fp;
                fp.density   = 1.f;
                fp.monotonic = true;
                Surface sf(stInternalSolid, ex);
                Polylines lines;
                try { lines = fl->fill_surface(&sf, fp); } catch (const Slic3r::CriticalException &) { lines.clear(); }
                for (Polyline &pl : lines)
                    hj.push_back({ std::move(pl), erSolidInfill, &solid_flow });
            }
            auto *coll = new ExtrusionEntityCollection();
            coll->no_sort = true;
            for (const HJob &j : hj) {
                if (j.pl.points.size() < 2)
                    continue;
                auto *path = new ExtrusionPath(j.role, j.flow->mm3_per_mm(), float(j.flow->width()), float(P.h));
                Polyline3 pl3;
                for (const Point &q : j.pl.points)
                    pl3.append(Point3(q.x(), q.y(), coord_t(scale_(pz - hz))));
                path->polyline        = std::move(pl3);
                path->z_contoured     = true;
                path->nonplanar_shell = true;
                coll->entities.push_back(path);
                ++ stats.shell_paths;
            }
            if (coll->entities.empty())
                delete coll;
            else
                shells[si].second->entities.push_back(coll);
        }
    }
    // The layer over a host stands on the held islands too, for its walls' overhang test (LayerRegion uses lslices_with_floor
    // as the layer below when it is set).
    for (Layer *ly : layers) ly->lslices_with_floor.clear();
    if (out.held_under.size() == layers.size())
        for (size_t l = 1; l < layers.size(); ++ l)
            if (! out.held_under[l].empty())
                layers[l]->lslices_with_floor = union_ex(layers[l - 1]->lslices, out.held_under[l]);

    // Shells: the patches of one layer region merge into one shell, layer k of every patch together, so curved
    // layer k is one layer in the G-code. Kept aside; make_nonplanar_top() puts them into the fills after infill.
    for (auto &[layerm, shell] : shells) {
        const size_t li = size_t(layerm->layer()->id());
        size_t ri = 0;
        for (size_t r = 0; r < layerm->layer()->regions().size(); ++ r)
            if (layerm->layer()->regions()[r] == layerm) ri = r;
        auto it = std::find_if(out.shells.begin(), out.shells.end(), [&](const NpCached::Shell &s) { return s.layer == li && s.region == ri; });
        if (it == out.shells.end()) {
            out.shells.push_back({ li, ri, std::move(shell) });
            continue;
        }
        for (size_t k = 0; k < shell->entities.size(); ++ k) {
            // (held islands make shells of one layer region differ in their number of children)
            if (k >= it->shell->entities.size()) {
                auto *add = new ExtrusionEntityCollection();
                add->no_sort = true;
                it->shell->entities.push_back(add);
            }
            auto *src = static_cast<ExtrusionEntityCollection *>(shell->entities[k]);
            auto *dst = static_cast<ExtrusionEntityCollection *>(it->shell->entities[k]);
            dst->entities.insert(dst->entities.end(), src->entities.begin(), src->entities.end());
            src->entities.clear();
        }
    }
    for (NpCached::Shell &sh : out.shells) {
        auto &ents = sh.shell->entities;
        for (auto it = ents.begin(); it != ents.end();) {
            if (static_cast<ExtrusionEntityCollection *>(*it)->entities.empty()) { delete *it; it = ents.erase(it); }
            else ++ it;
        }
    }

    const auto t_end = std::chrono::steady_clock::now();
    auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
    stats.ms_analysis = ms(t_begin, t_shell);
    stats.ms_shells   = ms(t_shell, t_clip);
    stats.ms_clip     = ms(t_clip, t_end);
    BOOST_LOG_TRIVIAL(info) << "Nonplanar layers: " << stats.patches << " patch(es), " << stats.curved_layers << " curved layers, "
                            << stats.shell_paths << " shell paths, " << stats.clipped_layers << " clipped layers, max shell z "
                            << stats.max_shell_z << ", planar kept (no curved cover) " << stats.kept_planar_mm2 << " mm2; ms: analysis "
                            << stats.ms_analysis << ", shells " << stats.ms_shells << ", clip " << stats.ms_clip
                            << "; grid " << ms(t_begin, t_grid) << ", patches " << ms(t_grid, t_patches)
                            << ", clearance " << clr_ms << " (" << clr_calls << " calls, " << clr_passes << " passes)";
    return stats;
}

// The mesh the analysis casts rays on and slices, in the slice frame, and the cut-plane ceilings (as in
// PrintObject::contour_z()).
static void np_object_mesh(const PrintObject &object, TriangleMesh &mesh, std::vector<Layer::ContourZCeiling> &ceilings)
{
    for (const ModelVolume *v : object.model_object()->volumes)
        if (v->is_model_part()) {
            TriangleMesh vol_mesh(v->mesh());
            // UNLAYERED_MOD -- keep a mirrored volume or instance outward-facing: the analysis reads the top
            // from the face normals (log review 11/02: a mirrored part got no curved top, silently)
            vol_mesh.transform(v->get_matrix(), true);
            mesh.merge(vol_mesh);
        }
    const Transform3d trafo = object.object_to_slice();
    mesh.transform(trafo, true);
    if (const CutSegmentDescriptor *segment = object.cut_segment()) {
        const Transform3d inverse = trafo.inverse();
        for (const CutSegmentClip &clip : segment->clips) {
            if (clip.role != CutClipRole::Ceiling) continue;
            ceilings.push_back({inverse.linear().transpose() * clip.normal,
                clip.offset - clip.normal.dot(inverse.translation())});
        }
    }
}

void clear_nonplanar_top_cache(const PrintObject &object)
{
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    g_np_cache.erase(&object);
    g_np_diagnostics.erase(&object);
}

NonplanarTopDiagnostic nonplanar_top_diagnostic(const PrintObject &object)
{
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    const auto it = g_np_diagnostics.find(&object);
    return it == g_np_diagnostics.end() ? NonplanarTopDiagnostic{} : it->second;
}

// Shell planning removes planar slices. Preserve the complete old slice state
// until ordered extrusion and travel clearances have both been accepted.
struct SliceTransaction {
    struct Saved {
        Layer *layer;
        std::vector<Surfaces> regions;
        std::vector<ExPolygons> raw_regions;
        ExPolygons slices, extrudable, floor;
        std::vector<BoundingBox> boxes;
    };
    std::vector<Saved> saved;
    bool committed = false;
    explicit SliceTransaction(PrintObject &object) {
        for (Layer *layer : object.layers()) {
            Saved s{layer, {}, {}, layer->lslices, layer->lslices_extrudable,
                    layer->lslices_with_floor, layer->lslices_bboxes};
            for (const LayerRegion *region : layer->regions()) {
                s.regions.push_back(region->slices.surfaces);
                s.raw_regions.push_back(region->raw_slices);
            }
            saved.push_back(std::move(s));
        }
    }
    ~SliceTransaction() { if (!committed) restore(); }
    void restore() {
        for (Saved &s : saved) {
            for (size_t i = 0; i < s.regions.size(); ++i) {
                s.layer->get_region(int(i))->slices.surfaces = std::move(s.regions[i]);
                s.layer->get_region(int(i))->raw_slices = std::move(s.raw_regions[i]);
            }
            s.layer->lslices = std::move(s.slices);
            s.layer->lslices_extrudable = std::move(s.extrudable);
            s.layer->lslices_with_floor = std::move(s.floor);
            s.layer->lslices_bboxes = std::move(s.boxes);
        }
        saved.clear();
        committed = true;
    }
};

// Generate candidate-native beads without touching live layer paths, surfaces
// or step state. Neighbor slices stay read-only; the clone exposes the same
// curved clearance boundary that committed perimeter generation will use.
class NativeClearanceLayer final : public Layer {
public:
    std::shared_ptr<const ExPolygons> cut;
    const bool width_probe;
    NativeClearanceLayer(const Layer &source, const ExPolygons &removed, bool width_only = false) :
        Layer(source.id(), const_cast<PrintObject *>(source.object()), source.height,
              source.print_z, source.slice_z), cut(std::make_shared<ExPolygons>(removed)), width_probe(width_only)
    {
        lower_layer = source.lower_layer;
        upper_layer = source.upper_layer;
        lslices = source.lslices;
        lslices_extrudable = source.lslices_extrudable;
        lslices_with_floor = source.lslices_with_floor;
        lslices_bboxes = source.lslices_bboxes;
        for (const LayerRegion *region : source.regions()) {
            LayerRegion *copy = add_region(&region->region());
            copy->slices = region->slices;
            copy->raw_slices = to_expolygons(region->slices.surfaces);
        }
    }
    ~NativeClearanceLayer() override = default;
};

bool nonplanar_width_probe(const Layer &layer)
{
    const auto *candidate = dynamic_cast<const NativeClearanceLayer *>(&layer);
    return candidate && candidate->width_probe;
}

// A native bead can reach into the tool corridor from a centerline outside it.
// Extend only the staircase correction by the measured native bead radius;
// the true model section and all foreign material regions remain untouched.
static void correct_native_transition_reach(PrintObject &object, NpCached &cached, const CurvedTopProgress &progress)
{
    // Reuse the same unshrunk model sections as the transition preflight.
    // Native perimeters still use each layer's current, corrected neighbors.
    std::vector<size_t> active_layers;
    for (size_t li = 0; li < cached.transition_corridors.size(); ++li) {
        if (cached.transition_corridors[li].empty()) continue;
        if (object.print()->canceled()) throw CanceledException();
        active_layers.push_back(li);
    }
    for (size_t index = 0; index < active_layers.size(); ++index) {
        if (progress) progress(CurvedTopPhase::PrepareClearance, index, active_layers.size());
        if (object.print()->canceled()) throw CanceledException();
        const size_t li = active_layers[index];
        Layer &layer = *object.layers()[li];
        NativeClearanceLayer native(layer, cached.cut.at(li), true);
        native.make_perimeters();
        const ExPolygons &section = cached.transition_sections.at(li);
        bool changed = false;
        for (const auto &[ri, corridor] : cached.transition_corridors[li]) {
            if (object.print()->canceled()) throw CanceledException();
            if (ri >= native.regions().size()) continue;
            const LayerRegion &region = *native.regions()[ri];
            std::vector<const ExtrusionPath *> paths;
            collect_paths(&region.perimeters, paths);
            collect_paths(&region.thin_fills, paths);
            double radius = 0.;
            for (const ExtrusionPath *path : paths)
                if (std::isfinite(path->width)) radius = std::max(radius, 0.5 * path->width);
            if (radius <= 0.) continue;
            const ExPolygons seam = offset_ex(corridor, float(scale_(radius)), jtRound);
            Surfaces kept;
            for (const Surface &surface : layer.regions()[ri]->slices.surfaces) {
                const ExPolygons removed = diff_ex(intersection_ex(surface.expolygon, seam), section);
                if (removed.empty()) {
                    kept.push_back(surface);
                    continue;
                }
                append(cached.cut[li], removed);
                for (ExPolygon &polygon : diff_ex(surface.expolygon, removed))
                    kept.emplace_back(surface, std::move(polygon));
                changed = true;
            }
            layer.regions()[ri]->slices.surfaces = std::move(kept);
        }
        if (!changed) continue;
        cached.cut[li] = union_ex(cached.cut[li]);
        Polygons retained;
        for (const LayerRegion *region : layer.regions())
            append(retained, to_polygons(region->slices.surfaces));
        layer.lslices = union_ex(retained);
        layer.lslices_bboxes.clear();
        for (const ExPolygon &polygon : layer.lslices)
            layer.lslices_bboxes.push_back(get_extents(polygon));
    }
    cached.transition_corridors.clear();
    cached.transition_sections.clear();
}

struct NativeBead {
    PrintedToolpathObstacle obstacle;
    std::optional<ExtrusionRole> variable_role;
};

// Offsetting and unioning footprints is as independent as generating the
// native layer. Do both in its worker, retaining exact deposition order:
// variable paths first, then the planar envelopes by bead height.
static std::vector<NativeBead> native_beads(const Layer &layer, const ExPolygons &cut)
{
    NativeClearanceLayer native(layer, cut);
    native.make_perimeters();
    std::vector<NativeBead> beads;
    std::map<double, Polygons> coverage;
    for (const LayerRegion *region : native.regions()) {
        std::vector<const ExtrusionPath *> paths;
        collect_paths(&region->perimeters, paths);
        collect_paths(&region->thin_fills, paths);
        for (const ExtrusionPath *path : paths) {
            if (path->z_contoured) {
                // The writer uses the actual Z offsets at brick entrance
                // ramps. Keep the low end distinct from the high end.
                std::vector<Vec3d> points;
                points.reserve(path->polyline.points.size());
                for (const Point3 &point : path->polyline.points)
                    points.emplace_back(unscale<double>(point.x()), unscale<double>(point.y()),
                                        layer.print_z + unscale<double>(point.z()));
                if (points.size() >= 2)
                    beads.push_back({make_printed_toolpath_obstacle(points, path->width + 2. * EPSILON), path->role()});
                continue;
            }
            double top = layer.print_z;
            for (const Point3 &point : path->polyline.points)
                top = std::max(top, layer.print_z + unscale<double>(point.z()));
            append(coverage[top], path->polygons_covered_by_width(float(SCALED_EPSILON)));
        }
    }
    for (const auto &[top, polygons] : coverage)
        if (!polygons.empty())
            beads.push_back({PrintedToolpathObstacle(top, union_(polygons)), std::nullopt});
    return beads;
}

static bool shell_clearance_valid(const PrintObject &object, const NpCached &cached,
                                  const SequentialGantryGeometry &gantry, const indexed_triangle_set &mesh,
                                  std::string &failure, std::string &first_detailed_collision,
                                  std::vector<CurvedDomain> &rejected, std::vector<CurvedDomain> &rejected_owners,
                                  NonplanarTopFailure &failure_kind, std::shared_ptr<const NonplanarCollision> &witness,
                                  bool refine_locally, const CurvedTopProgress &progress, bool model_only)
{
    std::vector<const CurvedDomain *> failed_domains;
    std::vector<bool> fully_rejected(cached.domains.size(), false);
    bool detailed_collision_reported = false;
    std::map<std::pair<size_t, std::string>, size_t> collision_counts;
    auto reject_at = [&](const CurvedDomain *owner, const Vec3d &point, const Vec3d *start = nullptr, double width = 0., int course = -1) {
        if (owner == nullptr) {
            rejected.clear();
            return false;
        }
        const Point xy = Point::new_scale(point.x(), point.y());
        const CurvedDomain &domain = *owner;
        const size_t domain_index = size_t(owner - cached.domains.data());
        if (fully_rejected[domain_index]) return true;
        CurvedDomain excluded{{}, domain.min_z, domain.max_z, domain.layer};
        if (refine_locally && start != nullptr) {
            const Polyline segment(Points{Point::new_scale(start->x(), start->y()), xy});
            const double radius = 0.5 * width + cached.exclusion_padding;
            // Sub-grid round caps otherwise leave thousands of nearly
            // coincident edges in the next offset. Bound their chord error
            // in mm and grow outwards by the same amount. This mask only
            // selects candidates; it never alters the actual head sweep.
            excluded.footprint = intersection_ex(domain.footprint,
                offset(Polylines{segment}, float(scale_(radius + EPSILON)), jtRound, SCALED_EPSILON, etOpenRound));
        }
        // A transition failure, or a lifted segment outside its ownership
        // mask, rejects the whole owner. More capsules cannot expand it.
        const bool whole_domain = excluded.footprint.empty();
        // Restoring a planar foundation under just the obstructed lower
        // courses may save the roof. Rebuild and check the entire taper.
        if (!whole_domain && model_only && cached.taper_rejected_courses && course >= 0 && course + 1 < cached.curved_layers)
            excluded.first_allowed = course + 1;
        if (whole_domain) {
            fully_rejected[domain_index] = true;
            excluded.footprint = domain.footprint;
        }
        const auto found = std::find(failed_domains.begin(), failed_domains.end(), &domain);
        if (found == failed_domains.end()) {
            BOOST_LOG_TRIVIAL(info) << "Curved rejection domain " << size_t(owner - cached.domains.data()) <<
                ", owner layer " << domain.layer << ": " << failure;
            failed_domains.push_back(&domain);
            rejected.push_back(std::move(excluded));
            rejected_owners.push_back(domain);
        } else {
            // Collect independent exclusion capsules without repeatedly
            // re-clipping the growing union for every failed segment.
            CurvedDomain &previous = rejected[size_t(found - failed_domains.begin())];
            previous.first_allowed = std::max(previous.first_allowed, excluded.first_allowed);
            ExPolygons &footprint = previous.footprint;
            if (whole_domain)
                footprint = std::move(excluded.footprint);
            else
                footprint.insert(footprint.end(), std::make_move_iterator(excluded.footprint.begin()),
                                  std::make_move_iterator(excluded.footprint.end()));
        }
        return true;
    };
    std::vector<PrintedToolpathObstacle> obstacles;
    // A later segment may replace a clipped window. Keep the selected
    // window alive until that segment's exact query has completed.
    struct Selection {
        std::vector<const PrintedToolpathObstacle *> candidates;
        std::vector<size_t> indices;
        std::vector<std::shared_ptr<const PrintedToolpathObstacle>> windows;
    };
    constexpr size_t segment_batch = 8;
    std::array<Selection, segment_batch> selections;
    // Entries are immutable after append; the selector caches their bounds,
    // never their addresses, and refreshes pointers after vector growth.
    ToolheadObstacleBroadphase obstacle_filter(gantry);
    // A large native perimeter envelope can contain thousands of contours.
    // Nearby sub-millimetre moves repeatedly query the same tiny part of it.
    // Discard only vertices outside a box enclosing the full reachable sweep,
    // using the same winding-preserving reduction as intersection_clipped().
    // Keep sloped/variable-height beads and the exact collision tests intact.
    struct LocalEnvelope {
        BoundingBox window;
        std::shared_ptr<const PrintedToolpathObstacle> obstacle;
    };
    std::unordered_map<size_t, LocalEnvelope> local_envelopes;
    const NonplanarSelfClearance self_check(gantry);
    const auto &band_bounds = self_check.bounds();
    if (band_bounds.empty()) {
        failure = "curved shell has invalid toolhead geometry";
        rejected.clear();
        return false;
    }
    const auto select_obstacles = [&](const Vec3d &start, const Vec3d &end, Selection &selection) {
        auto &[candidate_obstacles, candidate_indices, windows] = selection;
        windows.clear();
        obstacle_filter.select(start, end, obstacles, candidate_obstacles, candidate_indices);
        if (local_envelopes.size() > 64) local_envelopes.clear();
        const double low_z = std::min(start.z(), end.z());
        const Point from = Point::new_scale(start.x(), start.y()), to = Point::new_scale(end.x(), end.y());
        for (size_t i = 0; i < candidate_obstacles.size(); ++i) {
            const auto &source = *candidate_obstacles[i];
            if (source.line_width != 0. || source.polygons.empty() ||
                (source.polygons.size() < 8 && source.polygons.front().points.size() < 128))
                continue;
            BoundingBox query;
            for (size_t j = 0; j < band_bounds.size(); ++j) {
                if (low_z + gantry.slices[j].height > source.top_z + EPSILON) continue;
                query.merge(band_bounds[j].min + from);
                query.merge(band_bounds[j].max + from);
                query.merge(band_bounds[j].min + to);
                query.merge(band_bounds[j].max + to);
            }
            if (!query.defined) continue;
            query.offset(SCALED_EPSILON + 3);
            auto &local = local_envelopes[candidate_indices[i]];
            if (!local.window.defined || !local.window.contains(query)) {
                local.window = query;
                local.window.offset(scale_(4.));
                auto clip = ClipperUtils::clip_clipper_polygons_with_subject_bbox(source.polygons, local.window);
                clip.erase(std::remove_if(clip.begin(), clip.end(), [](const Polygon &p) {
                    return p.points.size() < 3;
                }), clip.end());
                local.obstacle = std::make_shared<PrintedToolpathObstacle>(source.top_z, std::move(clip));
            }
            if (model_only && refine_locally) windows.push_back(local.obstacle);
            candidate_obstacles[i] = local.obstacle.get();
        }
    };
    const auto deposition_collision = [&](const Vec3d &start, const Vec3d &end, double height,
                                           const Selection &selection) {
        if (gantry.empty() || !start.allFinite() || !end.allFinite() || !std::isfinite(height) || height <= 0.)
            return check_nonplanar_deposition_clearance(start, end, gantry, obstacles, height);
        auto hit = check_nonplanar_deposition_clearance(start, end, gantry, selection.candidates, height);
        if (hit) {
            if (hit.obstacle_index >= selection.indices.size())
                return check_nonplanar_deposition_clearance(start, end, gantry, obstacles, height);
            hit.obstacle_index = selection.indices[hit.obstacle_index];
        }
        return hit;
    };
    const auto departure_collision = [&](const Vec3d &start, const Vec3d &end,
                                         const Vec3d &endpoint, double height) {
        auto &selection = selections.front();
        select_obstacles(start, end, selection);
        auto hit = check_nonplanar_departure_clearance(start, end, endpoint, gantry, selection.candidates, height);
        if (hit) {
            if (hit.obstacle_index >= selection.indices.size())
                return check_nonplanar_departure_clearance(start, end, endpoint, gantry, obstacles, height);
            hit.obstacle_index = selection.indices[hit.obstacle_index];
        }
        return hit;
    };
    std::vector<PrintedToolpathObstacle> native_bead_obstacles;
    std::vector<std::string> native_bead_sources;
    std::vector<bool> planar_obstacles;
    std::vector<const char *> obstacle_sources;
    Vec3d previous = Vec3d::Zero();
    bool have_previous = false;
    double previous_height = 0.;
    double printed_top = 0.;
    const PrintConfig &config = object.print()->config();
    const double maximum_z = config.nonplanar_virtual_max_z.value > 0. ?
        std::min(config.printable_height.value, config.nonplanar_virtual_max_z.value) : config.printable_height.value;
    std::vector<double> lowest_remaining_z(object.layers().size(), std::numeric_limits<double>::infinity());
    size_t last_owner = 0, path_count = 0, paths_checked = 0;
    for (const auto &shell : cached.shells) {
        last_owner = std::max(last_owner, shell.layer);
        std::vector<const ExtrusionPath *> paths;
        collect_paths(shell.shell.get(), paths);
        path_count += paths.size();
        for (const ExtrusionPath *path : paths)
            for (const Point3 &point : path->polyline.points)
                lowest_remaining_z[shell.layer] = std::min(lowest_remaining_z[shell.layer],
                    object.layers()[shell.layer]->print_z + unscale<double>(point.z()));
    }
    for (size_t li = last_owner; li > 0; --li)
        lowest_remaining_z[li - 1] = std::min(lowest_remaining_z[li - 1], lowest_remaining_z[li]);
    // These clones only read the final corrected neighbours. Generate native
    // perimeters (often most of this check) concurrently, but consume them and
    // report errors in deposition order. Keep at most four clones alive.
    constexpr size_t native_batch = 4;
    std::array<std::vector<NativeBead>, native_batch> prepared;
    std::array<std::exception_ptr, native_batch> native_errors;
    const auto needs_native = [&](size_t li) {
        const Layer &layer = *object.layers()[li];
        return !model_only && !layer.lslices.empty() &&
            (!cached.cut.at(li).empty() || layer.print_z + layer.height >= lowest_remaining_z[li] - EPSILON);
    };
    std::vector<size_t> native_layers_needed;
    for (size_t i = 0; i <= last_owner; ++i)
        if (needs_native(i)) native_layers_needed.push_back(i);
    size_t next_native = 0;
    for (size_t li = 0; li <= last_owner && li < object.layers().size(); ++li) {
        if (object.print()->canceled()) throw CanceledException();
        const bool with_native = next_native < native_layers_needed.size() && native_layers_needed[next_native] == li;
        if (with_native && next_native % native_batch == 0) {
            const size_t end = std::min(native_layers_needed.size(), next_native + native_batch);
            size_t completed = next_native;
            std::mutex report_mutex;
            if (progress) progress(CurvedTopPhase::NativeWalls, completed, native_layers_needed.size());
            tbb::parallel_for(next_native, end, [&](size_t j) {
                const size_t i = native_layers_needed[j];
                try {
                    prepared[j % native_batch] = native_beads(*object.layers()[i], cached.cut.at(i));
                } catch (const InvalidArgument &) {
                    native_errors[j % native_batch] = std::current_exception();
                }
                if (progress) {
                    std::lock_guard<std::mutex> lock(report_mutex);
                    progress(CurvedTopPhase::NativeWalls, ++completed, native_layers_needed.size());
                }
            });
        }
        // Ordinary paths between owner layers are routed by the G-code writer;
        // only shell-to-shell transitions on this layer are ordered here.
        have_previous = false;
        const Layer &layer = *object.layers()[li];
        if (!layer.lslices.empty()) {
            if (model_only && !cached.transition_corridors[li].empty())
                obstacles.emplace_back(layer.print_z, to_polygons(intersection_ex(layer.lslices, cached.transition_sections[li])));
            else
                obstacles.emplace_back(layer.print_z, to_polygons(layer.lslices));
            planar_obstacles.push_back(true);
            obstacle_sources.push_back("slice envelope");
            // A native layer can only obstruct the current or a later shell.
            // Their connecting routes never descend below either endpoint.
            // One native layer of headroom includes raised brick perimeters.
            // Still validate native topology wherever the shell clipped it.
            if (with_native) {
                const size_t slot = next_native++ % native_batch;
                auto native = std::move(prepared[slot]);
                try {
                    if (native_errors[slot]) std::rethrow_exception(native_errors[slot]);
                } catch (const InvalidArgument &error) {
                    failure = "native perimeter generation could not validate the clipped curved foundation at layer " +
                        std::to_string(li) + ": " +
                        std::string(error.what());
                    failure_kind = NonplanarTopFailure::Geometry;
                    rejected.clear();
                    return false;
                }
                for (NativeBead &bead : native) {
                    obstacles.push_back(std::move(bead.obstacle));
                    native_bead_obstacles.push_back(obstacles.back());
                    native_bead_sources.push_back("layer " + std::to_string(li) + ", " +
                        (bead.variable_role ? ExtrusionEntity::role_to_string(*bead.variable_role) + ", variable Z" :
                                              "flat perimeter/thin-fill envelope"));
                    planar_obstacles.push_back(!bead.variable_role);
                    obstacle_sources.push_back(bead.variable_role ? "native 3D bead" : "native bead");
                    printed_top = std::max(printed_top, obstacles.back().top_z);
                }
            }
        }
        printed_top = std::max(printed_top, layer.print_z);
        for (const auto &shell : cached.shells) {
            if (shell.layer != li) continue;
            std::vector<const ExtrusionPath *> paths;
            collect_paths(shell.shell.get(), paths);
            for (const ExtrusionPath *path : paths) {
                if (progress) progress(CurvedTopPhase::CheckClearance, paths_checked++, path_count);
                if (object.print()->canceled()) throw CanceledException();
                std::vector<Vec3d> points;
                for (const Point3 &p : path->polyline.points)
                    points.emplace_back(unscale<double>(p.x()), unscale<double>(p.y()),
                                        layer.print_z + unscale<double>(p.z()));
                if (points.size() < 2) continue;
                for (const Vec3d &p : points)
                    if (!p.allFinite() || p.z() < 0. || p.z() > maximum_z) {
                        rejected.clear();
                        return false;
                    }
                ToolheadCollision collision;
                size_t collision_segment = 0;
                const auto provenance = cached.path_domains.find(path);
                const CurvedDomain *owner = provenance != cached.path_domains.end() &&
                    provenance->second.domain < cached.domains.size() && cached.domains[provenance->second.domain].layer == li ?
                    &cached.domains[provenance->second.domain] : nullptr;
                const bool already_rejected = owner != nullptr && fully_rejected[size_t(owner - cached.domains.data())];
                std::vector<size_t> failed_segments;
                bool self_collision = false;
                if (!model_only && !already_rejected) {
                    collision = self_check.check(points, path->width, path->height,
                        &collision_segment, [&object] {
                            if (object.print()->canceled()) throw CanceledException();
                        });
                    if (collision) {
                        if (collision_segment == 0 || collision_segment >= points.size()) {
                            failure = "curved shell has invalid self-clearance geometry";
                            rejected.clear();
                            return false;
                        }
                        self_collision = true;
                        failed_segments.push_back(collision_segment);
                        ++collision_counts[{collision.slice_index, "own curved path prefix"}];
                    }
                }
                // Only the model preflight has immutable polygons (no lazy
                // bead footprints). Local refinement always checks every
                // segment. Select windows and consume results in source
                // order so parallelism cannot alter witnesses or retries.
                for (size_t i = 1; !already_rejected && i < points.size() && (!collision || refine_locally);) {
                    const size_t count = model_only && refine_locally ? std::min(segment_batch, points.size() - i) : 1;
                    std::array<ToolheadCollision, segment_batch> hits;
                    for (size_t j = 0; j < count; ++j) {
                        if (object.print()->canceled()) throw CanceledException();
                        select_obstacles(points[i+j-1], points[i+j], selections[j]);
                    }
                    const auto check_segment = [&](size_t j) {
                        hits[j] = deposition_collision(points[i+j-1], points[i+j], path->height, selections[j]);
                    };
                    if (count == 1)
                        check_segment(0);
                    else
                        tbb::parallel_for(size_t(0), count, check_segment);
                    for (size_t j = 0; j < count; ++j) {
                        const auto &hit = hits[j];
                        if (!hit) continue;
                        ++collision_counts[{hit.slice_index, hit.obstacle_index < obstacle_sources.size() ?
                            obstacle_sources[hit.obstacle_index] : "unknown"}];
                        failed_segments.push_back(i + j);
                        if (!collision) { collision = hit; collision_segment = i + j; }
                    }
                    i += count;
                }
                if (collision) {
                    if (!witness && collision_segment > 0 && collision_segment < points.size()) {
                        const auto keep = [&](const PrintedToolpathObstacle &obstacle) {
                            witness = std::make_shared<NonplanarCollision>(points[collision_segment - 1],
                                points[collision_segment], gantry, collision.slice_index, obstacle);
                        };
                        if (self_collision && collision.obstacle_index < points.size() - 1)
                            keep(make_printed_toolpath_obstacle({points[collision.obstacle_index],
                                points[collision.obstacle_index + 1]}, path->width));
                        else if (!self_collision && collision.obstacle_index < obstacles.size())
                            keep(obstacles[collision.obstacle_index]);
                    }
                    if (self_collision) {
                        failure = "curved shell intersects its own earlier extrusion at owner layer " +
                            std::to_string(li) + ", segment " + std::to_string(collision_segment) +
                            ", prior segment " + std::to_string(collision.obstacle_index) +
                            ", gantry band " + std::to_string(collision.slice_index);
                    } else
                        failure = "curved shell extrusion collides at owner layer " + std::to_string(li) +
                        ", obstacle " + std::to_string(collision.obstacle_index) +
                        " (" + (collision.obstacle_index < obstacle_sources.size() ?
                            obstacle_sources[collision.obstacle_index] : "unknown") + ")" +
                        ", gantry band " + std::to_string(collision.slice_index) + ", nozzle Z " +
                        std::to_string(points[collision_segment].z()) + ", obstacle top " +
                        std::to_string(collision.obstacle_index < obstacles.size() ? obstacles[collision.obstacle_index].top_z : -1.) +
                        ", XY " + std::to_string(points[collision_segment].x()) + ", " +
                        std::to_string(points[collision_segment].y()) + ", segment start Z " +
                        std::to_string(points[collision_segment - 1].z()) + ", path height " +
                        std::to_string(path->height) + ", role " + ExtrusionEntity::role_to_string(path->role());
                    if (!model_only && !self_collision && !detailed_collision_reported && collision.obstacle_index < planar_obstacles.size() &&
                        planar_obstacles[collision.obstacle_index]) {
                        detailed_collision_reported = true;
                        // Distinguish a discretized stair from real neighboring
                        // geometry. Only the former can be corrected by clipping;
                        // the latter requires a different deposition order.
                        const auto &obstacle = obstacles[collision.obstacle_index];
                        MeshSlicingParamsEx params;
                        params.closing_radius = object.config().slice_closing_radius.value;
                        const auto sections = slice_mesh_ex(mesh,
                            {float(obstacle.top_z - object.slicing_parameters().object_print_z_min - 1e-4)}, params);
                        const Polygons modeled = sections.empty() ? Polygons{} :
                            to_polygons(intersection_ex(obstacle.footprint(), to_polygons(sections.front())));
                        const std::vector<PrintedToolpathObstacle> modeled_obstacles{{obstacle.top_z, modeled}};
                        const bool modeled_collision = bool(check_nonplanar_deposition_clearance(
                            points[collision_segment - 1], points[collision_segment], gantry, modeled_obstacles, path->height));
                        failure += modeled_collision ? "; obstruction includes modeled material" :
                            "; obstruction is a planar staircase outside the modeled top section";
                        // Diagnostic only: a filled slice is conservative for
                        // sparse regions. Distinguish it from an independently
                        // generated native perimeter without relaxing acceptance.
                        const auto native_collision = check_nonplanar_deposition_clearance(
                            points[collision_segment - 1], points[collision_segment], gantry,
                            native_bead_obstacles, path->height);
                        failure += native_collision ? "; native perimeter corroborates collision" :
                            "; no native perimeter corroboration (infill not generated)";
                        if (native_collision && native_collision.obstacle_index < native_bead_obstacles.size()) {
                            const auto &native = native_bead_obstacles[native_collision.obstacle_index];
                            failure += " (band " + std::to_string(native_collision.slice_index) +
                                ", bead top " + std::to_string(native.top_z) + ", " +
                                native_bead_sources[native_collision.obstacle_index] + ")";
                        }
                        BOOST_LOG_TRIVIAL(info) << "Curved clearance first detailed collision: " << failure;
                        if (first_detailed_collision.empty())
                            first_detailed_collision = failure;
                    }
                    for (size_t segment : failed_segments)
                        if (!reject_at(owner, points[segment], &points[segment - 1], path->width,
                                       owner ? provenance->second.course : -1)) return false;
                }
                if (model_only)
                    continue;
                ToolheadCollision travel_collision;
                bool travel_failed = false;
                Vec3d rejected_start = Vec3d::Zero(), rejected_end = Vec3d::Zero();
                // One rejection rolls back the complete candidate. Continue
                // collecting independent deposition failures for the retry,
                // but don't plan thousands of travels that won't be used.
                // An accepted pass checks every connection from scratch.
                const bool check_travel = failed_domains.empty() && have_previous;
                if (check_travel && plan_nonplanar_transition(previous, points.front(), printed_top,
                        maximum_z, 0.2,
                        [&](const Vec3d &a, const Vec3d &b) {
                            ToolheadCollision hit = departure_collision(a, b, previous, previous_height);
                            // The complete upcoming extrusion has already passed
                            // deposition clearance. Its exact start may be reached
                            // by a vertical settle with the same bounded tip contact.
                            if (hit && b.z() < a.z())
                                hit = departure_collision(b, a, points.front(), path->height);
                            if (hit) { travel_collision = hit; rejected_start = a; rejected_end = b; }
                            return !hit;
                        }).empty()) {
                    travel_failed = true;
                    failure = "no clear curved-shell connecting travel from Z " + std::to_string(previous.z()) +
                        " to " + std::to_string(points.front().z()) + ", rejected move Z " +
                        std::to_string(rejected_start.z()) + " to " + std::to_string(rejected_end.z()) +
                        ", obstacle " + std::to_string(travel_collision.obstacle_index) +
                        ", gantry band " + std::to_string(travel_collision.slice_index);
                    if (!reject_at(owner, points.front())) return false;
                }
                // Keep every candidate bead as an obstacle, even in a rejected
                // domain. This pass never certifies a partly failed candidate;
                // all rejected areas are restored and the whole plan rechecked.
                obstacles.push_back(make_printed_toolpath_obstacle(points, path->width));
                planar_obstacles.push_back(false);
                obstacle_sources.push_back("curved bead");
                for (const Vec3d &p : points) printed_top = std::max(printed_top, p.z());
                previous = points.back();
                previous_height = path->height;
                // An already rejected candidate has no validated departure
                // from this path. Do not blame the next patch for that
                // impossible departure: this entire pass is rolled back and
                // the remaining paths and their new connections are rechecked.
                have_previous = !already_rejected && !collision && !travel_failed;
            }
        }
    }
    // Thousands of small failed segments can belong to different patches.
    // Process independent owners together, keeping every owner's entire
    // polygon input and its ordering unchanged. Bound concurrent Clipper
    // allocations, just as for the native wall batch above.
    const size_t workers = std::min(native_batch, rejected.size());
    tbb::parallel_for(size_t(0), workers, [&](size_t worker) {
        for (size_t i = worker; i < rejected.size(); i += workers) {
            if (object.print()->canceled()) throw CanceledException();
            rejected[i].footprint = union_ex(rejected[i].footprint);
        }
    });
    for (const auto &[source, count] : collision_counts)
        BOOST_LOG_TRIVIAL(info) << "Curved clearance collisions: band " << source.first << ", " <<
            source.second << ", segments " << count;
    if (progress) progress(CurvedTopPhase::CheckClearance, path_count, path_count);
    return failed_domains.empty();
}

// A band is only a conservative ordering device. Near a crest the contact
// limit may allow more of one stroke to run continuously. Join contiguous
// pieces of one lifted line only after testing every inverted dependency:
// delaying an early piece adds obstacles to it, advancing a late piece
// adds an obstacle to the intervening beads. Preserve entry and exit.
// No XYZ segment or flow moves to a different road. The ordinary full
// check below still validates deposition, self-contact and all new travels.
static void join_finishing_strokes(NonplanarBandSchedule &schedule, double owner_z,
                                   const SequentialGantryGeometry &gantry, const NonplanarSelfClearance &head, double quantum,
                                   const std::function<void()> &cancel, bool graded)
{
    auto &paths = schedule.paths;
    if (schedule.band_height <= 0. || paths.size() < 3) return;
    const double margin = 2. * quantum + 8. * SCALING_FACTOR;
    const auto at = [owner_z](const Point3 &p) {
        return Vec3d(unscale<double>(p.x()), unscale<double>(p.y()), owner_z + unscale<double>(p.z()));
    };
    // Bound work even for a dense surface full of short moves.
    size_t budget = 8000000;
    struct Extent {
        BoundingBox box;
        coord_t low = std::numeric_limits<coord_t>::max();
        coord_t high = std::numeric_limits<coord_t>::lowest();
        void add(const ExtrusionPath &path) {
            for (const Point3 &p : path.polyline.points) {
                box.merge(p.to_point());
                low = std::min(low, p.z());
                high = std::max(high, p.z());
            }
        }
    };
    std::vector<Extent> bounds(paths.size());
    for (size_t i = 0; i < paths.size(); ++i) bounds[i].add(paths[i].path);
    std::vector<PrintedToolpathObstacle> obstacles;
    const auto clear_after = [&](size_t next, size_t previous) {
        if (budget == 0) return false;
        --budget;
        const auto &piece = paths[next].path, &other = paths[previous].path;
        const double height = unscale<double>(bounds[previous].high) - unscale<double>(bounds[next].low) + margin;
        if (height < schedule.band_height) return true;
        BoundingBox near = bounds[next].box;
        near.offset(coord_t(scale_(head.maximum_xy_reach(height) + .5 * other.width + margin)));
        if (!near.overlap(bounds[previous].box)) return true;
        const auto &line = other.polyline.points, &points = piece.polyline.points;
        if (budget / (line.size() - 1) < points.size() - 1) return false;
        budget -= (line.size() - 1) * (points.size() - 1);
        obstacles.clear();
        const Vec3d pad(0., 0., margin);
        for (size_t s = 1; s < line.size(); ++s)
            obstacles.push_back(make_printed_toolpath_obstacle(
                {at(line[s - 1]) + pad, at(line[s]) + pad}, other.width + 2. * margin));
        for (size_t s = 1; s < points.size(); ++s)
            if (check_nonplanar_deposition_clearance(at(points[s - 1]), at(points[s]), gantry, obstacles, piece.height))
                return false;
        return true;
    };
    std::vector<bool> joined(paths.size(), false);
    for (size_t i = paths.size() - 1; i-- > 1 && budget > 0;) {
        cancel();
        const auto &piece = paths[i].path;
        if (piece.role() != erTopSolidInfill && !graded) continue;
        const auto &points = piece.polyline.points;
        size_t j = i + 1;
        for (; j < paths.size() && budget > 0; ++j) {
            --budget;
            if (joined[j] || paths[j].source_index != paths[i].source_index) continue;
            const auto &other = paths[j].path.polyline.points;
            if (points.front() == other.back() || points.back() == other.front()) break;
        }
        if (j == paths.size() || budget == 0) continue;
        const bool follow = points.front() == paths[j].path.polyline.points.back();
        if (follow && (j + 1 == paths.size() || !clear_after(i, j))) continue;
        bool postpone = true, advance = j + 1 < paths.size();
        for (size_t k = i + 1; k < j && (postpone || advance); ++k) {
            if (joined[k]) continue;
            postpone = postpone && clear_after(i, k);
            advance = advance && clear_after(k, j);
        }
        if (!postpone && !advance) continue;
        const size_t dst = postpone ? j : i, src = postpone ? i : j;
        auto &to = paths[dst].path;
        const auto &from = paths[src].path;
        auto &out = to.polyline.points;
        const auto &add = from.polyline.points;
        // Keep the original direction even when both ends of a closed
        // stroke meet; the tested fragment order fixes its starting point.
        if (postpone == follow) {
            out.insert(out.end(), add.begin() + 1, add.end());
            to.np_flow.insert(to.np_flow.end(), from.np_flow.begin(), from.np_flow.end());
        } else {
            out.insert(out.begin(), add.begin(), add.end() - 1);
            to.np_flow.insert(to.np_flow.begin(), from.np_flow.begin(), from.np_flow.end());
        }
        bounds[dst].add(from);
        joined[src] = true;
    }
    size_t retained = 0;
    for (size_t i = 0; i < paths.size(); ++i)
        if (!joined[i]) {
            if (retained != i) paths[retained] = std::move(paths[i]);
            bounds[retained] = bounds[i];
            ++retained;
        }
    paths.erase(paths.begin() + retained, paths.end());
    if (!graded) return;

    // A low-to-high band can alternate between both shoulders of a long
    // crown. Moving a stroke earlier changes *three* connectors. Keep
    // nearby strokes together and don't trade them for more long jumps.
    const auto link = [&](size_t a, size_t b, int &jumps) {
        const auto &next = paths[b].path;
        const Vec3d delta = at(paths[a].path.polyline.points.back()) - at(next.polyline.points.front());
        const double length = delta.norm();
        if (length >= 2. * next.width || std::abs(delta.z()) > next.height) ++jumps;
        return length;
    };
    for (size_t i = 1; i + 2 < paths.size() && budget; ++i) {
        cancel();
        size_t best = i;
        double saving = 0.;
        for (size_t j = i + 1; j < std::min(paths.size() - 1, i + 64) && budget; ++j) {
            --budget;
            int before = 0, after = 0;
            const double old_length = link(i - 1, i, before) + link(j - 1, j, before) + link(j, j + 1, before);
            const double new_length = link(i - 1, j, after) + link(j, i, after) + link(j - 1, j + 1, after);
            if (after > before || old_length - new_length <= saving + quantum) continue;
            size_t k = i;
            while (k < j && clear_after(k, j)) ++k;
            if (k == j) {
                best = j;
                saving = old_length - new_length;
            }
        }
        if (best != i) {
            std::rotate(paths.begin() + i, paths.begin() + best, paths.begin() + best + 1);
            std::rotate(bounds.begin() + i, bounds.begin() + best, bounds.begin() + best + 1);
        }
    }
}

static void repair_self_colliding_courses(const PrintObject &object, NpCached &cached,
                                          const SequentialGantryGeometry &gantry, const CurvedTopProgress &progress)
{
    // This repair only changes ordering inside one Cartesian curved course.
    // Other frames and ironing retain their existing handling and safety gates.
    if (np_frame_tilt_deg(object) > 1e-6) return;
    constexpr size_t max_course_fragments = 16384;
    size_t remaining_fragments = 65536;
    const double quantum = 1. / GCodeFormatter::pow_10[
        GCodeFormatter::xyz_digits(object.print()->config().high_precision_gcode.value)];
    const auto cancel = [&object] {
        if (object.print()->canceled()) throw CanceledException();
    };
    struct Course {
        size_t layer;
        ExtrusionEntityCollection *paths;
    };
    std::vector<Course> courses;
    for (const NpCached::Shell &shell : cached.shells)
        for (ExtrusionEntity *entity : shell.shell->entities) {
            cancel();
            auto *course = dynamic_cast<ExtrusionEntityCollection *>(entity);
            if (course && course->no_sort) courses.push_back({shell.layer, course});
        }
    struct Repair {
        std::vector<NpCached::Origin> domains;
        NonplanarBandSchedule schedule;
    };
    const NonplanarSelfClearance self_check(gantry);
    const auto plan = [&](const Course &course, size_t fragment_budget) -> std::optional<Repair> {
        const double owner_z = object.layers()[course.layer]->print_z;
        std::vector<const ExtrusionPath *> paths;
        std::vector<NpCached::Origin> domains;
        size_t source_segments = 0;
        for (const ExtrusionEntity *child : course.paths->entities) {
            cancel();
            const auto *path = dynamic_cast<const ExtrusionPath *>(child);
            if (!path || !path->nonplanar_shell || path->role() == erIroning) return std::nullopt;
            if (path->polyline.points.size() < 2 ||
                path->polyline.points.size() - 1 > fragment_budget - source_segments) return std::nullopt;
            source_segments += path->polyline.points.size() - 1;
            const auto &owners = std::as_const(cached.path_domains);
            const auto owner = owners.find(path);
            if (owner == owners.end() || owner->second.domain >= cached.domains.size() ||
                cached.domains[owner->second.domain].layer != course.layer) return std::nullopt;
            paths.push_back(path);
            domains.push_back(owner->second);
        }
        if (paths.empty() || paths.size() > fragment_budget) return std::nullopt;
        bool self_collision = false;
        for (const ExtrusionPath *path : paths) {
            std::vector<Vec3d> points;
            points.reserve(path->polyline.points.size());
            for (const Point3 &point : path->polyline.points) {
                cancel();
                points.emplace_back(unscale<double>(point.x()), unscale<double>(point.y()),
                                    owner_z + unscale<double>(point.z()));
            }
            size_t segment = 0;
            if (self_check.check(points, path->width, path->height, &segment, cancel)) {
                self_collision = segment > 0;
                break;
            }
        }
        if (!self_collision && paths.size() > 1) {
            constexpr size_t max_course_pairs = 262144;
            const auto interpath_collision = nonplanar_course_has_interpath_collision(
                paths, owner_z, gantry, fragment_budget, max_course_pairs, cancel);
            self_collision = interpath_collision.value_or(false);
        }
        if (!self_collision) return std::nullopt;
        auto schedule = schedule_nonplanar_course_bands(paths, owner_z, gantry, quantum,
            fragment_budget, cancel);
        if (!schedule || schedule->paths.empty() || schedule->paths.size() > fragment_budget ||
            std::any_of(schedule->paths.begin(), schedule->paths.end(),
                [&](const auto &fragment) { return fragment.source_index >= domains.size(); })) return std::nullopt;
        if (cached.curved_layers == 1 && cached.taper_rejected_courses)
            join_finishing_strokes(*schedule, owner_z, gantry, self_check, quantum, cancel, cached.graded_courses > 0);
        return Repair{std::move(domains), std::move(*schedule)};
    };

    // Prepare independent repairs concurrently only while each worker is
    // guaranteed the same budget it would receive in serial order. Apply in
    // original course order, retaining ownership and exact acceptance checks.
    for (size_t first = 0; first < courses.size() && remaining_fragments > 0;) {
        if (progress) progress(CurvedTopPhase::RepairCourses, first, courses.size());
        const size_t count = std::min({size_t(4), courses.size() - first,
                                       std::max(size_t(1), remaining_fragments / max_course_fragments)});
        const size_t budget = std::min(max_course_fragments, remaining_fragments);
        std::array<std::optional<Repair>, 4> repairs;
        if (count == 1)
            repairs[0] = plan(courses[first], budget);
        else
            tbb::parallel_for(size_t(0), count, [&](size_t i) { repairs[i] = plan(courses[first + i], budget); });
        for (size_t i = 0; i < count; ++i) {
            if (!repairs[i]) continue;
            auto &[domains, schedule] = *repairs[i];
            const Course &course = courses[first + i];
            std::vector<std::unique_ptr<ExtrusionPath>> replacement;
            std::vector<NpCached::Origin> replacement_domains;
            std::vector<ExtrusionEntity *> entities;
            replacement.reserve(schedule.paths.size());
            replacement_domains.reserve(schedule.paths.size());
            entities.reserve(schedule.paths.size());
            for (auto &fragment : schedule.paths) {
                replacement.push_back(std::make_unique<ExtrusionPath>(std::move(fragment.path)));
                replacement_domains.push_back(domains[fragment.source_index]);
                entities.push_back(replacement.back().get());
            }
            // Original allocations remain alive until every new source-domain
            // association is established. Erase their keys before deletion so
            // later allocator address reuse cannot inherit stale ownership.
            for (const ExtrusionEntity *path : course.paths->entities)
                cached.path_domains.erase(static_cast<const ExtrusionPath *>(path));
            for (size_t i = 0; i < replacement.size(); ++i)
                cached.path_domains.emplace(replacement[i].get(), replacement_domains[i]);
            course.paths->entities.swap(entities);
            for (auto &path : replacement) path.release();
            for (ExtrusionEntity *old : entities) delete old;
            remaining_fragments -= schedule.paths.size();
            BOOST_LOG_TRIVIAL(info) << "Curved course band repair: owner " << course.layer << ", " <<
                domains.size() << " paths to " << schedule.paths.size() << " fragments, band " << schedule.band_height;
        }
        first += count;
    }
}

// A late shell can be boxed in by the walls printed above its low edge.
// Only reschedule a single, solid-backed roof in a single Cartesian print.
// Keep the original paths until after the usual late order and all its
// same-course repairs have failed. Never move a course across a dependency.
static bool can_split_foundation(const PrintObject &object, const NpCached &cached)
{
    if (cached.curved_layers != 1 || cached.shells.size() != 1 || cached.domains.size() != 1 ||
        cached.shells.front().shell->entities.size() != 1 || object.num_printing_regions() != 1 ||
        object.print()->num_object_instances() != 1 || object.print()->object_extruders().size() != 1 ||
        object.has_support_material() || object.print()->config().belt_printer.value || np_frame_tilt_deg(object) > 1e-6 ||
        object.print()->nonplanar_support_tool_floor() > 0. || solid_layers_under_shell(object, 1) < 1)
        return false;

    const auto &config = object.printing_region(0).config();
    if (config.perimeter_layering.value != PerimeterLayeringMode::Standard ||
        config.top_surface_z_mode.value != TopSurfaceZMode::Disabled || config.zaa_enabled.value ||
        config.seam_slope_type.value != SeamScarfType::None)
        return false;

    const double h = object.config().layer_height.value;
    const auto &layers = object.layers();
    if (!std::isfinite(h) || h <= EPSILON || layers.size() < 3) return false;
    for (size_t i = 0; i < layers.size(); ++i)
        if (std::abs(layers[i]->height - h) > SCALING_FACTOR ||
            std::abs(layers[i]->print_z - h * (i + 1)) > SCALING_FACTOR) return false;
    size_t remaining = 4096;
    std::vector<const ExtrusionPath *> paths;
    collect_paths(cached.shells.front().shell.get(), paths);
    for (const auto *path : paths) {
        const auto &points = path->polyline.points;
        if (path->role() == erIroning || !path->nonplanar_shell || !path->z_contoured ||
            !path->np_flow.empty() || std::abs(path->height - h) > SCALING_FACTOR ||
            points.size() < 2 || points.size() > remaining) return false;
        remaining -= points.size();
    }
    return !paths.empty();
}

// A very narrow projection may give a thin U-turn two *full-width*
// perimeter beads. Merge only exact, opposing straight runs at matching
// heights. The centred bead covers the complete original pair; its wider
// footprint still has to pass the same bearing and clearance tests.
static void collect_foundation_roads(const ExtrusionPath &path, ExtrusionPaths &out)
{
    const auto &points = path.polyline.points;
    size_t from = 0;
    const auto keep = [&](size_t end) {
        if (end > from)
            out.emplace_back(Polyline3(Points3(points.begin() + from, points.begin() + end + 1)), path);
    };
    if (path.role() == erExternalPerimeter) {
        for (size_t j = 0; j + 3 < points.size(); ++j) {
            const auto &a = points[j], &b = points[j + 1], &c = points[j + 2], &d = points[j + 3];
            const Vec2d along = (b.head<2>() - a.head<2>()).cast<double>();
            const Vec2d span = (c.head<2>() - b.head<2>()).cast<double>();
            const double width = unscale_(span.norm());
            if (width <= EPSILON || width > .25 * path.width || unscale_(along.norm()) < 2. * path.width ||
                c.z() != b.z() || a.z() != d.z() || along.dot(span) != 0. ||
                (c.head<2>() - d.head<2>()).cast<double>() != along) continue;
            keep(j);
            const Point3 start = Line3(b, c).midpoint(), end = Line3(a, d).midpoint();
            out.emplace_back(Polyline3(Points3{start, end}), path);
            out.back().width += width;
            out.back().mm3_per_mm += width * path.height;
            j += 2;
            from = j + 1;
        }
    }
    keep(points.size() - 1);
}

// The clipped foundation samples the model at the middle of each layer, so
// its print height changes at half-layer boundaries. A road in [Z, Z+h]
// can print after layer Z, before the next native walls. Its supporting
// plane is Z-h for the lower half of the interval and Z for the upper half.
static bool split_foundation(const PrintObject &object, NpCached &cached,
                             const SequentialGantryGeometry &gantry,
                             const ExtrusionEntityCollection &source)
{
    const auto cancel = [&] { if (object.print()->canceled()) throw CanceledException(); };
    const auto &layers = object.layers();
    const double h = object.config().layer_height.value;
    const auto &params = object.slicing_parameters();
    const auto &original = cached.shells.front();
    const double owner_z = layers[original.layer]->print_z;
    std::vector<const ExtrusionPath *> paths;
    collect_paths(&source, paths);
    ExtrusionPaths adjusted;
    for (const auto *path : paths) collect_foundation_roads(*path, adjusted);
    paths.clear();
    for (const auto &path : adjusted) paths.push_back(&path);
    auto trial = split_nonplanar_foundation_bands(paths, owner_z, gantry, h, 16384, cancel);
    if (!trial) return false;

    // Checking only the distance to the layer plane could leave a road
    // above empty space. Require an unbroken retained supporting section,
    // and a replacement cut immediately above it (the part assigned solid
    // foundation by nonplanar_top_retype_surfaces). Account for integer
    // interpolation at the common edge, not for a physical gap.
    constexpr float rounding = 8.f;
    std::map<size_t, ExPolygons> bearing, retained;
    std::vector<NpCached::Shell> hosts;
    std::vector<CurvedDomain> domains;
    decltype(cached.path_domains) owners;
    for (auto &part : trial->paths) {
        cancel();
        auto &p = part.path;
        const auto &points = p.polyline.points;
        double lo = std::numeric_limits<double>::max(), hi = 0.;
        for (const auto &v : points) {
            lo = std::min(lo, owner_z + unscale<double>(v.z()));
            hi = std::max(hi, owner_z + unscale<double>(v.z()));
        }
        if (lo < 2. * h - SCALING_FACTOR || hi > owner_z + SCALING_FACTOR) return false;
        const size_t lower = size_t(std::floor((lo + .25 * SCALING_FACTOR) / h)) - 1;
        const size_t support = size_t(std::floor((.5 * (lo + hi) + .25 * SCALING_FACTOR) / h + .5)) - 2;
        if (lower > original.layer || support > lower || support + 1 >= layers.size() || original.layer - support > 32 ||
            hi > layers[lower]->print_z + h + SCALING_FACTOR) return false;
        const double base = layers[support]->print_z;
        if (lo < base + std::max(params.min_layer_height, .5 * h) - SCALING_FACTOR ||
            hi > base + std::min(params.max_layer_height, 1.5 * h) + SCALING_FACTOR ||
            hi - base >= p.width) return false;
        const Polylines road{p.polyline.to_polyline()};
        auto [foot, fresh] = bearing.try_emplace(support);
        if (fresh)
            foot->second = offset_ex(intersection_ex(layers[support]->lslices, cached.cut.at(support + 1)), rounding);
        if (foot->second.empty() || !diff_pl(road, foot->second).empty()) return false;
        for (size_t l = support + 1; l <= original.layer; ++l) {
            cancel();
            auto [area, inserted] = retained.try_emplace(l);
            if (inserted) area->second = offset_ex(layers[l]->lslices, -rounding);
            if (!intersection_pl(road, area->second).empty()) return false;
        }

        // Preserve the splitter's XY rounding correction.
        for (size_t s = 1; s < points.size(); ++s) {
            const double a = owner_z + unscale<double>(points[s - 1].z()) - base;
            const double b = owner_z + unscale<double>(points[s].z()) - base;
            p.np_flow[s - 1] *= float(curved_bead_ratio(h, p.width, a, b));
        }
        const auto shift = coord_t(std::llround(scaled<double>(owner_z - layers[lower]->print_z)));
        for (auto &v : p.polyline.points) v.z() += shift;
        if (hosts.empty() || hosts.back().layer != lower) {
            if (!hosts.empty() && hosts.back().layer > lower) return false;
            auto shell = std::make_unique<ExtrusionEntityCollection>();
            shell->no_sort = true;
            ExtrusionEntityCollection course;
            course.no_sort = true;
            shell->append(std::move(course));
            hosts.push_back({lower, original.region, std::move(shell)});
            domains.push_back(cached.domains.front());
            domains.back().layer = lower;
        }
        auto *course = static_cast<ExtrusionEntityCollection *>(hosts.back().shell->entities.front());
        course->append(std::move(p));
        owners.emplace(static_cast<ExtrusionPath *>(course->entities.back()), NpCached::Origin{hosts.size() - 1, 0});
    }
    if (hosts.empty() || hosts.front().layer >= original.layer) return false;
    cached.shells.swap(hosts);
    cached.path_domains.swap(owners);
    cached.domains.swap(domains);
    return true;
}

double nonplanar_fin_service_floor(const PrintObject &object)
{
    const double floor = object.print()->nonplanar_support_tool_floor();
    if (floor <= 0.) return floor;
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    const auto it = g_np_cache.find(&object);
    if (it == g_np_cache.end()) return floor;
    return std::min(floor, it->second->service_floor);
}

bool nonplanar_services_end_before(const ToolOrdering &ordering, double host)
{
    if (!std::isfinite(host) || host <= 0.) return false;
    std::optional<unsigned> last;
    bool has_host = false;
    for (const LayerTools &layer : ordering) {
        if (!std::isfinite(layer.print_z)) return false;
        for (unsigned tool : layer.extruders) {
            if (layer.print_z >= host) {
                // The supplied bound is host Z minus EPSILON. A higher
                // same-tool layer cannot stand in for a missing host or
                // for the tool that must already be active on entry.
                if (!last || *last != tool) return false;
                has_host |= layer.print_z <= host + 2. * EPSILON;
            }
            last = tool;
        }
    }
    return has_host;
}

bool nonplanar_service_window_clear(const ToolOrdering &ordering, unsigned tool,
                                    const std::vector<double> &hosts, double handoff_z)
{
    if (hosts.empty() || !std::isfinite(handoff_z) || handoff_z <= 0.) return false;
    double previous = 0.;
    for (double host : hosts) {
        if (!std::isfinite(host) || host <= previous + EPSILON || host >= handoff_z - EPSILON) return false;
        previous = host;
    }
    previous = 0.;
    auto host = hosts.begin();
    bool active = false;
    bool complete = false;
    for (const LayerTools &layer : ordering) {
        // Custom layer code and per-layer remaps can alter the subsequent
        // machine state without appearing in the plain extruder sequence.
        if (!std::isfinite(layer.print_z) || layer.print_z <= previous ||
            layer.custom_gcode || layer.extruder_override || !layer.mixed_filament_resolution.empty()) return false;
        previous = layer.print_z;
        if (complete) continue;
        if (layer.print_z < hosts.front() - EPSILON) {
            if (!layer.extruders.empty()) active = layer.extruders.back() == tool;
            continue;
        }
        // Entry, each host and the first ordinary layer clear of the
        // changed volume must use the already active body tool throughout.
        if (!active || layer.extruders.size() != 1 || layer.extruders.front() != tool)
            return false;
        if (host != hosts.end() && layer.print_z >= *host - EPSILON) {
            if (!layer.has_object || layer.print_z > *host + EPSILON) return false;
            ++host;
        }
        complete = host == hosts.end() && layer.has_object && layer.print_z >= handoff_z;
    }
    return complete;
}

double nonplanar_service_handoff_z(const PrintObject &object, const ToolOrdering &ordering, const Layer *host)
{
    std::shared_ptr<const NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        const auto found = g_np_cache.find(&object);
        if (found == g_np_cache.end() || found->second->service_handoff_z <= 0.) return 0.;
        cached = found->second;
    }
    if (cached->layers.size() != object.layers().size() || cached->layers.empty() ||
        !std::equal(cached->layers.begin(), cached->layers.end(), object.layers().begin()) ||
        (host && std::none_of(cached->shells.begin(), cached->shells.end(), [&](const auto &shell) {
            return shell.layer < cached->layers.size() && cached->layers[shell.layer] == host;
        })))
        return 0.;
    return nonplanar_service_window_clear(ordering, cached->service_tool, cached->service_hosts,
                                         cached->service_handoff_z) ? cached->service_handoff_z : 0.;
}

// Meter after ordering, so quantizing the flow does not force extra
// collision bands. Split the line at steps in its supporting surface:
// one averaged extrusion across a terrace would overfill the high side.
static bool meter_graded_crown(const PrintObject &object, NpCached &cached)
{
    if (cached.shells.size() != 1) return false;
    const auto &shell = cached.shells.front();
    const auto &courses = shell.shell->entities;
    if (courses.size() < 2 || courses.size() != size_t(cached.graded_courses)) return false;
    const GradedCrown ramp{object.layers()[shell.layer]->print_z, object.config().layer_height.value, int(courses.size())};
    const auto &limits = object.slicing_parameters();
    for (size_t k = 0; k < courses.size(); ++k) {
        const int depth = int(courses.size() - k - 1);
        const auto *course = dynamic_cast<const ExtrusionEntityCollection *>(courses[k]);
        if (!course || course->entities.empty()) return false;
        for (ExtrusionEntity *road : course->entities) {
            if (object.print()->canceled()) throw CanceledException();
            auto *path = dynamic_cast<ExtrusionPath *>(road);
            if (!path || !path->nonplanar_shell) return false;
            if (path->role() == erIroning) continue;
            const auto &points = path->polyline.points;
            if (points.size() < 2 || (!path->np_flow.empty() && path->np_flow.size() + 1 != points.size())) return false;
            Points3 metered{points.front()};
            std::vector<float> flows;
            for (size_t i = 1; i < points.size(); ++i) {
                const Point3 &a = points[i - 1], &b = points[i];
                const double za = ramp.top + unscale<double>(a.z()), zb = ramp.top + unscale<double>(b.z());
                const double low = std::min(za, zb), high = std::max(za, zb);
                const double base = path->np_flow.empty() ? 1. : path->np_flow[i - 1];
                const auto add = [&](const Point3 &end) {
                    const Point3 &start = metered.back();
                    if (start == end) return true;
                    if (start.to_point() == end.to_point()) return false;
                    const double from = ramp.top + unscale<double>(start.z()), to = ramp.top + unscale<double>(end.z());
                    const int below = std::max(1, int(std::ceil((ramp.top - .5 * (from + to)) / ramp.h + .5)));
                    const double h0 = ramp.thickness(from, depth, below), h1 = ramp.thickness(to, depth, below);
                    if (std::min(h0, h1) < limits.min_layer_height - SCALING_FACTOR ||
                        std::max(h0, h1) > limits.max_layer_height + SCALING_FACTOR ||
                        std::max(h0, h1) >= path->width) return false;
                    const float scale = float(base * curved_bead_ratio(ramp.h, path->width, h0, h1));
                    if (!std::isfinite(scale) || scale <= 0.f) return false;
                    metered.push_back(end);
                    flows.push_back(scale);
                    return true;
                };
                if (depth == 0 && high - low > SCALING_FACTOR) {
                    const int first = std::max(1, int(std::ceil((ramp.top - high) / ramp.h + .5)));
                    const int last = int(std::floor((ramp.top - low) / ramp.h + .5));
                    for (int j = first; j <= last; ++j) {
                        const double z = ramp.edge(zb < za ? j : first + last - j);
                        if (low + SCALING_FACTOR >= z || high - SCALING_FACTOR <= z) continue;
                        const Vec3d q = a.cast<double>() + (b.cast<double>() - a.cast<double>()) * ((z - za) / (zb - za));
                        if (!add(Point3(coord_t(std::llround(q.x())), coord_t(std::llround(q.y())), coord_t(std::llround(q.z())))))
                            return false;
                    }
                }
                if (!add(b)) return false;
            }
            if (flows.empty()) return false;
            path->polyline.points = std::move(metered);
            path->np_flow = std::move(flows);
        }
    }
    return true;
}

static std::string plan_nonplanar_top(PrintObject &object, size_t *skipped_tops, NonplanarTopDiagnostic &diagnostic,
                                     const CurvedTopProgress &progress, int layer_count_override = 0,
                                     bool *used_exclusions = nullptr, bool limit_tip_rise = false, double projected_floor = 0.,
                                     bool graded = false)
{
    NonplanarTopFailure &failure = diagnostic.failure;
    if (used_exclusions != nullptr) *used_exclusions = false;
    failure = NonplanarTopFailure::Configuration;
    if (skipped_tops != nullptr)
        *skipped_tops = 0;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        g_np_cache.erase(&object);
    }
    if (! nonplanar_top_requested(object) || object.layers().size() < 2)
        return std::string();
    TriangleMesh tmesh;
    std::vector<Layer::ContourZCeiling> ceilings;
    np_object_mesh(object, tmesh, ceilings);
    // A model with only horizontal upward-facing facets has no curved top
    // to improve. This is an ordinary planar result, not a failed attempt.
    const auto &mesh = tmesh.its;
    const bool has_sloped_top = std::any_of(mesh.indices.begin(), mesh.indices.end(), [&](const auto &face) {
        const Vec3f normal = (mesh.vertices[face[1]] - mesh.vertices[face[0]]).cross(
                              mesh.vertices[face[2]] - mesh.vertices[face[0]]);
        const float tolerance = 1e-5f * normal.norm();
        return normal.z() > tolerance && normal.head<2>().norm() > tolerance;
    });
    if (!has_sloped_top)
        return {};
    const double original_floor = object.print()->nonplanar_support_tool_floor();
    const double service_floor = projected_floor > 0. ? projected_floor : original_floor;
    if (object.layers().back()->print_z <= service_floor) {
        failure = NonplanarTopFailure::SupportToolChange;
        return "curved hosts precede the last possible support material change";
    }
    if (object.cut_segment() != nullptr)
        return "curved shells cannot yet be combined with cut-plane segments";
    if (object.slicing_parameters().raft_layers() != 0)
        return "curved shells cannot yet be combined with a raft";
    const SequentialGantryGeometry gantry = load_nonplanar_gantry_geometry(object.print()->config());
    if (gantry.empty() || !gantry.validation_error().empty())
        return "a valid detailed toolhead and gantry model is required";
    if (gantry.slices.front().height > EPSILON)
        return "the collision model must include the physical nozzle tip at zero height";
    for (size_t r = 0; r < object.num_printing_regions(); ++r)
        if (object.printing_region(r).config().nonplanar_layers.value &&
            object.printing_region(r).config().nonplanar_hold_back.value)
            return "held-back islands are not supported by this printer pipeline";
    // UNLAYERED_MOD -- test the slice FRAME, not the part. object_to_slice() is the frame's rotation
    // (layer_rotation_b/c, a cut segment's build normal, a belt) times the object's own placement
    // object.trafo(), so a part that is merely rotated on the plate -- auto-orient, a rotated import --
    // read as "tilted" and lost its nonplanar layers (2026-11-02) although it is sliced in flat,
    // world-horizontal layers. np_object_mesh() already brings the mesh into the slice frame.
    // A tilted frame works with the angle limits reduced by the tilt (np_build); only one tilted past the limit is skipped.
    if (const double tilt = np_frame_tilt_deg(object); tilt > 1e-6) {
        const PrintRegionConfig *rc = nullptr;
        for (size_t r = 0; r < object.num_printing_regions() && rc == nullptr; ++ r)
            if (object.printing_region(r).config().nonplanar_layers.value)
                rc = &object.printing_region(r).config();
        if (rc != nullptr) {
            const double limit = configured_curved_angle(*rc, object.print()->config());
            if (limit - tilt < kFlatSlopeDeg)
                return "this chunk is tilted " + std::to_string(int(std::lround(tilt))) + " degrees, more than its nonplanar angle limit of " +
                       std::to_string(int(std::lround(limit))) + " degrees allows";
        }
    }
    if (tmesh.empty())
        return std::string();
    sla::IndexedMesh imesh(tmesh);
    imesh.ground_level_offset(-tmesh.bounding_box().min.z());
    const bool refined = projected_floor > 0.;
    std::vector<CurvedDomain> rejected;
    std::vector<CurvedDomain> locally_rejected_owners;
    bool promoted_local_exclusions = false;
    bool local_retreat_promising = false;
    std::string clearance_failure;
    // Local exclusions may move the last failure to a different boundary.
    // Keep the first corroborated collision available even with info logging
    // disabled; otherwise its modeled/native evidence is silently overwritten.
    std::string first_detailed_collision;
    NonplanarTopFailure clearance_failure_kind = NonplanarTopFailure::Clearance;
    Grid sampled_grid;
    bool dense_host = false;
    // Restored planar patches can obstruct their neighbors. Rebuild and check
    // the complete candidate after each rejection, including all handoffs.
    constexpr size_t max_attempts = 8;
    for (size_t attempt = 0; attempt < (graded ? 3 : max_attempts); ++attempt) {
        if (progress) progress(CurvedTopPhase::Generate, 0, 0);
        BOOST_LOG_TRIVIAL(info) << "Curved planning " << object.model_object()->name << ": attempt " << attempt << " geometry";
        auto cached = std::make_shared<NpCached>();
        cached->service_floor = service_floor;
        std::string skip;
        SliceTransaction transaction(object);
        failure = NonplanarTopFailure::SurfaceEligibility;
        const NonplanarTopStats stats = np_build(object, imesh, tmesh.its, ceilings, *cached, skip, rejected,
                                                layer_count_override, sampled_grid, progress, limit_tip_rise, gantry, graded);
        BOOST_LOG_TRIVIAL(info) << "Curved planning " << object.model_object()->name << ": candidate shells " << cached->shells.size()
            << ", analysis ms " << stats.ms_analysis << ", shell ms " << stats.ms_shells << ", clipping ms " << stats.ms_clip;
        if (skipped_tops != nullptr)
            *skipped_tops = stats.skipped_tops + rejected.size() + size_t(stats.before_support_tool_change);
        if (!skip.empty()) {
            if (stats.before_support_tool_change && cached->shells.empty() && clearance_failure.empty()) {
                failure = NonplanarTopFailure::SupportToolChange;
                return "curved hosts precede the last possible support material change";
            }
            BOOST_LOG_TRIVIAL(info) << "Nonplanar layers skipped for " << object.model_object()->name << ": " << skip;
            if (!clearance_failure.empty()) failure = clearance_failure_kind;
            return clearance_failure.empty() ? skip : clearance_failure;
        }
        if (cached->shells.empty()) {
            if (!clearance_failure.empty()) failure = clearance_failure_kind;
            return clearance_failure;
        }
        clearance_failure = "a curved shell exceeds the configured machine height";
        failure = NonplanarTopFailure::Clearance;
        std::vector<CurvedDomain> failed_domains;
        std::vector<CurvedDomain> failed_owners;
        // New native perimeters appear along the edge of each restored
        // patch. Give a shrinking boundary another local retreat instead of
        // dropping its entire owner on the third pass. Leave two passes in
        // the existing retry budget for complete-owner fallback.
        const bool refine_locally = !promoted_local_exclusions &&
            (attempt < 2 || (local_retreat_promising && attempt + 2 < max_attempts));
        const auto check = [&](bool model_only) {
            return shell_clearance_valid(object, *cached, gantry, tmesh.its, clearance_failure, first_detailed_collision,
                failed_domains, failed_owners, failure, diagnostic.witness, refine_locally, progress, model_only);
        };
        // Intricate cuts can be much more expensive to turn into native
        // perimeters than to test against the immutable model. Reject only
        // where even the material left inside the exact section blocks a
        // deposition. Passing this test never authorizes a curved path.
        // Native wall generation is expensive on a dense course or when
        // many host layers require repeated contour corrections. Keep the
        // preflight for dense hosts as their remaining footprints shrink.
        if (attempt == 0) {
            dense_host = stats.shell_paths > 96;
            for (const auto &shell : cached->shells) {
                std::vector<const ExtrusionPath *> paths;
                collect_paths(shell.shell.get(), paths);
                size_t vertices = 0;
                for (const auto *path : paths) vertices += path->polyline.points.size();
                if (vertices > 8192) { dense_host = true; break; }
            }
        }
        bool transition_valid = (!dense_host && cached->shells.size() <= (refined ? 8 : 32)) || check(true);
        if (transition_valid) {
            if (progress) progress(CurvedTopPhase::PrepareClearance, 0, 0);
            try {
                correct_native_transition_reach(object, *cached, progress);
            } catch (const InvalidArgument &error) {
                failure = NonplanarTopFailure::Geometry;
                clearance_failure = "native perimeter generation could not validate the curved transition: " + std::string(error.what());
                transition_valid = false;
            }
        }
        std::optional<ExtrusionEntityCollection> foundation;
        if (transition_valid && can_split_foundation(object, *cached))
            foundation.emplace(*cached->shells.front().shell);
        if (transition_valid) repair_self_colliding_courses(object, *cached, gantry, progress);
        if (transition_valid && graded && !meter_graded_crown(object, *cached))
            return "could not meter the slanted interior";
        bool valid = transition_valid && check(false);
        if (!valid && foundation && !failed_domains.empty() && failure == NonplanarTopFailure::Clearance &&
            split_foundation(object, *cached, gantry, *foundation)) {
            // A failed rescue must not replace the normal exclusion masks or
            // erase the original diagnostic. Never commit the reordered roof
            // without a fresh full native/deposition/transition pass.
            repair_self_colliding_courses(object, *cached, gantry, progress);
            std::vector<CurvedDomain> rejected_bands, owners;
            std::string detail, first_hit;
            NonplanarTopFailure kind = NonplanarTopFailure::Clearance;
            std::shared_ptr<const NonplanarCollision> witness;
            valid = shell_clearance_valid(object, *cached, gantry, tmesh.its, detail, first_hit,
                rejected_bands, owners, kind, witness, false, progress, false);
            if (valid && rejected.empty()) diagnostic.witness.reset();
        }
        // Refine only the obstructed corridors first. If these create new
        // boundary conflicts, bounded whole-domain rejection remains available.
        if (!valid) {
            if (!first_detailed_collision.empty() && clearance_failure != first_detailed_collision)
                clearance_failure += "; first detailed collision: " + first_detailed_collision;
            clearance_failure_kind = failure;
            if (failure == NonplanarTopFailure::Geometry && !promoted_local_exclusions && attempt + 1 < max_attempts &&
                !locally_rejected_owners.empty()) {
                bool expands_exclusion = false;
                for (const CurvedDomain &owner : locally_rejected_owners) {
                    Polygons previous;
                    for (const CurvedDomain &mask : rejected)
                        if (mask.first_allowed >= owner.first_allowed && mask.min_z <= owner.min_z && mask.max_z >= owner.max_z)
                            append(previous, to_polygons(mask.footprint));
                    if (!diff_ex(owner.footprint, union_ex(previous)).empty()) {
                        expands_exclusion = true;
                        break;
                    }
                }
                if (expands_exclusion) {
                    // Jagged local cut boundaries may be unprocessable by the
                    // native wall generator. Decline their complete original
                    // curved owners once, then rebuild from the transaction's
                    // restored planar state. Nothing from this failed candidate
                    // is committed or exempted from the next clearance pass.
                    append(rejected, std::move(locally_rejected_owners));
                    promoted_local_exclusions = true;
                    BOOST_LOG_TRIVIAL(info) << "Retrying curved geometry with complete owner exclusions: " << clearance_failure;
                    continue;
                }
            }
            if (failed_domains.empty()) return clearance_failure;
            local_retreat_promising = false;
            if (refine_locally && failed_domains.size() == failed_owners.size()) {
                for (size_t i = 0; i < failed_domains.size(); ++i) {
                    const auto area = [](const ExPolygons &polys) {
                        double sum = 0.;
                        for (const ExPolygon &polygon : polys) sum += polygon.area();
                        return sum;
                    };
                    if (area(failed_domains[i].footprint) < 0.5 * area(failed_owners[i].footprint)) {
                        local_retreat_promising = true;
                        break;
                    }
                }
            }
            size_t new_masks = 0;
            for (CurvedDomain &domain : failed_domains) {
                Polygons previous;
                for (const CurvedDomain &mask : rejected)
                    if (mask.first_allowed >= domain.first_allowed && mask.min_z <= domain.min_z && mask.max_z >= domain.max_z)
                        append(previous, to_polygons(mask.footprint));
                if (!previous.empty() && diff_ex(domain.footprint, union_(previous)).empty())
                    continue;
                rejected.push_back(std::move(domain));
                ++new_masks;
            }
            // An unchanged exclusion set rebuilds identical curved geometry
            // and fails the same clearance check. It cannot unlock any owner.
            if (new_masks == 0) return clearance_failure;
            BOOST_LOG_TRIVIAL(info) << "Retaining " << new_masks << " planar patches: " << clearance_failure;
            if (refine_locally) append(locally_rejected_owners, std::move(failed_owners));
            continue;
        }
        if (refined && object.layers().back()->print_z <= original_floor) {
            // A shorter object can finish in a gap between support changes.
            // Keep the checker active beyond its entire physical roof, not
            // just the host layer, including the full requested depth of
            // downward motion. A projected tool schedule is never enough:
            // Print::process checks the actual order before committing it.
            const auto &region = object.printing_region(0).config();
            const double roof = std::max({stats.max_shell_z, object.layers().back()->print_z,
                                          object.slicing_parameters().object_print_z_max});
            cached->service_handoff_z = roof + std::max(region.nonplanar_max_height.value,
                                                       2. * object.slicing_parameters().max_layer_height);
            std::vector<unsigned> tools;
            PrintRegion::collect_object_printing_extruders(object.print()->config(), region, false, tools);
            if (tools.empty() || !std::all_of(tools.begin(), tools.end(), [&](unsigned tool) { return tool == tools.front(); }) ||
                !std::isfinite(cached->service_handoff_z) || cached->service_handoff_z >= original_floor) {
                failure = NonplanarTopFailure::SupportToolChange;
                return "no ordinary layer clears the completed roof before the support change";
            }
            cached->service_tool = tools.front();
            for (const auto &shell : cached->shells)
                cached->service_hosts.push_back(object.layers()[shell.layer]->print_z);
            std::sort(cached->service_hosts.begin(), cached->service_hosts.end());
            cached->service_hosts.erase(std::unique(cached->service_hosts.begin(), cached->service_hosts.end()),
                                        cached->service_hosts.end());
        }
        // Perimeter generation restores raw_slices before processing. Commit the
        // clipped foundation there as well, or it would rebuild the removed roof
        // beneath the curved courses. The transaction also protects this backup.
        for (Layer *layer : object.layers()) layer->backup_untyped_slices();
        for (const Layer *l : object.layers()) cached->layers.push_back(l);
        if (refined) {
            // The preflight is only a prediction. Compare actual material
            // changes to the earliest host we kept, including changes in
            // that same logical layer. Do not affect earlier brick layers.
            cached->service_floor = original_floor;
            for (const auto &shell : cached->shells)
                cached->service_floor = std::min(cached->service_floor, object.layers()[shell.layer]->print_z - EPSILON);
        }
        // Legacy Z contouring excludes the shell footprint instead of allocating
        // the imported dense proximity map for a second surface under the shell.
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        g_np_cache[&object] = std::move(cached);
        transaction.committed = true;
        if (used_exclusions != nullptr) *used_exclusions = !rejected.empty();
        return std::string();
    }
    return clearance_failure;
}

// Reject cheap non-candidates before building a second height field. A
// long last terrace can belong to a swept crest in any bed orientation;
// finishing_axis checks the actual surface normals before we change it.
static bool can_grade_crown(const PrintObject &object, int depth)
{
    const auto &layers = object.layers();
    if (depth < 2 || object.num_printing_regions() != 1 || layers.size() <= size_t(std::min(depth, 3) + 1) ||
        layers.back()->lslices.size() != 1 || object.print()->config().belt_printer.value)
        return false;
    const auto &region = object.printing_region(0).config();
    const double h = object.config().layer_height.value;
    const auto &params = object.slicing_parameters();
    if (h <= EPSILON || region.nonplanar_max_height.value < (std::min(depth, 3) + 1) * h ||
        params.min_layer_height > .5 * h + EPSILON || params.max_layer_height < 1.5 * h - EPSILON ||
        (region.nonplanar_layer_count.value > 0 && depth > 3) ||
        planar_top_layer_count(region, h) <= std::min(depth, 3))
        return false;
    for (const Layer *layer : layers)
        if (layer->print_z >= layers.back()->print_z - region.nonplanar_max_height.value - h &&
            std::abs(layer->height - h) > SCALING_FACTOR)
            return false;
    const MinAreaBoundigBox box(layers.back()->lslices.front());
    const auto width = box.width(), height = box.height();
    return std::min(width, height) > 0 && std::max(width, height) >= 4 * std::min(width, height);
}

std::string nonplanar_top_clip_slices(PrintObject &object, size_t *skipped_tops, const CurvedTopProgress &progress)
{
    bool all_automatic = true, automatic_angle = true;
    int deepest = 1;
    for (size_t region = 0; region < object.num_printing_regions(); ++region) {
        const auto &config = object.printing_region(region).config();
        if (!config.nonplanar_layers.value) continue;
        all_automatic &= config.nonplanar_layer_count.value == 0;
        automatic_angle &= config.nonplanar_max_angle.value == 0.;
        deepest = std::max(deepest, nonplanar_layer_count(config, object.config().layer_height.value));
    }
    const bool compare_courses = all_automatic && deepest > 1;
    // Compare a partial success with at most one alternative. Preserve
    // explicit angles and depths, including mixed auto/manual regions.
    const double floor = object.print()->nonplanar_support_tool_floor();
    const bool can_limit_slope = automatic_angle && nonplanar_top_requested(object) && np_frame_tilt_deg(object) <= 1e-6;
    const bool compare_slopes = !compare_courses && can_limit_slope;
    if (can_limit_slope && can_grade_crown(object, deepest)) {
        NonplanarTopDiagnostic graded;
        graded.detail = plan_nonplanar_top(object, skipped_tops, graded, progress, 1, nullptr, true, 0., true);
        if (graded.detail.empty()) {
            graded.failure = NonplanarTopFailure::None;
            std::lock_guard<std::mutex> lock(g_np_cache_mutex);
            if (g_np_cache.count(&object)) {
                g_np_diagnostics[&object] = graded;
                return {};
            }
        }
    }
    double projected_floor = 0.;
    // During a retry tool planning is already in progress. In that case
    // keep the original bound; the speculative branch must never recurse.
    if (floor > 0. && nonplanar_top_requested(object) &&
        object.print()->step_state_with_timestamp(psWipeTower).state == PrintStateBase::INVALID) {
        const auto *plugins = object.print()->config().option<ConfigOptionStrings>("slicing_pipeline_plugin");
        const auto objects = object.print()->objects();
        const auto &printer = object.print()->config();
        if ((!plugins || plugins->values.empty()) && object.num_printing_regions() == 1 &&
            !printer.enable_prime_tower.value && !printer.manual_filament_change.value &&
            !printer.single_extruder_multi_material.value &&
            object.instances().size() == 1 && object.layers().size() > 1 &&
            object.layers().back()->print_z + object.printing_region(0).config().nonplanar_max_height.value < floor &&
            !object.get_shared_object() && !has_painted_support_fins(*object.model_object()) &&
            std::none_of(objects.begin(), objects.end(), [&](const PrintObject *other) {
                return other->cut_segment() || other->get_shared_object() == &object;
            })) {
            // A support interface underneath this object must already have
            // returned to the model tool before its first curved host. The
            // schedule is checked with actual contacts after support generation.
            projected_floor = object.layers().front()->print_z;
        }
        const double projected = projected_floor > 0. ? 0. : projected_fin_return_z(object);
        if (projected > 0.) {
            const double horizon = support_tool_floor(*object.print(), &object, projected);
            if ((!plugins || plugins->values.empty()) && horizon > 0. &&
                horizon + 5. * object.config().layer_height.value < floor &&
                std::none_of(objects.begin(), objects.end(), [&](const PrintObject *other) {
                    return other != &object && (other->slicing_parameters().object_print_z_max >= horizon ||
                                                has_painted_support_fins(*other->model_object()));
                })) {
                projected_floor = horizon;
                BOOST_LOG_TRIVIAL(info) << "Projected fin service horizon " << horizon;
            }
        }
    }
    const bool compare = compare_courses || compare_slopes || projected_floor > 0.;
    const int trial_count = compare_courses ? 1 : 0;
    const bool may_finish = can_limit_slope && !all_automatic && deepest > 1 && object.num_printing_regions() == 1 &&
        deepest < planar_top_layer_count(object.printing_region(0).config(), object.config().layer_height.value);
    std::unique_ptr<SliceTransaction> original;
    if (compare) original = std::make_unique<SliceTransaction>(object);
    NonplanarTopDiagnostic diagnostic;
    bool used_exclusions = false;
    diagnostic.detail = plan_nonplanar_top(object, skipped_tops, diagnostic, progress, 0, &used_exclusions);
    // The accepted result now owns its slice state. The original is only a
    // reusable baseline for a trial, not an automatic rollback of that result.
    if (original) original->committed = true;
    const auto compare_coverage = [&](int count, bool tip_limited) {
        std::shared_ptr<NpCached> accepted;
        {
            std::lock_guard<std::mutex> lock(g_np_cache_mutex);
            const auto found = g_np_cache.find(&object);
            if (found != g_np_cache.end()) accepted = found->second;
        }
        if (accepted) {
            // A mixed stack can lose most of its useful skin to exclusions
            // yet cover more nominal area in disconnected thin scraps. Count
            // the surface inside the configured wall band first in this comparison.
            // Long narrow roofs still compete by full coverage if neither
            // plan contains a wide skin. Leave explicit all-curved stacks alone.
            const bool prefer_skin = may_finish && count == 1 && tip_limited;
            const auto covered_area = [&](const NpCached &candidate) {
                std::pair<double, double> area{};
                const ExPolygons surface = union_ex(candidate.cover);
                for (const ExPolygon &polygon : surface) area.second += polygon.area();
                if (prefer_skin && candidate.fill_inset > 0.f) {
                    for (const ExPolygon &polygon : offset_ex(surface, -candidate.fill_inset))
                        area.first += polygon.area();
                }
                return area;
            };
            const auto accepted_area = covered_area(*accepted);
            const size_t accepted_skipped = skipped_tops != nullptr ? *skipped_tops : 0;
            SliceTransaction accepted_slices(object);
            const auto restore_accepted = [&] {
                std::lock_guard<std::mutex> lock(g_np_cache_mutex);
                accepted_slices.restore();
                g_np_cache[&object] = accepted;
                if (skipped_tops != nullptr) *skipped_tops = accepted_skipped;
            };
            try {
                {
                    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
                    g_np_cache.erase(&object);
                    original->restore();
                }
                NonplanarTopDiagnostic trial;
                trial.detail = plan_nonplanar_top(object, skipped_tops, trial, progress, count, nullptr,
                                                  tip_limited, projected_floor);
                std::shared_ptr<NpCached> candidate;
                {
                    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
                    const auto found = g_np_cache.find(&object);
                    if (found != g_np_cache.end()) candidate = found->second;
                }
                const auto candidate_area = candidate ? covered_area(*candidate) : std::pair<double, double>{};
                if (trial.detail.empty() && candidate && candidate_area > accepted_area) {
                    BOOST_LOG_TRIVIAL(info) << "Automatic curved coverage selects " <<
                        (count == 1 ? "one finishing course" : tip_limited ? "tip-limited slope" : "fin service bound") << ": " <<
                        accepted_area.second * SCALING_FACTOR * SCALING_FACTOR << " -> " <<
                        candidate_area.second * SCALING_FACTOR * SCALING_FACTOR << " mm2, interior " <<
                        accepted_area.first * SCALING_FACTOR * SCALING_FACTOR << " -> " <<
                        candidate_area.first * SCALING_FACTOR * SCALING_FACTOR << " mm2";
                    accepted_slices.committed = true;
                    diagnostic = std::move(trial);
                } else {
                    // Ties prefer the original plan and its conservative service bound.
                    restore_accepted();
                }
            } catch (...) {
                restore_accepted();
                throw;
            }
        }
    };
    if (compare && diagnostic.detail.empty() && used_exclusions)
        compare_coverage(trial_count, compare_slopes);
    if (compare && !diagnostic.detail.empty() &&
        (diagnostic.failure == NonplanarTopFailure::Clearance || diagnostic.failure == NonplanarTopFailure::Geometry ||
         (projected_floor > 0. && diagnostic.failure == NonplanarTopFailure::SupportToolChange))) {
        // Failed transactions restore the planar slices before we retry.
        if (!may_finish) original.reset();
        // A single finishing course puts the planar foundation highest.
        // If even the tip or a low shoulder is obstructed, first try an
        // intermediate stack at a tip-limited angle. It leaves the adjacent
        // foundation lower. A higher body collision favours a thin shell.
        if (compare_courses && can_limit_slope && deepest >= 3 && diagnostic.witness &&
            diagnostic.witness->band_height < object.config().layer_height.value &&
            diagnostic.failure == NonplanarTopFailure::Clearance) {
            diagnostic = {};
            diagnostic.detail = plan_nonplanar_top(object, skipped_tops, diagnostic, progress, (deepest + 1) / 2,
                                                   nullptr, true, projected_floor);
        }
        if (!diagnostic.detail.empty()) {
            diagnostic = {};
            diagnostic.detail = plan_nonplanar_top(object, skipped_tops, diagnostic, progress, trial_count, &used_exclusions,
                                                   compare_slopes, projected_floor);
        }
        // A clearance retry can leave just a tiny island after excluding
        // the main roof. Give a partially recovered mixed skin the same
        // finishing-course option as a fully rejected one. Keep its exact
        // validated state if the alternative fails or covers no more area.
        if (may_finish && diagnostic.detail.empty() && used_exclusions)
            compare_coverage(1, true);
    }
    // Auto angle can exhaust both slope choices against the planar
    // shoulders of a thin roof. If the user already requested a mixed
    // solid/curved skin, move the obstructed courses into its solid
    // foundation. Preserve a fully curved stack or an explicit angle.
    if (may_finish && diagnostic.failure == NonplanarTopFailure::Clearance && !diagnostic.detail.empty()) {
        const size_t saved_skipped = skipped_tops ? *skipped_tops : 0;
        NonplanarTopDiagnostic finish;
        finish.detail = plan_nonplanar_top(object, skipped_tops, finish, progress, 1, nullptr, true, projected_floor);
        if (finish.detail.empty()) {
            BOOST_LOG_TRIVIAL(info) << "Automatic curved clearance selects a single finishing course for "
                                    << object.model_object()->name;
            diagnostic = std::move(finish);
        } else if (skipped_tops) {
            *skipped_tops = saved_skipped;
        }
    }
    if (diagnostic.detail.empty()) diagnostic.failure = NonplanarTopFailure::None;
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    g_np_diagnostics[&object] = diagnostic;
    return diagnostic.detail;
}

ExPolygons nonplanar_held_above(const Layer &layer)
{
    std::shared_ptr<NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        auto it = g_np_cache.find(layer.object());
        if (it != g_np_cache.end()) cached = it->second;
    }
    if (! cached || cached->held_above.empty())
        return ExPolygons();
    const auto it = std::find(cached->layers.begin(), cached->layers.end(), &layer);
    if (it == cached->layers.end())
        return ExPolygons();
    const size_t l = size_t(it - cached->layers.begin());
    return l < cached->held_above.size() ? union_ex(cached->held_above[l]) : ExPolygons();
}

std::shared_ptr<const ExPolygons> nonplanar_top_footprint(const PrintObject &object)
{
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    const auto it = g_np_cache.find(&object);
    if (it == g_np_cache.end()) return {};
    return std::shared_ptr<const ExPolygons>(it->second, &it->second->cover);
}

std::shared_ptr<const ExPolygons> nonplanar_top_layer_cut(const Layer &layer)
{
    if (const auto *candidate = dynamic_cast<const NativeClearanceLayer *>(&layer))
        return candidate->cut;
    std::lock_guard<std::mutex> lock(g_np_cache_mutex);
    const auto it = g_np_cache.find(layer.object());
    if (it == g_np_cache.end()) return {};
    const auto &cached = it->second;
    const auto found = std::find(cached->layers.begin(), cached->layers.end(), &layer);
    if (found == cached->layers.end()) return {};
    const size_t index = size_t(found - cached->layers.begin());
    if (index >= cached->cut.size()) return {};
    return std::shared_ptr<const ExPolygons>(cached, &cached->cut[index]);
}

std::shared_ptr<const NonplanarZaaLimits> nonplanar_top_zaa_limits(const PrintObject &object)
{
    std::shared_ptr<NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        auto it = g_np_cache.find(&object);
        if (it != g_np_cache.end()) cached = it->second;
    }
    const auto layers = object.layers();
    if (! cached || cached->layers.size() != layers.size() || ! std::equal(layers.begin(), layers.end(), cached->layers.begin()))
        return nullptr;
    return cached->zaa;
}

void nonplanar_top_retype_surfaces(PrintObject &object)
{
    std::shared_ptr<NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        auto it = g_np_cache.find(&object);
        if (it != g_np_cache.end()) cached = it->second;
    }
    const LayerPtrs &layers = object.layers();
    if (! cached || cached->layers.size() != layers.size() || ! std::equal(layers.begin(), layers.end(), cached->layers.begin()) ||
        cached->cut.size() != layers.size()) {
        return;
    }
    // "The shell is the top": a planar top that only exists because the layer above was taken away for a shell
    // is not a top surface. It becomes internal: sparse infill runs up to the shell, which sits on it the way a planar
    // top shell sits on infill; no top shells grow down from it and nothing irons it. With little or no infill there
    // would be nothing to carry the first curved layer, so then it is one internal solid layer instead. (Internal
    // solid everywhere was +34 % filament on the coaster: Orca widens solid over sparse by its anchoring margins.)
    // When the curved layers are fewer than the planar top shell's layers, the difference is made up by that many internal
    // solid planar layers directly under the shell (not top surface, not ironed), so the whole top is as thick as a planar
    // top shell. The lowest of them is bridged over sparse infill by the normal bridge-over-infill step.
    const int m = solid_layers_under_shell(object, cached->curved_layers);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size() > 0 ? layers.size() - 1 : 0), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t l = range.begin(); l < range.end(); ++ l) {
            // The shell's band starts within the next max(1, m) layers up from here.
            ExPolygons above;
            for (int j = 1; j <= std::max(1, m) && l + j < layers.size(); ++ j)
                append(above, cached->cut[l + j]);
            if (above.empty()) continue;
            const ExPolygons under = intersection_ex(offset_ex(union_ex(above), float(scale_(0.1))), cached->cover);
            if (under.empty()) continue;
            for (LayerRegion *layerm : layers[l]->regions()) {
                const SurfaceType st = m > 0 || layerm->region().config().sparse_infill_density.value < 10. ? stInternalSolid : stInternal;
                for (SurfaceCollection *sc : { &layerm->slices, &layerm->fill_surfaces }) {
                    Surfaces out;
                    bool changed = false;
                    for (Surface &s : sc->surfaces) {
                        if (s.surface_type != stTop && (m == 0 || s.surface_type != stInternal)) { out.push_back(std::move(s)); continue; }
                        ExPolygons in = intersection_ex(s.expolygon, under);
                        if (in.empty()) { out.push_back(std::move(s)); continue; }
                        changed = true;
                        for (ExPolygon &ex : diff_ex(s.expolygon, under)) out.emplace_back(s, std::move(ex));
                        for (ExPolygon &ex : in) { out.emplace_back(s, std::move(ex)); out.back().surface_type = st; }
                    }
                    sc->surfaces = std::move(out); // always: every surface was moved into `out`
                }
            }
        }
    });
    // Hold-back: the layer over a host stands on held islands printed with the shell; the clipped layer below has nothing
    // there, so it was classified as a bottom (a bridge over air).
    if (cached->held_under.size() == layers.size())
        for (size_t l = 0; l < layers.size(); ++ l) {
            if (cached->held_under[l].empty()) continue;
            const ExPolygons under = union_ex(cached->held_under[l]);
            for (LayerRegion *layerm : layers[l]->regions())
                for (SurfaceCollection *sc : { &layerm->slices, &layerm->fill_surfaces }) {
                    Surfaces out;
                    for (Surface &s : sc->surfaces) {
                        if (s.surface_type != stBottom && s.surface_type != stBottomBridge) { out.push_back(std::move(s)); continue; }
                        for (ExPolygon &ex : diff_ex(s.expolygon, under)) out.emplace_back(s, std::move(ex));
                        for (ExPolygon &ex : intersection_ex(s.expolygon, under)) { out.emplace_back(s, std::move(ex)); out.back().surface_type = stInternalSolid; }
                    }
                    sc->surfaces = std::move(out);
                }
        }
    // Hold-back, the other end: the layer a held island pauses on has nothing above it until the island resumes, so it
    // was classified as a top. It is covered later, so it is plain sparse infill, as if the island were already above it:
    // the infill grid is fixed per layer, so it runs on unbroken into the island; no top pattern, no solid band, no bridge
    // over it, no ironing (2026-11-02).
    if (cached->held_above.size() == layers.size())
        for (size_t l = 0; l < layers.size(); ++ l) {
            if (cached->held_above[l].empty()) continue;
            const ExPolygons above = union_ex(cached->held_above[l]);
            for (LayerRegion *layerm : layers[l]->regions())
                for (SurfaceCollection *sc : { &layerm->slices, &layerm->fill_surfaces }) {
                    Surfaces out;
                    for (Surface &s : sc->surfaces) {
                        if (s.surface_type != stTop) { out.push_back(std::move(s)); continue; }
                        for (ExPolygon &ex : diff_ex(s.expolygon, above)) out.emplace_back(s, std::move(ex));
                        for (ExPolygon &ex : intersection_ex(s.expolygon, above)) { out.emplace_back(s, std::move(ex)); out.back().surface_type = stInternal; }
                    }
                    sc->surfaces = std::move(out);
                }
        }
}

void nonplanar_top_shell_authority(PrintObject &object)
{
    std::shared_ptr<NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        auto it = g_np_cache.find(&object);
        if (it != g_np_cache.end()) cached = it->second;
    }
    const LayerPtrs &layers = object.layers();
    if (! cached || cached->layers.size() != layers.size() || ! std::equal(layers.begin(), layers.end(), cached->layers.begin()) ||
        cached->cut.size() != layers.size())
        return;
    // Orca makes the area under a removed top solid for the top-shell depth (vertical shells, horizontal shells, bridges
    // over infill) as if it were a planar top; under a curved shell that was +34 % filament on the coaster. Within the
    // shadow of a shell (its band in the next top_shell_layers layers up) solid and bridge infill go back to sparse,
    // except where a bottom surface needs its own shells.
    const int solid_under = solid_layers_under_shell(object, cached->curved_layers);
    tbb::parallel_for(tbb::blocked_range<size_t>(0, layers.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t l = range.begin(); l < range.end(); ++ l) {
            for (LayerRegion *layerm : layers[l]->regions()) {
                const PrintRegionConfig &rc = layerm->region().config();
                const int depth  = std::max(1, rc.top_shell_layers.value + 1);
                const int bdepth = std::max(0, rc.bottom_shell_layers.value);
                ExPolygons shadow;
                for (int j = 1; j <= depth && l + j < layers.size(); ++ j)
                    append(shadow, cached->cut[l + j]);
                if (shadow.empty()) continue;
                shadow = intersection_ex(union_ex(shadow), cached->cover);
                // Bottom shells keep their solid layers.
                ExPolygons bottoms;
                for (int j = 0; j <= bdepth && j <= int(l); ++ j)
                    for (const LayerRegion *lr : layers[l - j]->regions())
                        for (const Surface &s : lr->slices.surfaces)
                            if (s.surface_type == stBottom || s.surface_type == stBottomBridge) bottoms.push_back(s.expolygon);
                if (! bottoms.empty())
                    shadow = diff_ex(shadow, offset_ex(union_ex(bottoms), float(scale_(1.))));
                if (shadow.empty()) continue;
                // With little or no infill the layer right under the shell stays solid, to carry it.
                ExPolygons keep_solid;
                if (rc.sparse_infill_density.value < 10. && l + 1 < layers.size())
                    keep_solid = cached->cut[l + 1];
                // The solid layers under the shell (see nonplanar_top_retype_surfaces) stay solid.
                for (int j = 1; j <= solid_under && l + j < layers.size(); ++ j)
                    append(keep_solid, cached->cut[l + j]);
                if (solid_under > 0 && ! keep_solid.empty())
                    keep_solid = union_ex(keep_solid);
                Surfaces out;
                bool changed = false;
                for (Surface &s : layerm->fill_surfaces.surfaces) {
                    if (s.surface_type != stInternalSolid && s.surface_type != stInternalBridge && s.surface_type != stTop) {
                        out.push_back(std::move(s));
                        continue;
                    }
                    ExPolygons in = intersection_ex(s.expolygon, keep_solid.empty() ? shadow : diff_ex(shadow, keep_solid));
                    if (in.empty()) { out.push_back(std::move(s)); continue; }
                    changed = true;
                    for (ExPolygon &ex : diff_ex(s.expolygon, in)) out.emplace_back(s, std::move(ex));
                    for (ExPolygon &ex : in) {
                        out.emplace_back(s, std::move(ex));
                        out.back().surface_type = stInternal;
                    }
                }
                // (always put them back: the loop above moved every surface into `out`)
                layerm->fill_surfaces.surfaces = std::move(out);
                if (changed) {
                }
            }
        }
    });
}

NonplanarTopStats make_nonplanar_top(PrintObject &object, const sla::IndexedMesh &, const std::vector<Layer::ContourZCeiling> &)
{
    NonplanarTopStats stats;
    const LayerPtrs &layers = object.layers();
    // Idempotent: drop shells a previous run left in the fills (ironing can re-run without infill).
    for (Layer *layer : layers)
        for (LayerRegion *layerm : layer->regions()) {
            ExtrusionEntitiesPtr &ents = layerm->fills.entities;
            for (auto it = ents.begin(); it != ents.end();) {
                if (is_shell(*it)) { delete *it; it = ents.erase(it); }
                else ++ it;
            }
        }
    std::shared_ptr<NpCached> cached;
    {
        std::lock_guard<std::mutex> lock(g_np_cache_mutex);
        auto it = g_np_cache.find(&object);
        if (it != g_np_cache.end()) cached = it->second;
    }
    if (! cached || cached->layers.size() != layers.size() || ! std::equal(layers.begin(), layers.end(), cached->layers.begin()))
        return stats;
    for (const NpCached::Shell &sh : cached->shells) {
        if (sh.layer >= layers.size() || sh.region >= layers[sh.layer]->regions().size()) continue;
        layers[sh.layer]->regions()[sh.region]->fills.entities.push_back(sh.shell->clone());
        ++ stats.patches;
        std::vector<const ExtrusionPath *> paths;
        for (const ExtrusionEntity *k : sh.shell->entities)
            for (const ExtrusionEntity *e : static_cast<const ExtrusionEntityCollection *>(k)->entities) { paths.clear(); collect_paths(e, paths); stats.shell_paths += paths.size(); }
    }
    return stats;
}

} // namespace Slic3r
