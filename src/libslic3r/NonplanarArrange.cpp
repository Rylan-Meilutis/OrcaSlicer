#include "Arrange.hpp"
#include "BoundingBox.hpp"
#include "ClipperUtils.hpp"
#include "ExPolygon.hpp"
#include "Point.hpp"
#include "Polygon.hpp"
#include "SequentialGantryGeometry.hpp"
#include "libslic3r.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <utility>
#include <vector>

namespace Slic3r::arrangement {
namespace {

// A placement preference, not permission to print. Only the actual layer
// schedule and swept XYZ checks know which roofs will be printable.
struct Placed {
    const ArrangePolygon &part;
    ArrangePolygon       *movable;
    Polygon               footprint;
    Polygon               roof;
    Polygon               outline;
    BoundingBox           box;
    BoundingBox           padded;
    Point                 movement{0, 0};

    Placed(const ArrangePolygon &p, ArrangePolygon *target)
        : part(p), movable(target), footprint(p.transformed_poly().contour), roof(p.curved_footprint), box(footprint.bounding_box()),
          padded(box)
    {
        if (!roof.empty()) {
            roof.rotate(p.rotation);
            roof.translate(p.translation);
        }
        // Reproduce the nester's square joins before rotation: a turned
        // corner can extend farther than a scalar bounding-box inflation.
        if (p.inflation > 0) {
            auto inflated = offset_ex(p.poly, float(p.inflation), jtSquare);
            if (!inflated.empty()) {
                outline = std::move(inflated.front().contour);
                outline.rotate(p.rotation);
                outline.translate(p.translation);
                padded = outline.bounding_box();
            }
        }
    }

    const Polygon &top() const { return roof.points.size() < 3 ? footprint : roof; }
    const Polygon &outer() const { return outline.empty() ? footprint : outline; }

    void translate(const Point &delta)
    {
        if (delta == Point(0, 0)) return;
        footprint.translate(delta);
        roof.translate(delta);
        outline.translate(delta);
        movement += delta;
        box.translate(delta);
        padded.translate(delta);
    }
};

// The head is fixed in machine coordinates, even if the nester rotated the
// part. A short neighbour can only intercept the lowest few slabs, or none.
static BoundingBox reach(const Placed &roof, const Placed &other, const ArrangeParams &params)
{
    double depth = roof.part.curved_depth;
    if (other.part.has_z_range)
        depth = std::min(depth, other.part.z_max - roof.part.curved_floor);
    if (depth <= 0. || roof.part.is_virt_object || other.part.is_virt_object || roof.part.is_bed_exclusion ||
        other.part.is_bed_exclusion) return {};
    const auto &bands = params.curved_bands;
    const auto end = std::upper_bound(bands.begin(), bands.end(), depth + EPSILON,
        [](double z, const CurvedArrangeBand &band) { return z < band.height; });
    return end == bands.begin() ? BoundingBox{} : (end - 1)->reach;
}

// Check only the necessary gap, not a second copy of the normal packing
// distance. A negative-Y duct needn't reserve that space towards positive Y.
static bool blocked(const Placed &part, const Placed &other, const BoundingBox &band)
{
    if (!band.defined || !BoundingBox(part.box.min + band.min, part.box.max + band.max).overlap(other.box))
        return false;
    const Point center = band.center();
    const Vec2d extent = (band.max - center).cwiseMax(center - band.min).cast<double>() * SCALING_FACTOR;
    Polygon envelope = sequential_clearance_hull(part.top(), extent);
    envelope.translate(center);
    return !intersection(envelope, other.footprint).empty();
}

static bool conflict(const Placed &a, const Placed &b, const ArrangeParams &params)
{
    return blocked(a, b, reach(a, b, params)) || blocked(b, a, reach(b, a, params));
}

// Keep every existing separation, including inflated brims, tower and the
// bed keep-outs. A densely packed plate can simply keep its original layout.
static bool can_shift(const Placed &part, const Placed &partner, const Point &delta, const std::vector<Placed> &plate,
                      const Polygon &bed, const ArrangeParams &params)
{
    if (delta == Point(0, 0)) return true;
    Placed shifted = part;
    shifted.translate(delta);
    if (!diff(shifted.outer(), bed).empty()) return false;
    for (const auto &other : plate) {
        if (&other == &part || &other == &partner) continue;
        if (other.part.is_bed_exclusion && !bed_exclusion_applies(part.part, other.part)) continue;
        if (shifted.padded.overlap(other.padded) && !intersection(shifted.outer(), other.outer()).empty()) return false;
        if (conflict(shifted, other, params) && !conflict(part, other, params)) return false;
    }
    return true;
}

static void separate(Placed &a, Placed &b, const std::vector<Placed> &plate, const Polygon &bed,
                     const BoundingBox &room, const ArrangeParams &params)
{
    const auto ab = reach(a, b, params);
    const auto ba = reach(b, a, params);
    if (!blocked(a, b, ab) && !blocked(b, a, ba)) return;

    // In addition to X/Y, try separating along the long edges of a
    // diagonally nested pair. Project the roof plus machine-axis shroud
    // against the other part, not the shroud against another shroud.
    struct Move {
        Vec2d direction;
        double distance;
    };
    constexpr size_t max_moves = 32;
    std::vector<Move> moves;
    moves.reserve(max_moves);
    const auto project = [](const Polygon &poly, const Vec2d &direction) {
        double result = -std::numeric_limits<double>::infinity();
        for (const Point &pt : poly.points)
            result = std::max(result, pt.cast<double>().dot(direction));
        return result;
    };
    const auto project_band = [](const BoundingBox &band, const Vec2d &direction) {
        return band.min.cast<double>().cwiseProduct(direction)
            .cwiseMax(band.max.cast<double>().cwiseProduct(direction)).sum();
    };
    const Vec2d toward_b = (b.box.center() - a.box.center()).cast<double>();
    const bool x_only = params.compacted_tower_growth >= 0;
    const auto consider = [&](Vec2d direction) {
        if (x_only && std::abs(direction.x()) < 1e-6) return;
        if (direction.dot(toward_b) < 0.) direction = -direction;
        if (std::any_of(moves.begin(), moves.end(), [&](const Move &m) { return m.direction.dot(direction) > 0.99999; })) return;
        double gap = project(a.outer(), direction) + project(b.outer(), -direction);
        if (ab.defined)
            gap = std::max(gap, project(a.top(), direction) + project_band(ab, direction) + project(b.footprint, -direction));
        if (ba.defined)
            gap = std::max(gap, project(a.footprint, direction) + project_band(ba, -direction) + project(b.top(), -direction));
        if (gap > 0.) moves.push_back({direction, gap + scaled<double>(0.001)});
    };
    consider(Vec2d::UnitX());
    consider(Vec2d::UnitY());
    // Take turns between outlines, longest edges first. A finely tessellated
    // arc on one part must not exhaust the budget before the other is seen.
    const std::array<const Polygon *, 4> outlines = {&a.footprint, &b.footprint, &a.top(), &b.top()};
    std::array<std::vector<Vec2d>, 4> normals;
    size_t ranks = 0;
    for (size_t i = 0; i < outlines.size(); ++i) {
        if (i >= 2 && outlines[i] == outlines[i - 2]) continue;
        auto &edges = normals[i];
        const auto &pts = outlines[i]->points;
        for (size_t j = 0; j < pts.size(); ++j) {
            const Vec2d edge = (pts[j] - pts[(j + 1) % pts.size()]).cast<double>();
            if (edge.squaredNorm() > std::pow(scaled<double>(1.), 2))
                edges.emplace_back(edge.y(), -edge.x());
        }
        const size_t count = std::min(edges.size(), max_moves);
        std::partial_sort(edges.begin(), edges.begin() + count, edges.end(), [](const Vec2d &u, const Vec2d &v) {
            if (u.squaredNorm() != v.squaredNorm()) return u.squaredNorm() > v.squaredNorm();
            return u.x() != v.x() ? u.x() < v.x() : u.y() < v.y();
        });
        ranks = std::max(ranks, count);
    }
    for (size_t rank = 0; rank < ranks; ++rank)
        for (const auto &edges : normals)
            if (rank < edges.size() && moves.size() < max_moves)
                consider(edges[rank].normalized());
    // The compacted tower's rod constraint rules out Y motion, not diagonal
    // separating planes. Project an X-only displacement onto each normal.
    if (x_only) {
        for (auto &move : moves) {
            move.distance /= std::abs(move.direction.x());
            move.direction = Vec2d(std::copysign(1., move.direction.x()), 0.);
        }
    }
    std::stable_sort(moves.begin(), moves.end(), [](const Move &x, const Move &y) { return x.distance < y.distance; });
    const auto freedom = [&](const Placed &part, const Vec2d &direction) {
        if (!part.movable) return 0.;
        double available = std::numeric_limits<double>::infinity();
        for (int axis : {0, 1}) {
            const double step = direction[axis];
            if (step > 0.) available = std::min(available, (room.max[axis] - part.padded.max[axis]) / step);
            if (step < 0.) available = std::min(available, (room.min[axis] - part.padded.min[axis]) / step);
        }
        return std::max(0., available);
    };
    for (const auto &[direction, gap] : moves) {
        if (params.stopcondition && params.stopcondition()) return;
        const double lo = std::max(0., gap - freedom(b, direction)), hi = std::min(gap, freedom(a, -direction));
        if (lo > hi) continue;
        // Obstacles may constrain both ends more tightly than the bed does.
        const std::array<double, 5> splits = {std::clamp(0.5 * gap, lo, hi), lo, hi, lo + 0.25 * (hi - lo), hi - 0.25 * (hi - lo)};
        for (auto split = splits.begin(); split != splits.end(); ++split) {
            if (std::find(splits.begin(), split, *split) != split) continue;
            const double distance = *split;
            Point dl = (-distance * direction).array().round().cast<coord_t>().matrix();
            Point dr = ((gap - distance) * direction).array().round().cast<coord_t>().matrix();
            if (!can_shift(a, b, dl, plate, bed, params) || !can_shift(b, a, dr, plate, bed, params)) continue;
            a.translate(dl);
            b.translate(dr);
            return;
        }
    }
}

} // namespace

void space_curved_roofs(ArrangePolygons &items, const ArrangePolygons &fixed, const Points &bed, const ArrangeParams &params)
{
    if (bed.size() < 3 || params.curved_bands.empty() || params.is_seq_print || params.is_belt ||
        (params.stopcondition && params.stopcondition())) return;
    const Polygon boundary(bed);
    const BoundingBox room(bed);
    // Count first, before rotating and inflating potentially thousands of
    // copies. Virtual obstacles constrain shifts but don't need roof space.
    struct Count { size_t total = 0, physical = 0; bool curved = false; };
    std::map<int, Count> counts;
    for (const auto *group : std::array<const ArrangePolygons *, 2>{&items, &fixed})
        for (const auto &part : *group) {
            if (!part.is_arranged()) continue;
            Count &count = counts[part.bed_idx];
            ++count.total;
            if (part.is_virt_object || part.is_bed_exclusion) continue;
            ++count.physical;
            count.curved |= part.curved_depth > 0.;
        }
    std::map<int, std::vector<Placed>> plates;
    for (const auto &[id, count] : counts)
        if (count.curved && count.physical >= 2 && count.total + params.excluded_regions.size() <= 128)
            plates[id].reserve(count.total + params.excluded_regions.size());
    for (auto &part : items)
        if (auto it = plates.find(part.bed_idx); it != plates.end())
            it->second.emplace_back(part, (part.is_virt_object || part.is_wipe_tower || part.locked_plate >= 0) ? nullptr : &part);
    for (const auto &part : fixed)
        if (auto it = plates.find(part.bed_idx); it != plates.end())
            it->second.emplace_back(part, nullptr);
    for (auto &[id, plate] : plates) {
        // Printer keep-outs repeat on each bed, including overflow beds
        // without an explicitly placed copy of the exclusion polygon.
        for (const auto &exclusion : params.excluded_regions)
            plate.emplace_back(exclusion, nullptr);
        for (size_t i = 0; i < plate.size(); ++i) {
            if (params.stopcondition && params.stopcondition()) return;
            for (size_t j = 0; j < i; ++j)
                if (plate[i].movable || plate[j].movable)
                    separate(plate[i], plate[j], plate, boundary, room, params);
        }
    }
    for (const auto &[id, plate] : plates)
        for (const Placed &placement : plate)
            if (placement.movable)
                placement.movable->translation += placement.movement;
}
} // namespace Slic3r::arrangement
