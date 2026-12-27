#pragma once

#include "../ArcFitter.hpp"
#include "../Circle.hpp"
#include "../ExtrusionEntity.hpp"
#include "../Point.hpp"
#include "../Polyline.hpp"
#include "../libslic3r.h"

#include <cmath>
#include <cstddef>

namespace Slic3r::PlanarSegments {

// Fitted paths can retain only the two arc endpoints. A chord can cross
// empty space and offer fictitious support. Subdivide arcs to a tighter
// tolerance than the contact margin and reject unrecognized transport.
template<class Visit>
bool visit_segments(const ExtrusionPath &path, bool emit_arcs, Visit &&visit)
{
    const auto &points = path.polyline.points;
    if (points.size() < 2) return false;
    auto xy = [&points](size_t i) -> Vec2d { return points[i].to_point().cast<double>() * SCALING_FACTOR; };
    auto linear = [&](size_t i, size_t last) {
        for (; i < last; ++i)
            if (!visit(xy(i), xy(i + 1), i + 1)) return false;
        return true;
    };
    if (!emit_arcs || path.polyline.fitting_result.empty())
        return linear(0, points.size() - 1);

    size_t next = 0;
    for (const PathFittingData &move : path.polyline.fitting_result) {
        if (move.start_point_index != next || move.end_point_index >= points.size() || move.end_point_index <= next)
            return false;
        if (move.path_type == EMovePathType::Linear_move) {
            if (!linear(next, move.end_point_index)) return false;
        } else {
            const ArcSegment &arc = move.arc_data;
            if ((move.path_type != EMovePathType::Arc_move_cw && move.path_type != EMovePathType::Arc_move_ccw) ||
                !arc.is_valid() || arc.start_point != points[next].to_point() ||
                arc.end_point != points[move.end_point_index].to_point())
                return false;
            const double radius = arc.radius * SCALING_FACTOR;
            if (!(radius > 0.) || !std::isfinite(arc.angle_radians)) return false;
            const double count = std::ceil(std::abs(arc.angle_radians) * std::sqrt(radius / (8. * 0.005)));
            if (!(count > 0.) || count > 10000.) return false;
            const Vec2d center = arc.center.cast<double>() * SCALING_FACTOR;
            Vec2d from = xy(next);
            for (int i = 1; i < int(count); ++i) {
                const double a = arc.polar_start_theta + arc.angle_radians * i / count;
                const Vec2d to = center + radius * Vec2d(std::cos(a), std::sin(a));
                if (!visit(from, to, size_t(-1))) return false;
                from = to;
            }
            if (!visit(from, xy(move.end_point_index), move.end_point_index)) return false;
        }
        next = move.end_point_index;
    }
    return next + 1 == points.size();
}

} // namespace Slic3r::PlanarSegments
