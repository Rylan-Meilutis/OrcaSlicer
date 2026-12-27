#include "DeckZones.hpp"

#include "../ExPolygon.hpp"
#include "../ExtrusionEntity.hpp"
#include "../ExtrusionEntityCollection.hpp"
#include "../Point.hpp"
#include "../Polyline.hpp"
#include "../libslic3r.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <typeinfo>
#include <utility>
#include <vector>

namespace Slic3r {
namespace {

constexpr size_t bands = 6;
constexpr size_t min_rows = 4 * bands;
using Order = std::array<size_t, bands>;
using Boundaries = std::array<size_t, bands + 1>;

struct Schedule {
    Boundaries cuts;
    Order order;
    double benefit = 0.;
};

// Compare all 24 orders of the middle bands. Holding the ends fixed keeps
// the original entry/exit, including approaches to holes and other islands.
// Length is proportional to both volume and elapsed deposition time within
// this uniform bead. Weight recent material more than distant/older bands;
// this ranks local reheating, not a temperature prediction.
void schedule_run(const Points3 &points, const std::vector<size_t> &rows, const ExPolygons *landings, Schedule &best)
{
    if (rows.size() < min_rows)
        return;
    Boundaries cuts;
    cuts.front() = rows.front();
    cuts.back() = rows.back() + 1;
    for (size_t i = 1; i < bands; ++i) {
        const size_t row = 2 * (i * rows.size() / (2 * bands)); // restart on the same side
        cuts[i] = rows[row];
        if (landings) {
            // A tapered wall can leave one end of a raster without a seat.
            // Try the nearest even row, not a new vertex mid-extrusion.
            const auto supported = [&](size_t candidate) {
                const Point p = points[rows[candidate]].to_point();
                return std::any_of(landings->begin(), landings->end(), [&](const ExPolygon &e) { return e.contains(p); });
            };
            if (!supported(row)) {
                if (rows.size() < 6 * bands) return;
                if (supported(row - 2))
                    cuts[i] = rows[row - 2];
                else if (supported(row + 2))
                    cuts[i] = rows[row + 2];
                else
                    return;
            }
        }
    }

    double total = 0.;
    std::array<double, bands> length{};
    for (size_t i = 0; i < bands; ++i) {
        for (size_t j = cuts[i]; j < cuts[i + 1]; ++j)
            length[i] += (points[j + 1] - points[j]).cast<double>().norm();
        total += length[i];
    }
    Order order{0, 1, 2, 3, 4, 5};
    struct Exposure {
        double neighbors = 0., peak = 0.;
    };
    const auto exposure = [&] {
        Exposure result;
        for (size_t i = 0; i < bands; ++i) {
            // A lower mean is not enough. Check the retained load at
            // fixed band centers and half-way between them. Add the new
            // band to the load at entry: do not credit it with cooling
            // earlier bands while it is still being deposited.
            std::array<double, 2 * bands - 1> load{};
            double elapsed = 0.;
            for (size_t j = i + 1; j-- > 0;) {
                const double retained = length[order[j]] / (1. + bands * elapsed / total);
                for (size_t x = 0; x < load.size(); ++x) {
                    const double offset = .5 * x - order[j];
                    load[x] += retained / (1. + offset * offset);
                }
                if (j != i) {
                    const double distance = double(order[i]) - double(order[j]);
                    result.neighbors += length[order[i]] * retained / (distance * distance * total);
                    elapsed += length[order[j]];
                }
            }
            result.peak = std::max(result.peak, *std::max_element(load.begin(), load.end()));
        }
        return result;
    };
    const Exposure baseline = exposure();
    while (std::next_permutation(order.begin() + 1, order.end() - 1)) {
        double travel = 0.;
        for (size_t i = 1; i < bands; ++i)
            travel += (points[cuts[order[i]]] - points[cuts[order[i - 1] + 1]]).cast<double>().norm();
        if (travel > .10 * total)
            continue;
        const Exposure candidate = exposure();
        const double benefit = baseline.neighbors - candidate.neighbors;
        if (candidate.peak <= baseline.peak && benefit >= .2 * baseline.neighbors && benefit > best.benefit)
            best = {cuts, order, benefit};
    }
}

// A run advances by one bead at each turnaround. A hole, a change of
// direction or a long connector ends it. Only start at an existing vertex
// leading into a full stroke, never halfway along a road or on a short link.
void find_runs(const ExtrusionPath &path, const ExPolygons *landings, Schedule &best)
{
    const Points3 &points = path.polyline.points;
    // Each pass needs two vertices and a nonzero link to the next pass.
    // Skip the many short paths around holes without allocating a row list.
    if (points.size() < 2 * min_rows)
        return;
    const double width = scale_(path.width);
    std::vector<size_t> rows;
    rows.reserve(points.size() / 2);
    Vec2d axis;
    double advance = 0., link = 0.;
    for (size_t i = 0; i + 1 < points.size(); ++i) {
        const Vec2d delta = (points[i + 1].to_point() - points[i].to_point()).cast<double>();
        const double length = delta.norm();
        if (length < 4 * width) {
            link += length;
            continue;
        }
        if (!rows.empty()) {
            const Vec2d shift = (points[i].to_point() - points[rows.back() + 1].to_point()).cast<double>();
            const double step = axis.x() * shift.y() - axis.y() * shift.x();
            if (link > 4 * width || std::abs(step) < .5 * width || std::abs(step) > 1.5 * width ||
                step * advance < 0. || axis.dot(delta) * (rows.size() % 2 ? -1. : 1.) < .9999 * length) {
                schedule_run(points, rows, landings, best);
                rows.clear();
            }
            advance = step;
        }
        if (rows.empty()) {
            axis = delta / length;
            advance = 0.;
        }
        rows.push_back(i);
        link = 0.;
    }
    schedule_run(points, rows, landings, best);
}

} // namespace

bool stagger_solid_deck_zones(ExtrusionEntityCollection &collection, bool monotonic, const ExPolygons *landings)
{
    if (collection.print_before_walls)
        return false;
    // Fill::fill_surface_extrusion appends a collection for each island.
    if (collection.size() == 1 && collection.entities.front()->is_collection() && collection.can_reverse())
        return stagger_solid_deck_zones(*static_cast<ExtrusionEntityCollection *>(collection.entities.front()), monotonic, landings);
    if (collection.no_sort != monotonic || (!monotonic && !collection.can_reverse()))
        return false;

    // At most five new starts per island, in the run with the largest gain.
    const ExtrusionPath *chosen = nullptr;
    Schedule best;
    size_t count = 0;
    for (const ExtrusionEntity *entity : collection) {
        if (typeid(*entity) != typeid(ExtrusionPath))
            return false;
        const auto &path = static_cast<const ExtrusionPath &>(*entity);
        count += path.polyline.size();
        if (count > 16384 || path.polyline.size() < 2 || path.role() != erSolidInfill || !path.can_reverse() || path.is_closed() ||
            path.is_force_no_extrusion() || path.width <= 0.f || path.height <= 0.f || path.mm3_per_mm <= 0. ||
            path.shrinkage_compensation || path.z_contoured || path.contour_z_generated || path.nonplanar_infill ||
            path.nonplanar_surface || path.nonplanar_shell || path.nonplanar_schedule_owned || !path.np_flow.empty() ||
            path.nonplanar_transition || path.nonplanar_replacement_remainder || path.nonplanar_feature_transition ||
            path.nonplanar_leveling_transition || path.staggered_perimeter || path.staggered_transition ||
            path.smooth_outer_wall || path.nonplanar_interlocking_wall || path.support_arc_shelf ||
            !path.polyline.fitting_result.empty() ||
            std::any_of(path.polyline.points.begin(), path.polyline.points.end(), [](const Point3 &p) { return p.z() != 0; }))
            return false;
        const double previous = best.benefit;
        find_runs(path, landings, best);
        if (best.benefit > previous)
            chosen = &path;
    }
    if (!chosen)
        return false;

    const auto &points = chosen->polyline.points;
    best.cuts.front() = 0;
    best.cuts.back() = points.size() - 1;
    ExtrusionEntityCollection planned;
    planned.no_sort = true;
    planned.entities.reserve(collection.size() + bands - 1);
    for (const ExtrusionEntity *entity : collection) {
        if (entity != chosen) {
            planned.append(*entity);
            continue;
        }
        for (size_t i = 0; i < bands; ++i) {
            const size_t first = best.cuts[best.order[i]];
            while (i + 1 < bands && best.order[i + 1] == best.order[i] + 1)
                ++i;
            const size_t last = best.cuts[best.order[i] + 1];
            Polyline3 line;
            line.points.assign(points.begin() + first, points.begin() + last + 1);
            planned.append(ExtrusionPath(std::move(line), *chosen));
        }
    }
    collection.swap(planned);
    return true;
}

} // namespace Slic3r
