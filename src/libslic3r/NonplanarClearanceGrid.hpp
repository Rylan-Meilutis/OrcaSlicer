#pragma once

#include "Point.hpp"
#include "Polygon.hpp"
#include "SequentialGantryGeometry.hpp"
#include "libslic3r.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace Slic3r {

// Inclusive grid coordinates. A toolhead footprint is in obstacle-minus-nozzle
// coordinates: an off-centre shroud at +Y must look towards +Y, not -Y.
struct NonplanarGridRect {
    int x0, x1, y0, y1;

    NonplanarGridRect sources(const NonplanarGridRect &offset, int nx, int ny) const
    {
        return {std::max(0, x0 + offset.x0), std::min(nx - 1, x1 + offset.x1),
                std::max(0, y0 + offset.y0), std::min(ny - 1, y1 + offset.y1)};
    }

    void include(const NonplanarGridRect &other)
    {
        x0 = std::min(x0, other.x0);
        x1 = std::max(x1, other.x1);
        y0 = std::min(y0, other.y0);
        y1 = std::max(y1, other.y1);
    }
};

// A long fan duct should not turn the nozzle into a nearly horizontal cone.
// At a pronounced jump in reach, retain the cone below it and enclose every
// reachable higher band by ONE rectangle at the lowest of those heights.
// This is only a candidate filter; every final sweep still uses the full mesh.
struct NonplanarClearanceEnvelope {
    double tangent = 1.;
    double upper_height = 0.; // zero means cone only
    NonplanarGridRect offset{};

    // Separable sliding maximum. Each source index enters and leaves the
    // queue at most once, independent of the shroud size. The caller reuses
    // raster storage that is no longer needed by the nozzle-tip pass.
    void filter_upper(float *field, float *scratch, int nx, int ny, const NonplanarGridRect &target,
                      std::vector<int> &queue, float empty) const
    {
        const auto source = target.sources(offset, nx, ny);
        queue.resize(size_t(std::max(nx, ny)));
        const auto line = [&](const float *in, float *out, size_t stride, int size,
                              int first, int last, int lo, int hi) {
            int head = 0, tail = 0, next = std::max(0, first + lo);
            for (int i = first; i <= last; ++i) {
                while (head < tail && queue[head] < i + lo) ++head;
                const int right = std::min(size - 1, i + hi);
                for (; next <= right; ++next) {
                    const float value = in[next * stride];
                    while (head < tail && in[queue[tail - 1] * stride] < value) --tail;
                    queue[tail++] = next;
                }
                out[i * stride] = head < tail ? in[queue[head] * stride] : empty;
            }
        };
        for (int y = source.y0; y <= source.y1; ++y) {
            const size_t row = size_t(y) * nx;
            line(field + row, scratch + row, 1, nx, target.x0, target.x1, offset.x0, offset.x1);
        }
        for (int x = target.x0; x <= target.x1; ++x)
            line(scratch + x, field + x, nx, ny, target.y0, target.y1, offset.y0, offset.y1);
    }
};

// Index the depth-limited profile once for all host heights and warm sweeps.
// As for nonplanar_clearance_cone_tangent, rod/lid boxes are only checked in
// final sweeps, and a smooth taper retains the ordinary 45-degree-capped cone.
class NonplanarClearanceProfile {
public:
    NonplanarClearanceProfile(const SequentialGantryGeometry &geometry, double tip, double pitch, int grid_limit)
    {
        struct Band {
            double height, radius;
            NonplanarGridRect offset;
        };
        std::vector<Band> bands;
        for (const auto &slice : geometry.slices) {
            if (slice.is_box) continue;
            Band b{slice.height, 0., {grid_limit, -grid_limit, grid_limit, -grid_limit}};
            for (const Polygon &polygon : slice.polygons)
                for (const Point &p : polygon.points) {
                    b.radius = std::max(b.radius, unscale<double>(p.cast<double>().norm()));
                    // Round outwards, allowing one cell for raster sampling.
                    const auto high = [&](double mm) {
                        return int(std::clamp(std::ceil(mm / pitch) + 1., -double(grid_limit), double(grid_limit)));
                    };
                    const double x = unscale<double>(p.x()), y = unscale<double>(p.y());
                    b.offset.include({-high(-x), high(x), -high(-y), high(y)});
                }
            if (b.offset.x0 <= b.offset.x1) bands.push_back(b);
        }
        std::stable_sort(bands.begin(), bands.end(), [](const Band &a, const Band &b) { return a.height < b.height; });
        NonplanarClearanceEnvelope envelope;
        double tangent = 1., jump = 2.;
        for (const Band &b : bands) {
            // Split at the strongest increase over the radius already covered
            // by the lower cone. Modest changes don't warrant a second filter.
            const double expected = tangent > 0. ? tip + b.height / tangent : 0.;
            if (b.height > EPSILON && expected > 0. && b.radius > jump * expected) {
                jump = b.radius / expected;
                envelope = {tangent, b.height, b.offset};
            } else if (envelope.upper_height > 0.)
                envelope.offset.include(b.offset);
            if (b.radius > tip) tangent = std::min(tangent, b.height / (b.radius - tip));
            if (envelope.upper_height == 0.) envelope.tangent = tangent;
            m_depths.emplace_back(b.height, envelope);
        }
    }

    NonplanarClearanceEnvelope at(double depth) const
    {
        const auto end = std::upper_bound(m_depths.begin(), m_depths.end(), depth + EPSILON,
            [](double z, const auto &entry) { return z < entry.first; });
        return end == m_depths.begin() ? NonplanarClearanceEnvelope{} : (end - 1)->second;
    }

private:
    std::vector<std::pair<double, NonplanarClearanceEnvelope>> m_depths;
};

// Exact integer-disk dilation used by the curved-top candidate raster. Apply
// each offset to a contiguous span, rather than testing radius and host bounds
// for every cell/neighbour. This also lets the compiler vectorize both fields.
// Physical, swept toolhead clearance remains a separate mandatory check.
class NonplanarClearanceDisk {
public:
    explicit NonplanarClearanceDisk(int radius)
    {
        for (int dy = -radius; dy <= radius; ++dy)
            for (int dx = -radius; dx <= radius; ++dx)
                if (int64_t(dx) * dx + int64_t(dy) * dy <= int64_t(radius) * radius)
                    m_offsets.emplace_back(dx, dy);
    }

    // Inputs and outputs must be distinct, sized for the complete grid. Bounds
    // are inclusive; only the requested output row inside the host is written.
    void filter_row(const float *top, const float *relative, float *flat, float *flat_relative,
                    int stride, int row, int x0, int x1, int y0, int y1, float empty) const
    {
        const size_t destination = size_t(row) * stride;
        std::fill(flat + destination + x0, flat + destination + x1 + 1, empty);
        std::fill(flat_relative + destination + x0, flat_relative + destination + x1 + 1, empty);
        for (const auto &[dx, dy] : m_offsets) {
            const int source_y = row + dy;
            if (source_y < y0 || source_y > y1) continue;
            const int begin = std::max(x0, x0 - dx);
            const int end = std::min(x1, x1 - dx);
            if (begin > end) continue;
            const float *source_top = top + size_t(source_y) * stride + begin + dx;
            const float *source_relative = relative + size_t(source_y) * stride + begin + dx;
            float *target_top = flat + destination + begin;
            float *target_relative = flat_relative + destination + begin;
            for (int i = 0; i <= end - begin; ++i) {
                target_top[i] = std::max(target_top[i], source_top[i]);
                target_relative[i] = std::max(target_relative[i], source_relative[i]);
            }
        }
    }

private:
    std::vector<std::pair<int, int>> m_offsets;
};

} // namespace Slic3r
