#pragma once

#include "BoundingBox.hpp"
#include "Point.hpp"
#include "SequentialGantryGeometry.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace Slic3r {

// Scoped to a pass over one immutable head. The caller owns the geometry;
// only its validated footprints are shared, never a path or its result.
class NonplanarSelfClearance {
public:
    explicit NonplanarSelfClearance(const SequentialGantryGeometry &geometry);
    NonplanarSelfClearance(SequentialGantryGeometry &&) = delete;

    const std::vector<BoundingBox> &bounds() const { return band_bounds; }
    double maximum_xy_reach(double height) const;
    ToolheadCollision check(const std::vector<Vec3d> &points, double line_width, double layer_height,
                            size_t *collision_segment = nullptr,
                            const std::function<void()> &throw_if_canceled = {}) const;

private:
    const SequentialGantryGeometry &gantry;
    std::vector<BoundingBox> band_bounds;
    std::vector<double> cumulative_reach;
};

// Append-only history for a print. A later descent can revisit any previous
// layer: index the prefix heights but never discard the obstacles themselves.
class NonplanarObstacleHistory {
public:
    void clear() { layers.clear(); }
    void append_layer(const std::vector<PrintedToolpathObstacle> &obstacles);
    size_t first_candidate(const std::vector<PrintedToolpathObstacle> &obstacles, double z) const;

private:
    struct LayerPeak { size_t peak, end; };
    std::vector<LayerPeak> layers;
};

} // namespace Slic3r
