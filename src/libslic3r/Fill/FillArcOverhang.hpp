#pragma once

#include "FillBase.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

namespace Slic3r {

class PrintRegionConfig;

// The outside edge of an arc roof need not be fully covered by a round
// extrusion. Retain its selected surface so no unsupported wall is printed
// in the scallops between adjacent arcs. Empty fills own no surface.
class ArcFillPaths final : public ExtrusionEntityCollection
{
public:
    explicit ArcFillPaths(const ExPolygon &surface) : roof(surface) {}
    ExtrusionEntity *clone() const override { return new ArcFillPaths(*this); }
    ExtrusionEntity *clone_move() override { return new ArcFillPaths(std::move(*this)); }
    ExPolygon roof;
};

// Visit the walls that survive replacement by arc fill, in perimeter order.
// The anchor pass must not rely on unsupported fragments for its foundation.
void visit_arc_perimeters(const std::vector<const ExtrusionEntity *> &walls,
                          const std::vector<const ExtrusionEntity *> &fills,
                          const PrintRegionConfig &config, bool anchors_only,
                          const std::function<void(const ExtrusionPath &)> &visit);

class FillArcOverhang final : public Fill
{
public:
    Fill *clone() const override { return new FillArcOverhang(*this); }
    bool  is_self_crossing() override { return false; }
    bool  no_sort() const override { return true; }

protected:
    unsigned int m_refinement_depth = 0;

    void _fill_surface_single(const FillParams              &params,
                              unsigned int                   thickness_layers,
                              const std::pair<float, Point> &direction,
                              ExPolygon                      expolygon,
                              Polylines                     &polylines_out) override;

    float _layer_angle(size_t) const override { return 0.f; }
};

} // namespace Slic3r
