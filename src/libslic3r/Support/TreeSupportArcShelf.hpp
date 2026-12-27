#pragma once

#include <optional>
#include <vector>

#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Fill/FillProgress.hpp"
#include "libslic3r/Polyline.hpp"

namespace Slic3r {

// Geometry proposal only: callers must validate ordered arc deposition before
// replacing an existing branch. Anchors must come from deposited, grounded
// support, never from a model slice or an unfilled support outline.
struct TreeSupportArcShelf {
    ExPolygon footprint;
    ExPolygons anchors;
};

// All distances are in mm. model_keepout must include the configured model
// separation and the entire vertical band occupied by this shelf.
std::optional<TreeSupportArcShelf> plan_tree_support_arc_shelf(
    const ExPolygon &landing, const ExPolygons &grounded_support,
    const ExPolygons &model_keepout, double maximum_reach, double line_width);

// Smallest proposals first, with a bounded number of alternatives. A geometric
// proposal may still fail the ordered-deposition check (for example on a narrow
// hollow branch), so callers should try the next grounded anchor before falling
// back to an ordinary model-resting support.
std::vector<TreeSupportArcShelf> plan_tree_support_arc_shelf_candidates(
    const ExPolygon &landing, const ExPolygons &grounded_support,
    const ExPolygons &model_keepout, double maximum_reach, double line_width);

// Returned paths retain the anchor-to-edge deposition order. An empty result
// rejects the proposal; callers must retain their existing support solution.
Polylines generate_tree_support_arc_shelf_paths(const TreeSupportArcShelf &shelf,
    const ExPolygon &landing, const Flow &flow, double resolution,
    const FillProgressCallback *progress = nullptr,
    const Polylines &deposited_support_paths = {});

} // namespace Slic3r
