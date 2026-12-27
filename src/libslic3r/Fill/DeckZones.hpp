#pragma once

#include "../ExPolygon.hpp"

namespace Slic3r {

class ExtrusionEntityCollection;

// Only the order of whole bands changes. For a buried solid island with
// partial bearing, all new stops and starts must be inside the landing mask.
bool stagger_solid_deck_zones(ExtrusionEntityCollection &collection, bool monotonic,
                              const ExPolygons *landings = nullptr);

} // namespace Slic3r
