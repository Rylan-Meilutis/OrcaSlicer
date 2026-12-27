#pragma once

#include "SequentialGantryGeometry.hpp"
#include "Polygon.hpp"
#include <limits>
#include <string>
#include <vector>

namespace Slic3r {
class ConfigBase;
class TriangleMesh;

// Conservative slab footprints with a finely resolved physical nozzle tip.
// Unlike the sequential-print envelope, triangles are clipped to each slab
// before projection; high toolhead corners cannot inflate the tip footprint.
// The existing STL convention is preserved: lowest mesh Z is the nozzle tip,
// while the nozzle's XY axis must be at the mesh's XY origin.
SequentialGantryGeometry process_nonplanar_gantry_mesh(const TriangleMesh &mesh);
SequentialGantryGeometry process_nonplanar_gantry_model(const std::string &path);
SequentialGantryGeometry load_nonplanar_gantry_geometry(const ConfigBase &config);

// Candidate-selection cone starts at the physical flat-tip radius, not its
// center. Its lower face never rises above a non-box slab's lower face within
// the supplied descent below the highest material. Exact sweeps always use
// the complete head, including higher slabs and rod/lid boxes.
double nonplanar_clearance_cone_tangent(const SequentialGantryGeometry &geometry, double tip_radius,
                                       double maximum_descent = std::numeric_limits<double>::infinity());

// Transition masks use the union of convex sweeps below each layer. A
// nested band becomes redundant only above the height of its cover. This
// shortcut does not apply to contact or motion clearance.
struct NonplanarCorridorBand {
    double height;
    double ceiling = std::numeric_limits<double>::infinity();
    Polygons hulls;
};
std::vector<NonplanarCorridorBand> nonplanar_corridor_bands(const SequentialGantryGeometry &geometry);
}
