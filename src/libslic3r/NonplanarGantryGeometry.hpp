#pragma once

#include "SequentialGantryGeometry.hpp"
#include <string>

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
// center. Its lower face never rises above a non-box slab's lower face.
// Rod/lid boxes are checked by the exact swept geometry, not this radial cone.
double nonplanar_clearance_cone_tangent(const SequentialGantryGeometry &geometry, double tip_radius);
}
