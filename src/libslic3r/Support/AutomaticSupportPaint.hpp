#pragma once

#include "libslic3r/AABBTreeIndirect.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include <atomic>
#include <admesh/stl.h>
#include <vector>

namespace Slic3r {

// Meshes and probes use the same build-plate coordinate system, including part offsets.
struct SupportPaintMesh {
    indexed_triangle_set triangles;
    AABBTreeIndirect::Tree<3, float> tree;
};

// Bound the cell-center lattice spacing in world coordinates, including scaled instances.
int support_paint_sample_divisions(const Vec3f &a, const Vec3f &b, const Vec3f &c,
                                   const Transform3d &transform, float brush_radius);

// Lateral enclosure below a downward-facing contact suggests a cavity. This is
// a bounded geometric classification, not a guarantee of a printable support route.
bool support_contact_is_interior(const Vec3f &point, const std::vector<SupportPaintMesh> &meshes,
                                 const std::atomic<bool> &cancel);

// Screen slender side walls for fin attachments. Slicing still validates
// actual tab coverage, full fin clearance, and build-plate bounds.
bool support_fin_paint_candidate(const Vec3f &point, const Vec3d &normal, double reach,
                                 const std::vector<SupportPaintMesh> &meshes, const std::atomic<bool> &cancel);

// Preserve complete original facet subtrees (including blockers and unpainted
// subdivisions), rather than letting automatic brush footprints overwrite them.
void retain_existing_support_paint(TriangleSelector &generated,
                                  const TriangleSelector::TriangleSplittingData &existing);

} // namespace Slic3r
