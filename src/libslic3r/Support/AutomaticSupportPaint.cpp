#include "AutomaticSupportPaint.hpp"
#include "libslic3r/AABBTreeIndirect.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleSelector.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cmath>
#include <igl/Hit.h>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace Slic3r {

int support_paint_sample_divisions(const Vec3f &a, const Vec3f &b, const Vec3f &c,
                                   const Transform3d &transform, float brush_radius)
{
    const double max_edge = std::max({(transform.linear() * (a - b).cast<double>()).norm(),
                                     (transform.linear() * (b - c).cast<double>()).norm(),
                                     (transform.linear() * (c - a).cast<double>()).norm()});
    const double divisions = std::ceil(max_edge / double(brush_radius));
    if (!a.allFinite() || !b.allFinite() || !c.allFinite() || !transform.matrix().allFinite() ||
        !std::isfinite(brush_radius) || brush_radius <= 0.f || !std::isfinite(divisions) ||
        divisions > double(std::numeric_limits<int>::max()))
        throw std::runtime_error("Invalid geometry size for automatic support painting");
    // Every elementary triangle lies within 2/3 of its longest edge of an
    // adjacent lattice center. Edge step <= radius therefore leaves overlap.
    return std::max(1, int(divisions));
}

bool support_contact_is_interior(const Vec3f &point, const std::vector<SupportPaintMesh> &meshes,
                                 const std::atomic<bool> &cancel)
{
    const Vec3d origin = (point - Vec3f(0.f, 0.f, 0.05f)).cast<double>();
    // Opposite pairs are four positions apart. Diagonals avoid depending on
    // whether a long tunnel happens to align with the printer's X or Y axis.
    const std::array<Vec3d, 8> directions{{
        {1., 0., 0.}, {1., 1., 0.}, {0., 1., 0.}, {-1., 1., 0.},
        {-1., 0., 0.}, {-1., -1., 0.}, {0., -1., 0.}, {1., -1., 0.}}};
    std::array<bool, 8> blocked{};
    unsigned count = 0;
    for (size_t i = 0; i < directions.size(); ++i) {
        for (const SupportPaintMesh &mesh : meshes) {
            if (cancel.load()) return false;
            igl::Hit<float> hit;
            if (AABBTreeIndirect::intersect_ray_first_hit(mesh.triangles.vertices, mesh.triangles.indices,
                    mesh.tree, origin, directions[i], hit) && hit.t > 0.01f) {
                blocked[i] = true;
                ++count;
                break;
            }
        }
    }
    unsigned opposed = 0;
    for (size_t i = 0; i < 4; ++i)
        opposed += blocked[i] && blocked[i + 4];
    return count >= 6 && opposed >= 2;
}

void retain_existing_support_paint(TriangleSelector &generated,
                                  const TriangleSelector::TriangleSplittingData &existing)
{
    if (existing.triangles_to_split.empty()) return;
    auto combined = generated.serialize();
    if (existing.bitstream.size() > size_t(std::numeric_limits<int>::max()) ||
        combined.bitstream.size() > size_t(std::numeric_limits<int>::max()) - existing.bitstream.size())
        throw std::length_error("Support paint bitstream is too large");
    std::unordered_set<int> protected_faces;
    for (const auto &[face, offset] : existing.triangles_to_split)
        protected_faces.insert(face);
    auto &mapping = combined.triangles_to_split;
    mapping.erase(std::remove_if(mapping.begin(), mapping.end(), [&](const auto &entry) {
        return protected_faces.count(entry.triangle_idx) != 0;
    }), mapping.end());
    const int offset = int(combined.bitstream.size());
    combined.bitstream.insert(combined.bitstream.end(), existing.bitstream.begin(), existing.bitstream.end());
    for (const auto &[face, bit] : existing.triangles_to_split)
        mapping.emplace_back(face, bit + offset);
    // Start from a clean selector: deserialize(false) cannot replace a split root.
    generated.deserialize(combined, true, EnforcerBlockerType::FIN_SUPPORT);
}

bool support_fin_paint_candidate(const Vec3f &point, const Vec3d &normal, double reach,
                                 const std::vector<SupportPaintMesh> &meshes, const std::atomic<bool> &cancel)
{
    if (!point.allFinite() || !normal.allFinite() || std::abs(normal.z()) > 1e-5 ||
        point.z() < 6.f || !std::isfinite(reach) || reach < 0.25 || cancel.load()) return false;
    const Vec3d side = Vec3d(normal.x(), normal.y(), 0.).normalized();
    if (!side.allFinite() || side.squaredNorm() < 0.5) return false;
    const Vec3d origin = point.cast<double>();
    auto hit_before = [&](const Vec3d &start, const Vec3d &direction, double limit) {
        for (const auto &mesh : meshes) {
            igl::Hit<float> hit;
            if (AABBTreeIndirect::intersect_ray_first_hit(mesh.triangles.vertices, mesh.triangles.indices,
                    mesh.tree, start, direction, hit) && hit.t > 0.001f && hit.t <= limit) return true;
        }
        return false;
    };
    // Fin attachments stabilize slender walls, not broad overhang contacts.
    constexpr double max_wall_thickness = 3.;
    if (!hit_before(origin - 0.05 * side, -side, max_wall_thickness) ||
        hit_before(origin + 0.05 * side, side, reach) || support_contact_is_interior(point, meshes, cancel)) return false;
    for (const double offset : {0.2, 0.5 * reach, reach})
        if (hit_before(origin + offset * side, -Vec3d::UnitZ(), point.z())) return false;
    return !cancel.load();
}

} // namespace Slic3r
