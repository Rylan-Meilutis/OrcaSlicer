#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/AABBTreeIndirect.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/TriangleSelector.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Support/TypedSupportPaint.hpp"
#include "libslic3r/Support/AutomaticSupportPaint.hpp"
#include <atomic>
#include <cstddef>
#include <vector>
#include <memory>
#include <utility>
#include <Eigen/Geometry>

using namespace Slic3r;

namespace {
Polygon rectangle(int x0, int y0, int x1, int y1)
{
    return Polygon{Points{Point(x0, y0), Point(x1, y0), Point(x1, y1), Point(x0, y1)}};
}
double contact_area(const ExPolygons &polygons)
{
    double result = 0;
    for (const ExPolygon &polygon : polygons) result += polygon.area();
    return result;
}

void add_paint_box(std::vector<SupportPaintMesh> &meshes, const Vec3d &size, const Vec3d &offset,
                   const Transform3d &transform = Transform3d::Identity())
{
    SupportPaintMesh mesh;
    mesh.triangles = its_make_cube(size.x(), size.y(), size.z());
    Transform3d placement = Transform3d::Identity();
    placement.translation() = offset;
    its_transform(mesh.triangles, Transform3d(transform * placement), true);
    mesh.tree = AABBTreeIndirect::build_aabb_tree_over_indexed_triangle_set(mesh.triangles.vertices, mesh.triangles.indices);
    meshes.emplace_back(std::move(mesh));
}

std::vector<SupportPaintMesh> paint_cavity(bool end_walls, bool floor,
                                          const Transform3d &transform = Transform3d::Identity())
{
    std::vector<SupportPaintMesh> meshes;
    add_paint_box(meshes, {24., 24., 2.}, {-12., -12., 20.}, transform);
    add_paint_box(meshes, {2., 24., 20.}, {-12., -12., 0.}, transform);
    add_paint_box(meshes, {2., 24., 20.}, {10., -12., 0.}, transform);
    if (end_walls) {
        add_paint_box(meshes, {24., 2., 20.}, {-12., -12., 0.}, transform);
        add_paint_box(meshes, {24., 2., 20.}, {-12., 10., 0.}, transform);
    }
    if (floor) add_paint_box(meshes, {24., 24., 2.}, {-12., -12., 0.}, transform);
    return meshes;
}
}

TEST_CASE("Automatic support painting recognizes enclosed and open bottom cavities", "[SupportPaint]")
{
    const std::atomic<bool> cancel{false};
    CHECK(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), paint_cavity(true, true), cancel));
    CHECK(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), paint_cavity(true, false), cancel));
    CHECK(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), paint_cavity(false, false), cancel));
}

TEST_CASE("Automatic support brushes cover a scaled exterior facet without untyped gaps", "[SupportPaint]")
{
    indexed_triangle_set triangle;
    triangle.vertices = {Vec3f(0.f, 0.f, 0.f), Vec3f(0.f, 8.f, 0.f), Vec3f(12.f, 0.f, 0.f)};
    triangle.indices.emplace_back(0, 1, 2);
    const TriangleMesh mesh(triangle);
    TriangleSelector selector(mesh);
    Transform3d transform = Transform3d::Identity();
    transform.scale(Vec3d(2., 3., 1.));
    constexpr float radius = 1.5f;
    const Vec3f &a = triangle.vertices[0];
    const Vec3f &b = triangle.vertices[1];
    const Vec3f &c = triangle.vertices[2];
    const int divisions = support_paint_sample_divisions(a, b, c, transform, radius);
    CHECK(divisions > support_paint_sample_divisions(a, b, c, Transform3d::Identity(), radius));
    for (int i = 0; i < divisions; ++i) {
        for (int j = 0; j < divisions - i; ++j) {
            const float u = (float(i) + 1.f / 3.f) / float(divisions);
            const float v = (float(j) + 1.f / 3.f) / float(divisions);
            const Vec3f point = a * (1.f - u - v) + b * u + c * v;
            auto cursor = std::make_unique<TriangleSelector::Sphere>(point, point + Vec3f::UnitZ(), radius,
                transform, TriangleSelector::ClippingPlane{});
            selector.select_patch(0, std::move(cursor), EnforcerBlockerType::NORMAL_SUPPORT, transform, true, 89.99f);
        }
    }
    CHECK(selector.num_facets(EnforcerBlockerType::NORMAL_SUPPORT) > 0);
    CHECK(selector.num_facets(EnforcerBlockerType::NONE) == 0);
    CHECK_THROWS(support_paint_sample_divisions(a, b, c, transform, 0.f));
}

TEST_CASE("Automatic support painting keeps exposed overhangs normal", "[SupportPaint]")
{
    const std::atomic<bool> cancel{false};
    std::vector<SupportPaintMesh> meshes;
    add_paint_box(meshes, {24., 24., 2.}, {-12., -12., 20.});
    CHECK_FALSE(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), meshes, cancel));
    add_paint_box(meshes, {2., 24., 20.}, {-12., -12., 0.});
    CHECK_FALSE(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), meshes, cancel));
    add_paint_box(meshes, {24., 2., 20.}, {-12., -12., 0.});
    CHECK_FALSE(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), meshes, cancel));
}

TEST_CASE("Automatic fin painting screens for slender exterior walls with a clear route down", "[SupportPaint]")
{
    const std::atomic<bool> cancel{false};
    std::vector<SupportPaintMesh> meshes;
    add_paint_box(meshes, {2., 20., 20.}, {0., 0., 0.});
    const Vec3f side{2.f, 10.f, 12.f};
    CHECK(support_fin_paint_candidate(side, Vec3d::UnitX(), 8., meshes, cancel));
    CHECK_FALSE(support_fin_paint_candidate(side, Vec3d::UnitZ(), 8., meshes, cancel));
    CHECK_FALSE(support_fin_paint_candidate(Vec3f(2.f, 10.f, 2.f), Vec3d::UnitX(), 8., meshes, cancel));
    add_paint_box(meshes, {5., 20., 5.}, {3., 0., 0.});
    CHECK_FALSE(support_fin_paint_candidate(side, Vec3d::UnitX(), 8., meshes, cancel));
}

TEST_CASE("Automatic support cavity probes honor transformed part positions and cancellation", "[SupportPaint]")
{
    Transform3d transform = Transform3d::Identity();
    transform.translate(Vec3d(173., -62., 3.));
    transform.rotate(Eigen::AngleAxisd(0.37, Vec3d::UnitZ()));
    transform.scale(Vec3d(-1.5, 0.8, 1.2));
    const auto meshes = paint_cavity(true, false, transform);
    const Vec3f point = (transform * Vec3d(0., 0., 20.)).cast<float>();
    std::atomic<bool> cancel{false};
    CHECK(support_contact_is_interior(point, meshes, cancel));
    CHECK_FALSE(support_contact_is_interior(Vec3f(0.f, 0.f, 20.f), meshes, cancel));
    cancel = true;
    CHECK_FALSE(support_contact_is_interior(point, meshes, cancel));
}

TEST_CASE("Automatic support painting preserves manual facets and split blockers", "[SupportPaint]")
{
    const TriangleMesh mesh = make_cube(20., 20., 20.);
    TriangleSelector existing(mesh);
    const auto face = mesh.its.indices.front();
    const Vec3f center = (mesh.its.vertices[face[0]] + mesh.its.vertices[face[1]] + mesh.its.vertices[face[2]]) / 3.f;
    auto cursor = std::make_unique<TriangleSelector::Sphere>(center, center - Vec3f::UnitZ(), 2.f,
        Transform3d::Identity(), TriangleSelector::ClippingPlane{});
    existing.select_patch(0, std::move(cursor), EnforcerBlockerType::BLOCKER, Transform3d::Identity(), true);
    existing.set_facet(6, EnforcerBlockerType::TREE_SUPPORT);
    existing.set_facet(7, EnforcerBlockerType::FIN_SUPPORT);
    const auto paint = existing.serialize();
    REQUIRE(existing.num_facets(EnforcerBlockerType::BLOCKER) > 0);
    TriangleSelector generated(mesh);
    for (size_t i = 0; i < mesh.its.indices.size(); ++i)
        generated.set_facet(int(i), EnforcerBlockerType::NORMAL_SUPPORT);
    retain_existing_support_paint(generated, paint);
    CHECK(generated.num_facets(EnforcerBlockerType::BLOCKER) == existing.num_facets(EnforcerBlockerType::BLOCKER));
    CHECK(generated.num_facets(EnforcerBlockerType::TREE_SUPPORT) == existing.num_facets(EnforcerBlockerType::TREE_SUPPORT));
    CHECK(generated.num_facets(EnforcerBlockerType::FIN_SUPPORT) == existing.num_facets(EnforcerBlockerType::FIN_SUPPORT));
    CHECK(generated.num_facets(EnforcerBlockerType::NONE) > 0);
    CHECK(generated.num_facets(EnforcerBlockerType::NORMAL_SUPPORT) > 0);

    const auto first_result = generated.serialize();
    TriangleSelector rerun(mesh);
    for (size_t i = 0; i < mesh.its.indices.size(); ++i)
        rerun.set_facet(int(i), EnforcerBlockerType::TREE_SUPPORT);
    retain_existing_support_paint(rerun, first_result);
    CHECK(rerun.serialize() == first_result);
}

TEST_CASE("Typed support contacts partition demand with blocker precedence", "[SupportPaint]")
{
    const ExPolygons demand{ExPolygon(rectangle(0, 0, 10000, 10000))};
    const auto result = partition_painted_support_contacts(demand,
        {rectangle(0, 0, 6000, 10000)}, {rectangle(4000, 0, 8000, 10000)},
        {rectangle(0, 0, 1000, 10000)});
    CHECK_THAT(contact_area(result.normal), Catch::Matchers::WithinAbs(50000000., 1.));
    CHECK_THAT(contact_area(result.tree), Catch::Matchers::WithinAbs(20000000., 1.));
    CHECK_THAT(contact_area(result.automatic), Catch::Matchers::WithinAbs(20000000., 1.));
    CHECK(intersection_ex(result.normal, result.tree).empty());
    CHECK(intersection_ex(result.normal, result.automatic).empty());
    CHECK(intersection_ex(result.tree, result.automatic).empty());
}

TEST_CASE("Small painted normal contacts are retained without expanding demand", "[SupportPaint]")
{
    const ExPolygons demand{ExPolygon(rectangle(0, 0, 10000, 10000))};
    const auto result = partition_painted_support_contacts(demand,
        {rectangle(-1000, -1000, 1000, 1000)}, {}, {});
    REQUIRE(result.normal.size() == 1);
    CHECK_THAT(contact_area(result.normal), Catch::Matchers::WithinAbs(1000000., 1.));
    CHECK(diff_ex(result.normal, demand).empty());
    CHECK_THAT(contact_area(result.normal) + contact_area(result.automatic),
               Catch::Matchers::WithinAbs(contact_area(demand), 1.));
}
