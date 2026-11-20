#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <Eigen/Geometry>
#include <string>
#include <vector>

#include "libslic3r/CutPlaneSegmentation.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleMesh.hpp"

using namespace Slic3r;

TEST_CASE("Disabled cut planes leave the original slicing partition unchanged", "[CutPlaneSegmentation]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_cube(20., 20., 20.));
    CutPlane plane;
    plane.point.z() = 10.;
    object->cut_planes.planes.push_back(plane);
    CHECK(derive_cut_segments(*object).empty());
    object->cut_planes.enabled = true;
    object->cut_planes.planes.front().enabled = false;
    CHECK_FALSE(object->cut_planes.active());
    CHECK(derive_cut_segments(*object).empty());
}

TEST_CASE("A horizontal cut partitions a solid without losing material", "[CutPlaneSegmentation]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_cube(20., 20., 20.));
    CutPlane plane;
    plane.point.z() = 10.;
    object->cut_planes.enabled = true;
    object->cut_planes.planes.push_back(plane);
    std::vector<indexed_triangle_set> meshes;
    const auto segments = derive_cut_segments(*object, Transform3d::Identity(), 0.2, nullptr, &meshes);
    REQUIRE(segments.size() == 2);
    REQUIRE(meshes.size() == 2);
    CHECK(segments.front().is_root());
    CHECK_FALSE(segments.back().is_root());
    CHECK_THAT(its_volume(meshes[0]) + its_volume(meshes[1]), Catch::Matchers::WithinAbs(8000., 0.1));
    CHECK_THAT(segments[0].build_z_max, Catch::Matchers::WithinAbs(10., 1e-4));
    CHECK_THAT(segments[1].build_z_min, Catch::Matchers::WithinAbs(10., 1e-4));
}

TEST_CASE("A cut thinner than a printable layer fails without losing its failure status", "[CutPlaneSegmentation]")
{
    Model model;
    ModelObject *object = model.add_object();
    object->add_volume(make_cube(10., 10., 10.));
    CutPlane plane;
    plane.point.z() = 9.95;
    object->cut_planes.enabled = true;
    object->cut_planes.planes.push_back(plane);
    CutSegmentationStatus status = CutSegmentationStatus::Ok;
    CHECK(derive_cut_segments(*object, Transform3d::Identity(), 0.2, &status).empty());
    CHECK(status == CutSegmentationStatus::SegmentTooThin);
}

TEST_CASE("Virtual segment frames preserve machine coordinates without rotary axes", "[CutPlaneSegmentation]")
{
    CutSegmentDescriptor segment;
    segment.parent = 0;
    segment.build_normal = Vec3d(0.2, 0.1, 1.).normalized();
    segment.build_z_min = 8.;
    Transform3d placement = Transform3d::Identity();
    placement.translate(Vec3d(40., 30., 2.));
    placement.rotate(Eigen::AngleAxisd(0.4, Vec3d::UnitZ()));
    placement.scale(Vec3d(1.1, 0.9, 1.2));
    const auto frame = make_cut_segment_frame(segment, placement);
    REQUIRE(frame.has_value());
    const Vec3d slice_normal = (frame->object_to_slice.linear().inverse().transpose() * segment.build_normal).normalized();
    CHECK_THAT((slice_normal - Vec3d::UnitZ()).norm(), Catch::Matchers::WithinAbs(0., 1e-10));
    for (const Vec3d point : {Vec3d(0., 0., 0.), Vec3d(10., 20., 30.)})
        CHECK_THAT((frame->slice_to_machine * (frame->object_to_slice * point) - placement * point).norm(),
                   Catch::Matchers::WithinAbs(0., 1e-10));
    segment.build_normal = -Vec3d::UnitZ();
    CHECK_FALSE(make_cut_segment_frame(segment, placement).has_value());
    segment.build_normal = Vec3d::UnitZ();
    placement.linear().col(0).setZero();
    CHECK_FALSE(make_cut_segment_frame(segment, placement).has_value());
}

TEST_CASE("A sunk root frame does not lift material from beneath the bed", "[CutPlaneSegmentation]")
{
    CutSegmentDescriptor segment;
    segment.build_z_min = -2.;
    const auto frame = make_cut_segment_frame(segment, Transform3d::Identity());
    REQUIRE(frame);
    CHECK_THAT((frame->object_to_slice * Vec3d(1., 1., -1.)).z(), Catch::Matchers::WithinAbs(-1., 1e-10));
}

TEST_CASE("Cut plane project metadata round trips and rejects malformed replacements", "[CutPlaneSegmentation]")
{
    CutPlaneStack source;
    source.enabled = true;
    source.user_ordered = true;
    CutPlane plane;
    plane.point = Vec3d(1., 2., 3.);
    plane.normal = Vec3d(0.2, 0., 1.).normalized();
    plane.build_normal = Vec3d(0.1, 0., 1.).normalized();
    plane.has_build_normal = true;
    plane.enabled = false;
    source.planes.push_back(plane);
    CutPlaneStack decoded;
    REQUIRE(deserialize_cut_planes(serialize_cut_planes(source), decoded));
    CHECK(decoded == source);
    CHECK_FALSE(deserialize_cut_planes("{\"version\":2,\"planes\":[]}", decoded));
    CHECK(decoded == source);
    CHECK_FALSE(deserialize_cut_planes("{\"version\":1.1,\"enabled\":true,\"planes\":[]}", decoded));
    CHECK_FALSE(deserialize_cut_planes("{\"version\":4294967297,\"enabled\":true,\"planes\":[]}", decoded));
    CHECK_FALSE(deserialize_cut_planes("{\"version\":1,\"enabled\":true,\"planes\":[{\"point\":[0,0,0,1],\"normal\":[0,0,1]}]}", decoded));
    CHECK(decoded == source);
    CHECK_FALSE(deserialize_cut_planes("{\"version\":1,\"enabled\":true,\"planes\":[{\"point\":[0,0,0],\"normal\":[0,0,0]}]}", decoded));
    CHECK(decoded == source);
}
