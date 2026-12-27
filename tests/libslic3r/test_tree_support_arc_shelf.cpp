#include <catch2/catch_test_macros.hpp>
#include <cstddef>

#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/Polygon.hpp"
#include "libslic3r/Support/TreeSupportArcShelf.hpp"
#include "libslic3r/libslic3r.h"

using namespace Slic3r;

namespace {
ExPolygon shelf_rectangle(double x0, double y0, double x1, double y1)
{
    return ExPolygon(Points{Point::new_scale(x0, y0), Point::new_scale(x1, y0),
                            Point::new_scale(x1, y1), Point::new_scale(x0, y1)});
}
}

TEST_CASE("Arc shelf geometry reaches a separate landing from a grounded support", "[TreeSupportArcShelf]")
{
    const ExPolygon landing = shelf_rectangle(4., 0., 5., 2.);
    const ExPolygons grounded{shelf_rectangle(0., 0., 2., 2.)};
    const auto shelf = plan_tree_support_arc_shelf(landing, grounded, {}, 4., 0.4);
    REQUIRE(shelf);
    CHECK(diff_ex(ExPolygons{landing}, ExPolygons{shelf->footprint}).empty());
    CHECK(diff_ex(shelf->anchors, grounded).empty());
    CHECK_FALSE(intersection_ex(ExPolygons{shelf->footprint},
                               ExPolygons{shelf_rectangle(2.5, 0.5, 3., 1.5)}).empty());
    CHECK(diff_ex(ExPolygons{shelf->footprint}, offset_ex(grounded, scale_(4.))).empty());
}

TEST_CASE("Arc shelves reject intervening and landing model obstacles", "[TreeSupportArcShelf]")
{
    const ExPolygon landing = shelf_rectangle(4., 0., 5., 2.);
    const ExPolygons grounded{shelf_rectangle(0., 0., 2., 2.)};
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, grounded,
        {shelf_rectangle(2.8, -1., 3.2, 3.)}, 4., 0.4));
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, grounded,
        {shelf_rectangle(4.8, 1., 6., 3.)}, 4., 0.4));
}

TEST_CASE("Arc shelves require a printable grounded runway and bounded reach", "[TreeSupportArcShelf]")
{
    const ExPolygon landing = shelf_rectangle(4., 0., 5., 2.);
    const ExPolygons grounded{shelf_rectangle(0., 0., 2., 2.)};
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, {}, {}, 4., 0.4));
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, grounded, {}, 2., 0.4));
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, grounded, {}, 0., 0.4));
    CHECK_FALSE(plan_tree_support_arc_shelf(landing,
        {shelf_rectangle(1.9, 0., 2., 2.)}, {}, 4., 0.4));
    CHECK_FALSE(plan_tree_support_arc_shelf(landing, grounded, {}, 4., 0.));
}

TEST_CASE("Arc shelves do not replace already supported landings", "[TreeSupportArcShelf]")
{
    CHECK_FALSE(plan_tree_support_arc_shelf(shelf_rectangle(0.5, 0.5, 1.5, 1.5),
        {shelf_rectangle(0., 0., 2., 2.)}, {}, 4., 0.4));
}

TEST_CASE("Arc shelf paths start on grounded support and reach the landing", "[TreeSupportArcShelf]")
{
    const ExPolygon landing = shelf_rectangle(3., 0., 4., 2.);
    const ExPolygons grounded{shelf_rectangle(0., 0., 2., 2.)};
    const auto shelf = plan_tree_support_arc_shelf(landing, grounded, {}, 3., 0.45);
    REQUIRE(shelf);
    const Flow flow(0.45, 0.2, 0.4);
    const Polylines paths = generate_tree_support_arc_shelf_paths(*shelf, landing, flow, 0.025);
    REQUIRE_FALSE(paths.empty());
    CHECK_FALSE(intersection_pl(Polylines{paths.front()}, grounded).empty());
    const ExPolygons covered = union_ex(offset(paths, float(scale_(0.5 * flow.width()))));
    CHECK(opening_ex(diff_ex(ExPolygons{landing}, covered), float(scale_(0.25 * flow.width()))).empty());
}

TEST_CASE("Hollow tree beads grow shelves with continuous lateral course support", "[TreeSupportArcShelf]")
{
    const Flow flow(0.4, 0.2, 0.4);
    const Polylines foundation = to_polylines(shelf_rectangle(0., -1., 2., 3.));
    const ExPolygons grounded = union_ex(offset(foundation, float(scale_(0.2))));
    const ExPolygon landing = shelf_rectangle(3., 0., 4., 2.);
    const auto shelf = plan_tree_support_arc_shelf(landing, grounded, {}, 4., flow.width());
    REQUIRE(shelf);
    const Polylines paths = generate_tree_support_arc_shelf_paths(*shelf, landing, flow, 0.025, nullptr, foundation);
    REQUIRE_FALSE(paths.empty());
    Polylines earlier = foundation;
    for (const Polyline &path : paths) {
        CHECK(diff_pl(Polylines{path}, union_ex(offset(earlier, float(scale_(0.65 * flow.width()))))).empty());
        CHECK(diff_ex(union_ex(offset(Polylines{path}, float(scale_(0.5 * flow.width())),
                                     jtRound, scale_(0.005), etOpenRound)),
                      ExPolygons{shelf->footprint}).empty());
        earlier.push_back(path);
    }
    CHECK(opening_ex(diff_ex(ExPolygons{landing}, union_ex(offset(earlier, float(scale_(0.5 * flow.width()))))),
                     float(scale_(0.25 * flow.width()))).empty());
}

TEST_CASE("Arc shelves try a printable anchor when the smallest proposal has no runway", "[TreeSupportArcShelf]")
{
    const Flow flow(0.4, 0.2, 0.4);
    const ExPolygon landing = shelf_rectangle(3., 0., 4., 2.);
    const Polylines foundation = to_polylines(shelf_rectangle(0., -1., 2., 3.));
    ExPolygons grounded = union_ex(offset(foundation, float(scale_(0.2))));
    grounded.push_back(shelf_rectangle(2.5, 0.8, 2.71, 1.01));
    const auto candidates = plan_tree_support_arc_shelf_candidates(landing, grounded, {}, 4., flow.width());
    REQUIRE(candidates.size() > 1);
    CHECK(generate_tree_support_arc_shelf_paths(candidates.front(), landing, flow, 0.025,
                                               nullptr, foundation).empty());
    bool printable = false;
    double previous_area = 0.;
    for (const auto &candidate : candidates) {
        CHECK(candidate.footprint.area() >= previous_area);
        previous_area = candidate.footprint.area();
        const auto paths = generate_tree_support_arc_shelf_paths(candidate, landing, flow, 0.025,
                                                                nullptr, foundation);
        printable |= !paths.empty();
    }
    CHECK(printable);
}

TEST_CASE("Arc shelf alternative storage stays bounded on fragmented support", "[TreeSupportArcShelf]")
{
    ExPolygons grounded;
    for (int i = 0; i < 40; ++i)
        grounded.push_back(shelf_rectangle(0., -10. + 0.5 * i, 0.3, -9.7 + 0.5 * i));
    const auto candidates = plan_tree_support_arc_shelf_candidates(
        shelf_rectangle(3., 0., 4., 2.), grounded, {}, 20., 0.4);
    CHECK(candidates.size() == 32);
    for (size_t i = 1; i < candidates.size(); ++i)
        CHECK(candidates[i - 1].footprint.area() <= candidates[i].footprint.area());
}

TEST_CASE("Arc shelf metadata survives path copies and clipping without changing support role", "[TreeSupportArcShelf]")
{
    ExtrusionPath path(erSupportMaterial, 0.08, 0.4f, 0.2f);
    path.polyline = Polyline3(Polyline{Points{Point::new_scale(0., 0.), Point::new_scale(5., 0.)}});
    path.support_arc_shelf = true;
    path.set_reverse();
    ExtrusionPath copy = path;
    CHECK(copy.support_arc_shelf);
    CHECK(copy.role() == erSupportMaterial);
    CHECK_FALSE(copy.can_reverse());
    ExtrusionPath assigned;
    assigned = path;
    CHECK(assigned.support_arc_shelf);
    ExtrusionEntityCollection clipped;
    path.intersect_expolygons({shelf_rectangle(1., -1., 4., 1.)}, &clipped);
    REQUIRE_FALSE(clipped.empty());
    for (const auto *entity : clipped.entities) {
        const auto *part = dynamic_cast<const ExtrusionPath *>(entity);
        REQUIRE(part);
        CHECK(part->support_arc_shelf);
        CHECK(part->role() == erSupportMaterial);
        CHECK_FALSE(part->can_reverse());
    }
}
