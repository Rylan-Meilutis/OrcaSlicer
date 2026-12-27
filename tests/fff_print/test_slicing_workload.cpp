#include <catch2/catch_test_macros.hpp>

#include "test_helpers.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/Print.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/SlicingTimeEstimator.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include <vector>

using namespace Slic3r;

TEST_CASE("Slicing ETA captures the applied geometry, enabled work and cache", "[SlicingTimeEstimator]")
{
    using ETA = SlicingTimeEstimator;
    auto cfg = DynamicPrintConfig::full_print_config();
    cfg.set_deserialize_strict({{"layer_height", "0.2"}, {"enable_support", "0"}, {"nonplanar_layers", "0"}});
    Model model;
    Print print;
    Test::init_print({make_cube(20., 10., 4.)}, print, model, cfg);
    const auto plain = slicing_workload(print);
    CHECK(plain.triangles == 12);
    CHECK(plain.layers == 20);
    CHECK(plain.layer_area_mm2 == 4000);
    CHECK_FALSE(plain.steps & (ETA::NonPlanar | ETA::Support | ETA::TreeSupport | ETA::CachedSlice));

    SECTION("A reslice is not a fresh mesh job") {
        print.process();
        CHECK(slicing_workload(print).steps & ETA::CachedSlice);
    }
    SECTION("Tree supports and a curved top count separately") {
        cfg.set_deserialize_strict({{"enable_support", "1"}, {"support_type", "tree(auto)"}, {"nonplanar_layers", "1"}});
        print.apply(model, cfg);
        const auto curved = slicing_workload(print);
        CHECK(curved.steps & ETA::Support);
        CHECK(curved.steps & ETA::TreeSupport);
        CHECK(curved.steps & ETA::NonPlanar);
        CHECK(curved.steps & ETA::Contouring);
    }
    SECTION("Identical copies share mesh work, not G-code export") {
        Print copies;
        Model plate;
        Test::init_print(std::vector<TriangleMesh>{make_cube(20., 10., 4.)}, copies, plate, cfg, nullptr, false, 3);
        const auto repeated = slicing_workload(copies);
        CHECK(repeated.objects == 1);
        CHECK(repeated.instances == 3);
        CHECK(repeated.triangles == plain.triangles);
        CHECK(repeated.layer_area_mm2 == plain.layer_area_mm2);
    }
}
