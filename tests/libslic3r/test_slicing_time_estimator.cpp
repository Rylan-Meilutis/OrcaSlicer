#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/SlicingTimeEstimator.hpp"

#include <limits>
#include <string>

using Catch::Matchers::WithinAbs;

namespace {
using Estimator = Slic3r::SlicingTimeEstimator;
constexpr Estimator::Workload cube{0, 12, 100, 20. * 20. * 100};

bool record(Estimator &estimator, const Estimator::Workload &work, double duration)
{
    estimator.start(work, 0.);
    estimator.remaining(5.,  0.01 * duration);
    estimator.remaining(15., 0.1 * duration);
    estimator.remaining(25., 0.3 * duration);
    estimator.remaining(39., 0.5 * duration);
    estimator.remaining(71., 0.6 * duration);
    estimator.remaining(80., 0.7 * duration);
    return estimator.finish(duration);
}
}

TEST_CASE("A first slice uses observed pace and accounts for upcoming support work", "[SlicingTimeEstimator]")
{
    const auto cold = [](Estimator::Workload work) {
        Estimator estimator;
        estimator.start(work, 2.);
        CHECK_FALSE(estimator.remaining(0., 2.));
        CHECK_FALSE(estimator.remaining(5., 2.1));
        return estimator.remaining(25., 10.);
    };
    const auto bare = cold(cube);
    auto supported = cube;
    supported.steps = Estimator::Support | Estimator::OrganicSupport;
    const auto organic = cold(supported);
    REQUIRE(bare);
    REQUIRE(organic);
    CHECK(*bare > 0.);
    CHECK(*organic > *bare);
}

TEST_CASE("Repeated G-code statuses count down the measured export and hide an overrun", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 120.));
    eta.start(cube, 1000.);
    REQUIRE(eta.remaining(0., 1000.));
    CHECK_THAT(*eta.remaining(0., 1000.), WithinAbs(120., 1e-6));
    eta.remaining(5., 1001.);
    const auto at_export = eta.remaining(80., 1084.);
    REQUIRE(at_export);
    CHECK_THAT(*at_export, WithinAbs(36., 1e-6));
    const auto repeated = eta.remaining(80., 1090.);
    REQUIRE(repeated);
    CHECK_THAT(*repeated, WithinAbs(30., 1e-6));
    const auto delayed = eta.remaining(69., 1100.);
    REQUIRE(delayed);
    CHECK_THAT(*delayed, WithinAbs(20., 1e-6));
    CHECK_FALSE(eta.remaining(80., 1125.));
    CHECK_FALSE(eta.remaining(100., 1130.));
    REQUIRE(eta.finish(1500.));
    CHECK_FALSE(eta.finish(1500.));
    eta.start(cube, 1600.);
    const auto revised = eta.remaining(0., 1600.);
    REQUIRE(revised);
    CHECK(*revised > 120.);
    CHECK(*revised <= 130.);
}

TEST_CASE("An expensive curved planner and thermal analysis retain their own time budgets", "[SlicingTimeEstimator]")
{
    Estimator eta;
    auto job = cube;
    job.steps = Estimator::NonPlanar | Estimator::Thermal;
    eta.start(job, 0.);
    eta.remaining(5., 1.);
    eta.remaining(9., 2.);
    eta.remaining(15., 72.);
    eta.remaining(80., 90.);
    eta.remaining(97., 95.);
    REQUIRE(eta.finish(120.));

    eta.start(job, 0.);
    eta.remaining(5., 1.);
    const auto after_curved = eta.remaining(15., 72.);
    REQUIRE(after_curved);
    CHECK_THAT(*after_curved, WithinAbs(48., 1e-6));
    const auto thermal = eta.remaining(97., 95.);
    REQUIRE(thermal);
    CHECK_THAT(*thermal, WithinAbs(25., 1e-6));
}

TEST_CASE("A slice only borrows time from the same combination of active and cached stages", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 90.));
    auto job = cube;
    job.steps = GENERATE(Estimator::Support, Estimator::TreeSupport, Estimator::OrganicSupport,
                         Estimator::Fins, Estimator::NonPlanar, Estimator::Ironing, Estimator::MultiMaterial,
                         Estimator::Thermal, Estimator::ArcOverhang, Estimator::Painted, Estimator::MixedCache,
                         Estimator::Contouring);
    eta.start(job, 0.);
    CHECK_FALSE(eta.remaining(0., 0.));
    REQUIRE(record(eta, job, 210.));
    eta.start(cube, 0.);
    const auto plain = eta.remaining(0., 0.);
    REQUIRE(plain);
    CHECK_THAT(*plain, WithinAbs(90., 1e-6));
}

TEST_CASE("Partial rebuilds can learn independently without retraining full slices", "[SlicingTimeEstimator]")
{
    Estimator eta;
    auto partial = cube;
    partial.steps = Estimator::CachedSlice | Estimator::CachedPerimeters | Estimator::CachedSupport;
    eta.start(partial, 0.);
    eta.remaining(25., 0.1);
    eta.remaining(39., 3.);
    eta.remaining(80., 4.);
    REQUIRE(eta.finish(6.));
    eta.start(cube, 0.);
    CHECK_FALSE(eta.remaining(0., 0.));
    eta.start(partial, 0.);
    const auto reslice = eta.remaining(0., 0.);
    REQUIRE(reslice);
    CHECK_THAT(*reslice, WithinAbs(6., 1e-6));
}

TEST_CASE("Mesh detail and physical size independently prevent a small cube bias", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 2.));
    auto detailed = cube;
    detailed.triangles = 500000.;
    eta.start(detailed, 0.);
    CHECK_FALSE(eta.remaining(0., 0.));
    auto wide = cube;
    wide.layer_area_mm2 = 150. * 150. * 100.;
    eta.start(wide, 0.);
    CHECK_FALSE(eta.remaining(0., 0.));
    auto tall = cube;
    tall.layers = 1200.;
    eta.start(tall, 0.);
    CHECK_FALSE(eta.remaining(0., 0.));
    REQUIRE(record(eta, detailed, 80.));
    detailed.layers *= 1.2;
    detailed.layer_area_mm2 *= 1.2;
    eta.start(detailed, 0.);
    const auto scaled = eta.remaining(0., 0.);
    REQUIRE(scaled);
    CHECK(*scaled > 80.);
    CHECK(*scaled < 100.);
}

TEST_CASE("A single slow outlier does not dominate comparable recent slices", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 100.));
    REQUIRE(record(eta, cube, 105.));
    REQUIRE(record(eta, cube, 1000.));
    eta.start(cube, 0.);
    const auto forecast = eta.remaining(0., 0.);
    REQUIRE(forecast);
    CHECK(*forecast >= 100.);
    CHECK(*forecast <= 106.);
    for (int i = 0; i < 5; ++i) REQUIRE(record(eta, cube, 55.));
    eta.start(cube, 0.);
    const auto recent = eta.remaining(0., 0.);
    REQUIRE(recent);
    CHECK_THAT(*recent, WithinAbs(55., 1e-6));
}

TEST_CASE("Failed, cancelled and reused jobs do not enter the local slicing history", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 90.));
    const std::string previous = eta.save();
    eta.start(cube, 0.);
    eta.remaining(5., 0.1);
    eta.remaining(80., 60.);
    eta.remaining(100., 62.);
    eta.cancel();
    CHECK_FALSE(eta.active());
    CHECK_FALSE(eta.finish(70.));
    eta.start(cube, 0., false);
    CHECK_FALSE(eta.remaining(80., 5.));
    CHECK_FALSE(eta.finish(10.));
    eta.start(cube, 0.);
    CHECK_FALSE(eta.remaining(80., 1.));
    CHECK_FALSE(eta.finish(5.));
    eta.start(cube, 0.);
    eta.remaining(5., 1.);
    eta.remaining(39., 30.);
    CHECK_FALSE(eta.finish(60.));
    CHECK(eta.save() == previous);
}

TEST_CASE("Invalid inputs and a reversed clock do not poison a slicing forecast", "[SlicingTimeEstimator]")
{
    Estimator eta;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    auto invalid = cube;
    invalid.layers = nan;
    eta.start(invalid, 0.);
    CHECK_FALSE(eta.active());
    eta.start(cube, nan);
    CHECK_FALSE(eta.active());
    eta.start(cube, 0.);
    eta.remaining(5., 1.);
    CHECK_FALSE(eta.remaining(nan, 3.));
    CHECK_FALSE(eta.remaining(120., 4.));
    CHECK_FALSE(eta.remaining(20., 0.));
    CHECK_FALSE(eta.remaining(40., nan));
    REQUIRE(eta.remaining(25., 5.));
    eta.remaining(80., 20.);
    CHECK_FALSE(eta.finish(19.));
    CHECK_FALSE(eta.active());
}

TEST_CASE("Persisted slicing history is bounded and keeps stage timings across restarts", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 3.));
    auto job = cube;
    job.steps = Estimator::Support | Estimator::TreeSupport | Estimator::Painted | Estimator::MixedCache;
    for (int i = 0; i < 100; ++i) REQUIRE(record(eta, job, 100.));
    const std::string saved = eta.save();
    CHECK(saved.size() < 16384);
    CHECK(saved.find('\n') == std::string::npos);
    Estimator loaded;
    REQUIRE(loaded.load(saved));
    loaded.start(cube, 0.);
    CHECK_FALSE(loaded.remaining(0., 0.));
    loaded.start(job, 0.);
    loaded.remaining(5., 1.);
    const auto export_time = loaded.remaining(80., 70.);
    REQUIRE(export_time);
    CHECK_THAT(*export_time, WithinAbs(30., 1e-4));
}

TEST_CASE("A long wait on the last infill region is not spread over earlier regions", "[SlicingTimeEstimator]")
{
    Estimator eta;
    auto job = cube;
    job.steps = Estimator::ArcOverhang;
    eta.start(job, 0.);
    eta.remaining(5., 1.);
    eta.remaining(25., 10.);
    eta.remaining(38., 12.);
    eta.remaining(39., 42.);
    eta.remaining(80., 45.);
    REQUIRE(eta.finish(50.));
    Estimator next;
    REQUIRE(next.load(eta.save()));
    next.start(job, 0.);
    next.remaining(5., 1.);
    const auto infill = next.remaining(38., 12.);
    REQUIRE(infill);
    CHECK_THAT(*infill, WithinAbs(38., 1e-4));
    REQUIRE(eta.load("v1 1 0 12 100 40000 1 1 1 1 1 3 1 1 1 1 1 1"));
    eta.start(cube, 0.);
    const auto restored = eta.remaining(0., 0.);
    REQUIRE(restored);
    CHECK_THAT(*restored, WithinAbs(12., 1e-4));
}

TEST_CASE("A malformed or incompatible local history leaves the current data intact", "[SlicingTimeEstimator]")
{
    Estimator eta;
    REQUIRE(record(eta, cube, 60.));
    const auto saved = eta.save();
    CHECK_FALSE(eta.load("v3 0"));
    CHECK_FALSE(eta.load("v1 9999999"));
    CHECK_FALSE(eta.load(saved.substr(0, saved.size() / 2)));
    CHECK_FALSE(eta.load(saved + " 1"));
    CHECK_FALSE(eta.load(std::string(20000, 'x')));
    CHECK_FALSE(eta.load("v1 1 0 12 100 40000 1 1 1 1 -1 3 1 1 1 1 1 1"));
    CHECK_FALSE(eta.load("v1 1 0 12 100 40000 1 1 1 1 1 3 1 1 1 1 1 1e100"));
    CHECK(eta.save() == saved);
}
