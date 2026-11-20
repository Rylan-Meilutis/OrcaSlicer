#include <catch2/catch_test_macros.hpp>
#include "slic3r/GUI/WarpWarningState.hpp"

using Slic3r::GUI::WarpWarningState;

TEST_CASE("Warp risk is announced once per plate slice and risk", "[WarpWarnings][Regression]")
{
    WarpWarningState state;
    const WarpWarningState::Key risk{10, true, "Bow risk"};
    REQUIRE(state.update(1, {risk}));
    REQUIRE(state.announce(1, risk));
    // Re-entering Preview neither closes nor resurrects a dismissed warning.
    CHECK_FALSE(state.update(1, {risk}));
    CHECK_FALSE(state.announce(1, risk));
    REQUIRE(state.update(2, {risk}));
    CHECK(state.announce(2, risk));
    REQUIRE(state.update(1, {risk}));
    CHECK_FALSE(state.announce(1, risk));
    const WarpWarningState::Key changed{10, true, "Higher bow risk"};
    CHECK(state.update(1, {changed}));
    CHECK(state.announce(1, changed));
    state.new_slice(1);
    CHECK(state.update(1, {risk}));
    CHECK(state.announce(1, risk));
    CHECK_FALSE(state.announce(2, risk));
    state.clear();
    CHECK(state.update(1, {risk}));
    CHECK(state.announce(1, risk));
}
