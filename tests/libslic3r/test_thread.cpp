#include "libslic3r/Thread.hpp"

#include <catch2/catch_test_macros.hpp>
#include <chrono>
#include <clocale>
#include <future>
#include <memory>
#include <string>
#include <thread>
#include <tbb/global_control.h>
#include <tbb/task_arena.h>

TEST_CASE("Worker initialization supports a serial limit followed by parallel work", "[Thread]")
{
    const auto caller_name = Slic3r::get_current_thread_name();
    const std::string caller_decimal = std::localeconv()->decimal_point;
    tbb::task_arena arena(2);
    {
        tbb::global_control serial(tbb::global_control::max_allowed_parallelism, 1);
        // This used to wait forever for the arena's unrestricted worker count.
        arena.execute([] { Slic3r::name_tbb_thread_pool_threads_set_locale(); });
        CHECK(Slic3r::get_current_thread_name() == caller_name);
        CHECK(std::string(std::localeconv()->decimal_point) == caller_decimal);
    }

    tbb::global_control parallel(tbb::global_control::max_allowed_parallelism, 2);
    const auto result = std::make_shared<std::promise<bool>>();
    auto future = result->get_future();
    const auto caller = std::this_thread::get_id();
    arena.enqueue([result, caller] {
        const auto name = Slic3r::get_current_thread_name();
        const bool named = !name || name->find("slic3r_tbb_") == 0;
        result->set_value(std::this_thread::get_id() != caller && named &&
                          std::string(std::localeconv()->decimal_point) == ".");
    });
    REQUIRE(future.wait_for(std::chrono::seconds(10)) == std::future_status::ready);
    CHECK(future.get());
    CHECK(Slic3r::get_current_thread_name() == caller_name);
    CHECK(std::string(std::localeconv()->decimal_point) == caller_decimal);
}

TEST_CASE("Worker initialization follows the caller into another arena", "[Thread]")
{
    tbb::global_control serial(tbb::global_control::max_allowed_parallelism, 1);
    tbb::task_arena first(1), second(1);
    first.execute([] { Slic3r::name_tbb_thread_pool_threads_set_locale(); });
    second.execute([] { Slic3r::name_tbb_thread_pool_threads_set_locale(); });
    // Both calls must return even when neither arena can spawn a worker.
    CHECK(tbb::global_control::active_value(tbb::global_control::max_allowed_parallelism) == 1);
}
