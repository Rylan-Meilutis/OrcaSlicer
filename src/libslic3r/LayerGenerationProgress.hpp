#pragma once

#include <atomic>
#include <chrono>
#include <cstddef>
#include <mutex>
#include <string>

namespace Slic3r {

class PrintObject;

// One invocation of the object pipeline owns this state, including on
// cancellation or a retry. Totals are fixed after slicing, before workers run.
struct LayerGenerationProgress {
    struct Stage {
        size_t total = 0;
        std::atomic<size_t> completed{0};
        std::atomic<bool> reported{false};
    };
    Stage walls, regions, infill;
    std::mutex mutex;
    std::chrono::steady_clock::time_point next_report{};
    const PrintObject *arc_object = nullptr;
    size_t arc_layer = 0;
    std::chrono::steady_clock::time_point prefer_arc_until{};
    int last_percent = -1;
    std::string last_message;
};

} // namespace Slic3r
