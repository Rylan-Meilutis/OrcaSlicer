#pragma once

#include <cstddef>
#include <optional>
#include <set>
#include <string_view>

namespace Slic3r {
class PrintConfig;

// A bounded, nonprinting trip to a service station is distinct from an
// arbitrary park macro. This is only a preliminary filter for the slicer.
bool nonplanar_bounded_service_requested(const PrintConfig &config);

// Extract the tools covered by the startup calibration, not the tools
// potentially mentioned in a conditional machine-start template.
std::set<unsigned> nonplanar_calibrated_tools(std::string_view startup);
bool nonplanar_service_calibration_changed(std::string_view script);

struct NonplanarService {
    double park_lift;
    // Replace the script's final nominal Z restore with a checked return.
    size_t restore_offset;
    size_t restore_length;
};

// Recognize the entire expanded change, including filament scripts. Only
// the stock G27/T/G12 sequence with all purge motion in the bin qualifies.
std::optional<NonplanarService> nonplanar_bounded_service(std::string_view script, unsigned next_tool);
} // namespace Slic3r
