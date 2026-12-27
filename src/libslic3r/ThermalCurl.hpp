#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

namespace Slic3r {
class DynamicPrintConfig;
struct GCodeProcessorResult;
enum class WarpSurface;

namespace ThermalCurl {

// Published temperature recommendations are not fracture/adhesion data.
struct SurfaceGuide {
    enum class Advice { None, Range, FirstAndLater, StandardABS, StandardABSOrASA, Unverified };
    Advice advice = Advice::None;
    int a_c = 0, b_c = 0;
    double film_mm = 0.;
};
SurfaceGuide surface_guide(WarpSurface surface, bool asa);

// Screen the contraction of supported reference resins on a fully restrained bed.
// This is distinct from the 3-D elastic solve: no peel law, no prediction of
// delamination, and no extrapolation of ABS properties to other polymers.
struct Limits {
    double pitch_mm = 3.;
    double band_mm = 1.;
    std::size_t max_cells = 50000;
    std::size_t max_bands = 350000;
    std::size_t max_moves = 4000000;
    std::size_t max_band_steps = 50000000;
    std::size_t max_segments = 30000000;
    std::size_t max_fan_checks = 50000000;
    std::size_t max_contact_checks = 50000000;
};

struct FootprintCell {
    float peak_mpa = -1.f;
    float peak_pull_n = -1.f;
};

struct Observation {
    unsigned layer = 0;
    std::size_t first_move = 0;
    bool has_bed_load = false;
    double   height_mm = 0.;
    double   time_s = 0.;
    double   peak_mpa = 0.;
    double   peak_pull_n = 0.;
    double   x_mm = 0., y_mm = 0.;
    // Same-cell comparison on measured contacts only. Full restraint is
    // hypothetical; the stored energy is NOT released peel energy.
    struct BondComparison {
        double stored_j_m2 = 0., measured_j_m2 = 0.;
        double x_mm = 0., y_mm = 0.;
    };
    std::optional<BondComparison> bed_bond;
    double   bed_c = 0., chamber_c = 0.;
    std::vector<FootprintCell> footprint;
};

struct Result {
    enum class State { Ready, NoMaterial, MissingInput, BudgetExceeded };
    State state = State::NoMaterial;
    // Indices are processor move indices, not G-code lines. A negative value
    // means no sample, including a load with no resolved path down to the bed.
    std::vector<float> stress_mpa;
    std::vector<float> pull_n;
    std::vector<float> cooldown_pull_n;
    // Section estimates follow the actual occupied height intervals, including
    // shells above cavities. Never project a bed reaction through an air gap.
    std::vector<float> peak_stress_mpa;
    std::vector<float> printing_curl_per_m;
    std::vector<float> cooling_curl_per_m;
    std::vector<float> support_curl_per_m;
    struct Peak {
        double value = -1., x_mm = 0., y_mm = 0., z_mm = 0.;
        unsigned layer = 0;
        // Maximum through the occupied bands at each map pixel.
        std::vector<float> footprint;
    };
    Peak peak_stress, printing_curl, cooling_curl, support_curl;
    // Weight by the touching footprint, not G-code segmentation.
    double support_p90_per_m = -1.;
    std::size_t sampled_paths = 0, eligible_paths = 0;
    std::size_t source_moves = 0;
    std::vector<Observation> layers;
    const Observation *layer_at_move(std::size_t index) const;
    Observation peak, cooldown;
    // Same deposited part and bed curve, with a slower loss of chamber heat.
    std::optional<Observation> slower_cooldown;
    double slower_half_time_minutes = 0.;
    double pitch_mm = 0.;
    double deposited_mm3 = 0.;
    // The map collects maxima (never sums) when several solver cells share
    // a pixel. XY is the lower left of the first cell in printer space.
    double map_x_mm = 0., map_y_mm = 0., map_pitch_mm = 0.;
    int map_cols = 0, map_rows = 0;
    double cooldown_minutes = 0.;
    double cooldown_final_air_c = 0.;
    double cooldown_final_bed_c = 0.;
    bool partial = false;
    bool estimated_chamber = false;
    bool estimated_timing = false;
    bool used_circulation = false;
    bool used_part_fan = false;
    bool unknown_dock_duty = false;
    double timed_dock_s = 0.;
};

// Cancellation propagates. Budget failures never publish a partial solution.
Result analyze(const GCodeProcessorResult &gcode, const DynamicPrintConfig &config,
               const Limits &limits = {}, const std::function<void()> &checkpoint = {});

// A preview request must outlive a plate change without retaining the live
// processor or copying its geometry provenance, G-code lines or tool maps.
// A preview job owns the completion notification (including cancellation).
// The solver only reports intermediate fractions of work, in percent.
using Progress = std::function<void(int)>;
using PreviewTask = std::function<Result(const std::function<void()> &, const Progress &)>;
// Compare a different thermal boundary on the exact same deposition schedule.
// A trial only keeps layer summaries, not another copy of the preview fields.
struct CoolingTrial {
    std::optional<double> chamber_c;
    bool ignore_part_fan = false;
    bool ignore_enclosure_fans = false;
    bool hold_chamber_after_print = false;
    // Boundary conditions only; the deposition schedule stays identical.
    std::optional<double> bed_half_minutes;
    std::optional<double> chamber_half_minutes;
    // Stretch both original boundary curves and the observation window
    // together, so a shorter trial cannot win just by ending warmer.
    std::optional<double> matched_cooldown_minutes;
};
PreviewTask prepare_preview(const GCodeProcessorResult &gcode, const DynamicPrintConfig &config,
                            const Limits &limits = {}, const std::optional<CoolingTrial> &trial = {});

} // namespace ThermalCurl
} // namespace Slic3r
