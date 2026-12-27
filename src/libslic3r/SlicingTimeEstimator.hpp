#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <locale>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace Slic3r {

class Print;

// One consumer supplies monotonic seconds and the unmodified FFF status percent.
// No model identifiers, filenames, wall-clock timestamps or settings are stored.
class SlicingTimeEstimator {
public:
    enum Step : std::uint32_t {
        Support = 1, TreeSupport = 2, OrganicSupport = 4, Fins = 8, NonPlanar = 16,
        Ironing = 32, MultiMaterial = 64, Thermal = 128, ArcOverhang = 256,
        CachedSlice = 1u << 9, CachedPerimeters = 1u << 10, CachedInfill = 1u << 11,
        CachedSupport = 1u << 12, MixedCache = 1u << 13, Painted = 1u << 14,
        Contouring = 1u << 15
    };
    struct Workload {
        std::uint32_t steps = 0;
        // Sum over independently sliced objects, not the copies sharing their paths.
        double triangles = 0;
        double layers = 0;
        double layer_area_mm2 = 0; // Sum of XY bounds area times estimated layer count.
        double objects = 1;
        double instances = 1;
    };

    void start(const Workload &work, double now_seconds, bool fresh_slice = true)
    {
        cancel();
        if (!fresh_slice || !valid(work) || !std::isfinite(now_seconds)) return;
        m_run.emplace();
        Run &run = *m_run;
        run.sample.work = work;
        run.start = run.advanced = run.now = now_seconds;
        run.weights = weights(work);
        run.learned = predict(work, run.profile);
        if (!run.learned)
            run.profile = run.weights;
        else
            run.eta = total(run.profile);
    }

    bool active() const { return m_run.has_value(); }
    void cancel() { m_run.reset(); }

    // Polling at the same percent counts down from the last advance. A stale
    // parallel worker's lower percentage cannot train a phase a second time.
    std::optional<double> remaining(double percent, double now_seconds)
    {
        if (!m_run || !std::isfinite(now_seconds) || !std::isfinite(percent) ||
            percent < 0 || percent > 100 || now_seconds < m_run->now)
            return std::nullopt;
        Run &run = *m_run;
        run.now = now_seconds;
        if (percent > run.percent) {
            // A full slice reports preparation at 5..14 before the walls.
            // A later first stage is a partial rebuild or a reused export.
            if (percent >= 15 && run.percent < 5 && !(run.sample.work.steps & (CachedSlice | MixedCache))) {
                cancel();
                return std::nullopt;
            }
            const double dt = now_seconds - run.advanced;
            const bool has_progress = run.percent >= 5.;
            advance(run, percent, now_seconds);
            const double elapsed = now_seconds - run.start;
            const double done = completed(run.profile, percent);
            const double left = total(run.profile) - done;
            if (left <= 0.) {
                run.eta = 0.;
            } else if (run.learned) {
                // Early setup times say little about expensive later features.
                // Gradually adapt to today's pace without amplifying a single pause.
                const double blend = 0.6 * done / total(run.profile);
                const double pace = done > 0. ? std::clamp(elapsed / done, 0.25, 4.) : 1.;
                run.eta = left * (1. + blend * (pace - 1.));
            } else if (has_progress && percent >= 9 && elapsed >= 0.5 && done > 0.) {
                const double target = elapsed * left / done;
                run.eta = run.eta > dt ? 0.4 * (run.eta - dt) + 0.6 * target : target;
            }
        }
        const double seconds = run.eta - (now_seconds - run.advanced);
        if (run.percent >= 100 || !(seconds > 0.) || seconds > max_seconds)
            return std::nullopt;
        return std::max(1., seconds);
    }

    // Only the caller knows whether the job succeeded. A final 100% status
    // alone is not a commit, and a delayed UI acknowledgement is not work.
    bool finish(double now_seconds)
    {
        if (!m_run) return false;
        Run run = *m_run;
        cancel();
        if (!std::isfinite(now_seconds) || now_seconds < run.now || run.percent < 80) return false;
        if (run.percent < 100) advance(run, 100, now_seconds);
        if (!valid(run.sample)) return false;
        if (m_history.size() == max_samples) m_history.erase(m_history.begin());
        m_history.push_back(run.sample);
        return true;
    }

    std::string save() const;
    bool load(const std::string &data);

private:
    // Mesh setup, curved planning, walls, infill, contouring, supports, tool
    // ordering / simplification, export (often held at 80%), thermal analysis.
    static constexpr std::array<double, 11> stages{0, 5, 9, 15, 25, 40, 50, 71, 80, 97, 100};
    // A curved planner retry can sit at 14% and the last few infill
    // courses at 38% for most of their stage. Learn those waits separately.
    static constexpr std::array<double, 17> milestones{0, 5, 9, 14, 15, 25, 35, 38, 39, 40, 44, 49, 50, 71, 80, 97, 100};
    using Stages = std::array<double, stages.size() - 1>;
    using Phases = std::array<double, milestones.size() - 1>;
    static Phases expand(const Stages &coarse)
    {
        Phases result{};
        std::size_t stage = 0;
        for (std::size_t i = 0; i < result.size(); ++i) {
            if (milestones[i] == stages[stage + 1]) ++stage;
            result[i] = coarse[stage] * (milestones[i + 1] - milestones[i]) / (stages[stage + 1] - stages[stage]);
        }
        return result;
    }
    struct Sample {
        Workload work;
        Phases seconds{};
    };
    struct Run {
        Sample sample;
        Phases weights{}, profile{};
        double start = 0., advanced = 0., now = 0., percent = 0., eta = 0.;
        bool learned = false;
    };
    static constexpr std::size_t max_samples = 48;
    static constexpr double max_seconds = 24. * 60. * 60.;
    std::vector<Sample> m_history;
    std::optional<Run> m_run;

    static double total(const Phases &values)
    {
        return std::accumulate(values.begin(), values.end(), 0.);
    }

    static bool valid(const Workload &w)
    {
        return w.triangles > 0 && w.triangles <= 1e11 && w.layers > 0 && w.layers <= 1e9 &&
               w.layer_area_mm2 > 0 && w.layer_area_mm2 <= 1e18 &&
               w.objects >= 1 && w.instances >= w.objects && w.instances <= 1e7;
    }

    static bool valid(const Sample &sample)
    {
        const double seconds = total(sample.seconds);
        return valid(sample.work) && seconds >= 0.05 && seconds <= max_seconds &&
            std::all_of(sample.seconds.begin(), sample.seconds.end(), [](double t) { return t >= 0.; });
    }

    static double fraction(std::size_t i, double percent)
    {
        return std::clamp((percent - milestones[i]) / (milestones[i + 1] - milestones[i]), 0., 1.);
    }

    static double completed(const Phases &profile, double percent)
    {
        double sum = 0.;
        for (std::size_t i = 0; i < profile.size(); ++i)
            sum += profile[i] * fraction(i, percent);
        return sum;
    }

    // Some optional stages never report. Attribute the time between successive
    // milestones in proportion to the work crossed, not the number of percent ticks.
    static void advance(Run &run, double percent, double now)
    {
        const double units = completed(run.weights, percent) - completed(run.weights, run.percent);
        if (units > 0.) {
            for (std::size_t i = 0; i < run.weights.size(); ++i)
                run.sample.seconds[i] += (now - run.advanced) * run.weights[i] *
                    (fraction(i, percent) - fraction(i, run.percent)) / units;
        } else {
            // A normally skipped interval may still do work, e.g. finalizing
            // an export without thermal analysis. Preserve its measured time.
            const auto end = std::upper_bound(milestones.begin(), milestones.end(), run.percent);
            run.sample.seconds[std::size_t(end - milestones.begin() - 1)] += now - run.advanced;
        }
        run.advanced = now;
        run.percent = percent;
    }

    // Relative work, not hard-coded seconds. Mesh work follows face count,
    // path generation follows layers, contour length and filled area. Copies
    // mostly affect export. Curved planning is expensive already at 9..15%.
    static Phases weights(const Workload &w)
    {
        const auto has = [&](Step step) { return (w.steps & step) != 0; };
        const auto pending = [&](Step cached) { return !has(cached) ? 1. : has(MixedCache) ? 0.5 : 0.; };
        const double mesh = w.triangles / 50000. + 0.1 * w.objects;
        const double contours = (w.layers + std::sqrt(w.layers * w.layer_area_mm2) / 40.) / 100.;
        const double paths = contours * (1. + 0.15 * std::log1p(mesh)) + w.layer_area_mm2 / 500000.;
        const double output = paths * (w.instances / w.objects) * (has(MultiMaterial) ? 1.5 : 1.);
        const double support = has(OrganicSupport) ? 2. : has(TreeSupport) ? 1.4 : has(Support) ? 0.9 : 0.;
        return expand({
            0.05 * w.objects,
            pending(CachedSlice) * (0.1 * contours + mesh) * (has(Painted) ? 2. : 1.),
            pending(CachedSlice) * (0.1 * contours + (has(NonPlanar) ? 2. * (paths + mesh) : 0.)),
            pending(CachedPerimeters) * paths,
            pending(CachedInfill) * paths * (1. + has(ArcOverhang) + 0.25 * has(Ironing)),
            has(NonPlanar) || has(Contouring) ? paths + mesh : 0.,
            pending(CachedSupport) * paths * support,
            0.2 * paths + (has(Fins) ? 0.4 * paths : 0.),
            0.8 * output + (has(NonPlanar) ? output : 0.),
            has(Thermal) ? 2. * output : 0.
        });
    }

    // Each axis must be reasonably close; a huge mesh cannot compensate for
    // an otherwise similar bounding box. Small offsets damp tiny mesh noise.
    static double distance(const Workload &a, const Workload &b)
    {
        const auto gap = [](double x, double y) { return std::abs(std::log2(x / y)); };
        return std::max({gap(a.triangles + 100., b.triangles + 100.) / 3.,
                         gap(a.layers + 5., b.layers + 5.) / 2.,
                         gap(a.layer_area_mm2 + 1000., b.layer_area_mm2 + 1000.) / 3.,
                         gap(a.objects, b.objects) / 2., gap(a.instances, b.instances) / 2.});
    }

    bool predict(const Workload &work, Phases &profile) const
    {
        struct Neighbor { double distance; const Sample *sample; };
        std::vector<Neighbor> nearby;
        for (auto it = m_history.rbegin(); it != m_history.rend(); ++it) {
            if (it->work.steps != work.steps) continue;
            const double d = distance(work, it->work);
            if (d <= 1.) nearby.push_back({d, &*it});
        }
        if (nearby.empty()) return false;
        // Prefer recent runs on ties. Keep one interrupted machine or stalled
        // exporter from distorting the rest of a comparable job's phases.
        std::stable_sort(nearby.begin(), nearby.end(), [](const Neighbor &a, const Neighbor &b) {
            return a.distance < b.distance;
        });
        const Phases target = weights(work);
        std::vector<Phases> scaled;
        for (const Neighbor &n : nearby) {
            if (scaled.size() == 5 || n.distance > nearby.front().distance + 0.35) break;
            const Phases reference = weights(n.sample->work);
            Phases &estimate = scaled.emplace_back(n.sample->seconds);
            for (std::size_t i = 0; i < estimate.size(); ++i)
                if (reference[i] > 0.)
                    estimate[i] *= std::clamp(target[i] / reference[i], 0.25, 4.);
        }
        for (std::size_t i = 0; i < profile.size(); ++i) {
            std::sort(scaled.begin(), scaled.end(), [i](const Phases &a, const Phases &b) { return a[i] < b[i]; });
            profile[i] = 0.5 * (scaled[(scaled.size() - 1) / 2][i] + scaled[scaled.size() / 2][i]);
        }
        return total(profile) > 0.;
    }
};

inline std::string SlicingTimeEstimator::save() const
{
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "v2 " << m_history.size() << std::setprecision(8);
    for (const Sample &s : m_history) {
        const auto &w = s.work;
        out << ' ' << w.steps << ' ' << w.triangles << ' ' << w.layers << ' '
            << w.layer_area_mm2 << ' ' << w.objects << ' ' << w.instances;
        for (double t : s.seconds) out << ' ' << t;
    }
    return out.str();
}

inline bool SlicingTimeEstimator::load(const std::string &data)
{
    if (data.size() > 16384) return false;
    std::istringstream in(data);
    in.imbue(std::locale::classic());
    std::string version;
    std::size_t count;
    if (!(in >> version >> count) || (version != "v1" && version != "v2") || count > max_samples) return false;
    std::vector<Sample> history(count);
    for (Sample &s : history) {
        Workload &w = s.work;
        std::int64_t mask;
        if (!(in >> mask >> w.triangles >> w.layers >> w.layer_area_mm2 >> w.objects >> w.instances) ||
            mask < 0 || mask > std::numeric_limits<std::uint32_t>::max()) return false;
        w.steps = static_cast<std::uint32_t>(mask);
        if (version == "v1") {
            Stages coarse{};
            for (double &t : coarse)
                if (!(in >> t)) return false;
            s.seconds = expand(coarse);
        } else {
            for (double &t : s.seconds)
                if (!(in >> t)) return false;
        }
        if (!valid(s)) return false;
    }
    if (!(in >> std::ws).eof()) return false;
    m_history.swap(history);
    return true;
}

SlicingTimeEstimator::Workload slicing_workload(const Print &print);

} // namespace Slic3r
