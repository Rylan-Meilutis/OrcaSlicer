#include "ThermalCurl.hpp"

#include "BedSurface.hpp"
#include "Config.hpp"
#include "ExtrusionEntity.hpp"
#include "GCode/GCodeProcessor.hpp"
#include "PrintConfig.hpp"
#include "ThermalMaterialReferences.hpp"
#include "WarpMitigation.hpp"

#include <Eigen/Core>
#include <boost/container/small_vector.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Slic3r::ThermalCurl {
SurfaceGuide surface_guide(WarpSurface surface, bool asa)
{
    // Sources and reference film assumptions: docs/HLSD/warp-mitigation.md.
    using Advice = SurfaceGuide::Advice;
    switch (surface) {
    case WarpSurface::PrusaSmooth:
    case WarpSurface::PrusaSatin:
    case WarpSurface::PrusaTextured: {
        const double film = surface == WarpSurface::PrusaSmooth ? .175 : 0.;
        return asa ? SurfaceGuide{Advice::FirstAndLater, 105, 110, film}
                   : SurfaceGuide{Advice::Range, 80, 110, film};
    }
    case WarpSurface::BambuSmooth: return {Advice::Range, 90, 100, .125};
    case WarpSurface::BambuTextured: return {Advice::Range, 90, 100};
    case WarpSurface::GoldGrip: return {Advice::Range, 90, 110, .25};
    case WarpSurface::BiquGlacier: return {Advice::StandardABSOrASA};
    case WarpSurface::BiquFrostbite: return {asa ? Advice::Unverified : Advice::StandardABS};
    case WarpSurface::BambuSuperTack: return {Advice::Unverified};
    case WarpSurface::Unspecified: return {};
    }
    return {};
}

namespace {

struct BudgetExceeded {};
struct MissingInput {};

// Dimensions: mm, N, J, s, degrees C. Temperatures are modeled, not measured.
struct Material {
    double conductivity;    // W / (mm K)
    double capacity;        // J / (mm^3 K)
    double modulus;         // N / mm^2
    double cte;
    double lock_c;          // no stress above this temperature
    const Thermoelastic::ThermalMaterialReference *mechanical = nullptr;
    const Thermoelastic::ThermalMaterialReference *transport = nullptr;

    double young(double temperature) const
    {
        if (!mechanical) return modulus;
        // Keep the end measurement outside the tabulated range; do not
        // linearly extrapolate the cold tensile slope through the melt.
        const auto e = Thermoelastic::reference_value(*mechanical, Thermoelastic::ReferenceQuantity::YoungModulus,
                                                       std::clamp(temperature, -10., 65.));
        return e ? *e * 1.e-6 : modulus;
    }
};

Material asa_reference()
{
    using namespace Thermoelastic;
    const auto *transport = thermal_material_reference("stratasys-asa-natural-2025");
    const auto *mechanical = thermal_material_reference("luran-s778t-tensile-2026");
    if (!transport || !mechanical) throw MissingInput{};
    const auto k = reference_value(*transport, ReferenceQuantity::Conductivity, 60.);
    const auto capacity = reference_value(*transport, ReferenceQuantity::VolumetricHeatCapacity, 60.);
    const auto modulus = reference_value(*mechanical, ReferenceQuantity::YoungModulus, 65.);
    const auto resin = warp_resin_material("ASA");
    if (!k || !capacity || !modulus || !resin) throw MissingInput{};
    return Material{*k * .001, *capacity * 1.e-9, *modulus * 1.e-6,
                    .5 * (resin->cte_min + resin->cte_max), .5 * (resin->tg_min + resin->tg_max),
                    mechanical, transport};
}

// Reference scenarios for this restrained-bed screen only, not properties
// for the 3-D solver. See docs/HLSD/warp-mitigation.md for grades and sources.
const Material *reference_material(const std::string &type)
{
    static constexpr Material abs{.1777e-3, 1050. * 2080.e-9, 2650., 100.8e-6, 94.};
    // 3DXTECH HIPS stiffness, density and Tg; generic unfilled HIPS
    // midpoints for transport and expansion. Not a bond-strength law.
    static constexpr Material hips{.16e-3, 1040. * 1400.e-9, 1350., 79.55e-6, 100.};
    static constexpr Material pla{.13e-3, 1240. * 1800.e-9, 2800., 41.e-6, 57.};
    // Volumetric heat capacity = conductivity / diffusivity (mm²/s).
    static constexpr Material petg{.196e-3, .196e-3 / .091, 2100., 51.e-6, 80.};
    static constexpr Material pc{.2902e-3, .2902e-3 / .159, 2130., 49.19e-6, 142.53};
    if (type == "PLA") return &pla;
    if (type == "PETG") return &petg;
    if (type == "PC") return &pc;
    if (type == "ABS") return &abs;
    if (type == "HIPS") return &hips;
    if (type == "ASA") {
        static const Material asa = asa_reference();
        return &asa;
    }
    return nullptr;
}

struct Filament {
    const Material *material = nullptr;
    double bed = 0., first_bed = 0., air = 0., nozzle = 0.;
    double adhesion_j_m2 = 0.;
};

bool auxiliary_road(ExtrusionRole role)
{
    return is_support(role) || role == erNonplanarSupport || role == erBrim;
}

struct Bead {
    float start_height, end_height, width;
};

// Generated contour and brick courses can have a sloping lower face.
// Imported G-code normally only supplies the nominal preview dimensions.
Bead bead_section(const GCodeProcessorResult::MoveVertex &move)
{
    if (move.deposition_design_heights && move.deposition_design_width) {
        const auto &h = *move.deposition_design_heights;
        if (h[0] >= 0. && h[1] >= 0. && h[0] + h[1] > 0. && h[0] < 5. && h[1] < 5. &&
            *move.deposition_design_width > 0.f)
            return {float(h[0]), float(h[1]), *move.deposition_design_width};
    }
    return {move.height, move.height, move.width};
}

template<class Move>
bool deposition(const Move &m)
{
    if (m.internal_only || m.type != EMoveType::Extrude) return false;
    switch (m.extrusion_role) {
    case erNone: case erCustom: case erMixed: case erWipeTower: case erSkirt:
    case erIroning: return false;
    default: return true;
    }
}

struct Environment {
    double room, elapsed, bed_half_time, air_half_time, convection, forced, fan_radius;
    bool auxiliary = false, exhaust = false, dock = false;
    double sheet_resistance = 0.; // mm^2 K/W, in addition to the polymer

    template<class Targets>
    double circulation(const Targets &targets) const
    {
        // Only channels designated by the machine profile. They circulate
        // the same chamber air: summing three PWM values is not an air speed.
        return std::max({auxiliary ? targets.fan_p2 : 0.f, exhaust ? targets.fan_p3 : 0.f,
                         dock && !targets.dock_pwm_unknown ? targets.fan_p6 : 0.f});
    }
};

double option(const DynamicPrintConfig &cfg, const char *key, double fallback, double lo, double hi)
{
    const auto *v = cfg.option<ConfigOptionFloat>(key);
    const double value = v ? v->value : fallback;
    if (!std::isfinite(value) || value < lo || value > hi) throw MissingInput{};
    return value;
}

Environment environment(const DynamicPrintConfig &cfg)
{
    Environment env{option(cfg, "warp_ambient_temperature", 20., 0., 60.),
                    option(cfg, "warp_cooldown_minutes", 10., 0., 240.) * 60.,
                    option(cfg, "warp_bed_half_time", 10., 0., 240.) * 60.,
                    option(cfg, "warp_chamber_half_time", 20., 0., 240.) * 60.,
                    option(cfg, "warp_chamber_convection", 10., 1., 100.),
                    option(cfg, "warp_fan_convection", 20., 1., 100.),
                    option(cfg, "warp_part_fan_radius", 6., 0., 30.)};
    env.forced = std::max(env.forced, env.convection);
    const auto enabled = [&](const char *key) {
        const auto *v = cfg.option<ConfigOptionBool>(key);
        return v && v->value;
    };
    env.auxiliary = enabled("auxiliary_fan");
    env.exhaust = enabled("support_air_filtration");
    // Earlier INDX presets drove the dock fan directly, before there was
    // a capability flag for the firmware-managed cooldown timer.
    const auto *model = cfg.option<ConfigOptionString>("printer_model");
    env.dock = enabled("support_rme_indx_dock_fan_cooldown") ||
               (model && model->value == "Prusa Core One Indx");
    // A smooth ULTEM film contributes t/k. Do not apply its thickness to
    // powder coatings, satin sheets, or unspecified aftermarket surfaces.
    const auto *sheet = cfg.option<ConfigOptionEnum<WarpSurface>>("warp_surface_reference");
    if (sheet) env.sheet_resistance = surface_guide(sheet->value, false).film_mm / .00022;
    return env;
}

std::vector<Filament> filaments(const DynamicPrintConfig &cfg)
{
    const auto *types = cfg.option<ConfigOptionStrings>("filament_type");
    const auto *bed_type = cfg.option<ConfigOptionEnum<BedType>>("curr_bed_type");
    if (!types || !bed_type || types->values.size() > 256) throw MissingInput{};
    const auto bed = bed_temperatures(cfg, bed_type->value, false);
    const auto first = bed_temperatures(cfg, bed_type->value, true);
    const auto *work = cfg.option<ConfigOptionFloats>(bed_surface_work_key);
    const auto temperature = [&](const std::string &name, size_t i) {
        const auto *ts = cfg.option<ConfigOptionInts>(name);
        return ts && !ts->values.empty() ? double(ts->get_at(i)) : 0.;
    };
    std::vector<Filament> slots;
    for (size_t i = 0; i < types->values.size(); ++i) {
        slots.push_back({reference_material(types->values[i]), bed.values.empty() ? 0. : double(bed.get_at(i)),
                         first.values.empty() ? 0. : double(first.get_at(i)), temperature("chamber_temperature", i),
                         temperature("nozzle_temperature", i),
                         work && i < work->values.size() && std::isfinite(work->values[i]) ? work->values[i] : 0.});
    }
    return slots;
}

// Projection of deposited bead widths in XY. Populated grid cells on
// opposite sides of a face need not actually have material in contact.
struct Footprint {
    double x0 = 1.e9, y0 = 1.e9, x1 = -1.e9, y1 = -1.e9;
    void include(const Footprint &b)
    {
        x0 = std::min(x0, b.x0);
        y0 = std::min(y0, b.y0);
        x1 = std::max(x1, b.x1);
        y1 = std::max(y1, b.y1);
    }
    bool overlaps(const Footprint &b) const
    {
        return x0 <= b.x1 && y0 <= b.y1 && x1 >= b.x0 && y1 >= b.y0;
    }
    double shared_area(const Footprint &b) const
    {
        return std::max(0., std::min(x1, b.x1) - std::max(x0, b.x0)) *
               std::max(0., std::min(y1, b.y1) - std::max(y0, b.y0));
    }
};

// A box around a diagonal or two spaced support lines can contain a
// completely unsupported model road. Retain the actual top bead axes.
struct SupportRoad {
    float x, y, dx, dy, radius_sq, inverse_length_sq;

    bool covers(double px, double py) const
    {
        px -= x;
        py -= y;
        const double t = std::clamp((px * dx + py * dy) * inverse_length_sq, 0., 1.);
        px -= t * dx;
        py -= t * dy;
        return px * px + py * py < radius_sq;
    }
};

struct Band {
    int index = 0, last_index = 0;
    Footprint footprint;
    double low = 0., high = 0., volume = 0., moment_z = 0.;
    double capacity = 0., conductance_weight = 0., temp = 0.;
    // The flat-section solution keeps a deposition reference, separate
    // from the full-restraint reference used for bed adhesion.
    double section_strain = 0.;
    float print_curl = -1.f, cool_curl = -1.f, support_curl = -1.f;
    double support_top = -1.;
    std::vector<SupportRoad> top_face;
    std::vector<size_t> contact_moves;
    double contact_patch = 0., support_center = 0.;
    // Scratch for backward Euler. Store the positive conductance up to
    // the next band (the off-diagonal entry is its negative).
    double diag = 0., up = 0., rhs = 0.;
    double exposed_face = 0.;
    // Most bands contain just one material. Allocate extra direction
    // components only where different resins actually share a band.
    struct Moments {
        const Material *material;
        std::array<double, 4> components{};
        double volume = 0.;
        double second_z = 0., assigned = 0., assigned_z = 0.;
        float peak_stress = -1.f;
    };
    boost::container::small_vector<Moments, 1> orientation;
    Moments &moments_for(const Material *material)
    {
        for (auto &m : orientation)
            if (m.material == material) return m;
        orientation.push_back(Moments{material});
        return orientation.back();
    }
    double center() const { return moment_z / volume; }
    double k() const { return conductance_weight / volume; }
    // Update coefficients once per thermal time step, not per G-code
    // segment. Hold the nearest measured value beyond the test interval.
    void update_transport()
    {
        using namespace Thermoelastic;
        if (orientation.size() == 1 && !orientation.front().material->transport) return;
        capacity = conductance_weight = 0.;
        for (const auto &m : orientation) {
            const auto &r = *m.material;
            double c = r.capacity, k = r.conductivity;
            if (r.transport) {
                const double t = std::clamp(temp, 0., 90.);
                if (const auto cp = reference_value(*r.transport, ReferenceQuantity::VolumetricHeatCapacity, t))
                    c = *cp * 1.e-9;
                if (const auto lambda = reference_value(*r.transport, ReferenceQuantity::Conductivity, t))
                    k = *lambda * .001;
            }
            capacity += c * m.volume;
            conductance_weight += k * m.volume;
        }
    }
    double area(double pitch) const { return std::min(pitch * pitch, volume / (high - low)); }
    double contact_area(const Band &other, double pitch) const
    {
        if (other.low > high + .02) return 0.;
        return std::min({area(pitch), other.area(pitch), footprint.shared_area(other.footprint)});
    }
    // A single wall across the cell exposes its long faces, not the four
    // equal faces of a square of the same cross-section.
    std::array<double, 2> spans(double pitch, double area_mm2) const
    {
        const double x = footprint.x1 - footprint.x0, y = footprint.y1 - footprint.y0;
        const double span = std::min(pitch, std::max({x, y, std::sqrt(area_mm2)}));
        return x > y ? std::array<double, 2>{span, area_mm2 / span} :
                       std::array<double, 2>{area_mm2 / span, span};
    }
    // When a late course fills the space between two runs in the same
    // band, conserve their stored heat, stiffness and thermal moments.
    void absorb(const Band &b)
    {
        last_index = b.last_index;
        if (b.high > high + .02) top_face.clear();
        if (b.high >= high - .02) top_face.insert(top_face.end(), b.top_face.begin(), b.top_face.end());
        footprint.include(b.footprint);
        low = std::min(low, b.low);
        high = std::max(high, b.high);
        temp = (capacity * temp + b.capacity * b.temp) / (capacity + b.capacity);
        capacity += b.capacity;
        section_strain = (section_strain * volume + b.section_strain * b.volume) / (volume + b.volume);
        volume += b.volume;
        moment_z += b.moment_z;
        print_curl = std::max(print_curl, b.print_curl);
        support_curl = std::max(support_curl, b.support_curl);
        if (b.support_top >= 0. && (support_top < 0. || b.support_top < support_top)) {
            support_top = b.support_top;
            contact_patch = b.contact_patch;
            support_center = b.support_center;
            contact_moves = b.contact_moves;
        } else if (b.support_top >= 0. && std::abs(support_top - b.support_top) <= .02) {
            contact_patch += b.contact_patch;
            contact_moves.insert(contact_moves.end(), b.contact_moves.begin(), b.contact_moves.end());
        }
        conductance_weight += b.conductance_weight;
        for (const auto &m : b.orientation) {
            auto &moment = moments_for(m.material);
            moment.volume += m.volume;
            moment.second_z += m.second_z;
            moment.assigned += m.assigned;
            moment.assigned_z += m.assigned_z;
            moment.peak_stress = std::max(moment.peak_stress, m.peak_stress);
            auto &dst = moment.components;
            for (size_t i = 0; i < dst.size(); ++i)
                dst[i] += m.components[i];
        }
    }
};

// Dimensions of the gauge are fixed in machine XY, independent of the G-code
// segmentation. Adjacent columns exchange moments along bed-connected runs.
struct Column {
    int x = 0, y = 0;
    bool auxiliary = false;
    bool has_contact = false;
    Footprint base;
    double bed_area = 0.;
    double adhesion_j_m2 = 0.;
    std::vector<Band> bands;
    double fan_seconds = 0.;
    double pull_n = 0., peak_cooldown_n = 0.;
    double peak_mpa = 0.;
    double bending = 0., shear = 0.;
    std::array<double, 4> moments{};
    unsigned directions = 0;
    bool supported = false;
    bool grounded = false;
    size_t attached_runs = 0;
};

using Key = std::uint64_t;
// Independent stacks at the same XY. A support interface may transfer
// heat but it never extends the model's bending section down to the bed.
Key key(int x, int y, bool auxiliary)
{
    return (Key(std::uint32_t(x)) << 32) | (std::uint32_t(y) << 1) | unsigned(auxiliary);
}

double decay(double start, double room, double time, double half_time)
{
    return half_time > 0. ? room + (start - room) * std::exp2(-time / half_time) : start;
}

template<class Source>
struct Solver {
    using Move = typename decltype(Source::moves)::value_type;
    const Source &gcode;
    const Limits &limits;
    const std::function<void()> &checkpoint;
    Environment env;
    const std::optional<CoolingTrial> &trial;
    const std::vector<Filament> slots;
    double bed = 0., air = 0., elapsed = 0., height = 0.;
    unsigned last_park_id = 0;
    double dock_remaining_s = 0.;
    bool timed_dock_known = false;
    double origin_x = 0., origin_y = 0.;
    int nx = 0, ny = 0;
    int map_stride = 1;
    int grouping = 1;
    double active_step = .2;
    std::size_t bands = 0, work = 0, detail_work = 0, traversed = 0, fan_checks = 0, contact_checks = 0;
    std::unordered_map<Key, Column> columns;
    bool printing = true;
    bool has_auxiliary = false;
    Result result;

    Solver(const Source &data, const DynamicPrintConfig &config, const Limits &budget,
           const std::function<void()> &check, const std::optional<CoolingTrial> &comparison)
        : gcode(data), limits(budget), checkpoint(check), env(environment(config)), trial(comparison),
          slots(filaments(config))
    {
        result.pitch_mm = limits.pitch_mm;
        if (trial) {
            if (trial->matched_cooldown_minutes) {
                const double minutes = *trial->matched_cooldown_minutes;
                if (!(minutes >= 1. && minutes <= 240.) || !(env.elapsed > 0.) || trial->chamber_c ||
                    trial->bed_half_minutes || trial->chamber_half_minutes || trial->hold_chamber_after_print ||
                    trial->ignore_part_fan || trial->ignore_enclosure_fans)
                    throw MissingInput{};
                // Keep t / half-time unchanged for both boundaries. A held
                // temperature (half-time zero) stays held. Do not stretch
                // deposition times or the printer's remaining dock timer.
                const double scale = minutes * 60. / env.elapsed;
                env.air_half_time *= scale;
                env.bed_half_time *= scale;
                env.elapsed = minutes * 60.;
            }
            if (trial->chamber_c && !(*trial->chamber_c > 0. && *trial->chamber_c <= 150.)) throw MissingInput{};
            if (trial->ignore_part_fan) env.fan_radius = 0.;
            if (trial->ignore_enclosure_fans) env.auxiliary = env.exhaust = env.dock = false;
            for (const auto &minutes : {trial->bed_half_minutes, trial->chamber_half_minutes})
                if (minutes && !(*minutes > 0. && *minutes <= 240.)) throw MissingInput{};
            if (trial->bed_half_minutes) env.bed_half_time = *trial->bed_half_minutes * 60.;
            if (trial->chamber_half_minutes) env.air_half_time = *trial->chamber_half_minutes * 60.;
            if (trial->hold_chamber_after_print) env.air_half_time = 0.;
        }
    }

    // Traverse exactly the length inside each cell. Even a single long move
    // may pass through a dozen edge cells; sampling just its midpoint misses
    // both ends. Split travel and seam markers never contribute heat.
    template<class F>
    void traverse(const Eigen::Vector3f &start, const Move &move, F visit)
    {
        const double x = start.x() - origin_x, y = start.y() - origin_y;
        const double dx = double(move.position.x()) - start.x(), dy = double(move.position.y()) - start.y();
        // The processor divides commanded volume by XYZ displacement. A
        // curved move must contribute its full mass, not its XY projection.
        const double dz = double(move.position.z()) - start.z();
        const double length = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (!std::isfinite(length) || length > 10000. || std::abs(x) > 1.e6 || std::abs(y) > 1.e6 ||
            std::abs(start.z()) > 10000. || std::abs(move.position.z()) > 10000.)
            throw MissingInput{};
        if (length < 1.e-6) return;
        const double p = limits.pitch_mm;
        // A line lying exactly on the upper boundary belongs to the last
        // column, not to an extra row outside the footprint.
        int ix = std::clamp(int(std::floor(x / p)), 0, nx - 1);
        int iy = std::clamp(int(std::floor(y / p)), 0, ny - 1);
        const int sx = dx > 0. ? 1 : -1, sy = dy > 0. ? 1 : -1;
        const Bead bead = bead_section(move);
        const double z = std::max(.5 * bead.start_height, start.z() - .5 * bead.start_height);
        const double slope = std::max(.5 * bead.end_height, move.position.z() - .5 * bead.end_height) - z;
        int iz = int(z / active_step);
        double t = 0.;
        while (t < 1.) {
            if (++traversed > limits.max_segments) throw BudgetExceeded{};
            const double tx = dx == 0. || ix + sx < 0 || ix + sx >= nx ? 2. : ((ix + (dx > 0.)) * p - x) / dx;
            const double ty = dy == 0. || iy + sy < 0 || iy + sy >= ny ? 2. : ((iy + (dy > 0.)) * p - y) / dy;
            const double tz = slope == 0. || (slope < 0. && iz == 0) ? 2. :
                              ((iz + (slope > 0.)) * active_step - z) / slope;
            const double next = std::min({1., tx, ty, tz});
            if (next > t) {
                const double mid = .5 * (next + t);
                visit(ix, iy, length * (next - t), mid, .5 * (next - t), z + mid * slope, slope);
            }
            if (tx == next) ix += sx;
            if (ty == next) iy += sy;
            if (tz == next) iz += slope > 0. ? 1 : -1;
            t = std::max(t, next);
        }
    }

    Band &band_at(Column &column, int index, double low, double high, const Footprint &bounds)
    {
        auto &stack = column.bands;
        auto it = std::lower_bound(stack.begin(), stack.end(), index,
                                   [](const Band &a, int b) { return a.last_index < b; });
        // A single height bin can contain both a foot and a separate roof.
        const auto separate = [&](double gap, const Band &b) {
            return gap > .02 || (gap >= -1.e-5 && !bounds.overlaps(b.footprint));
        };
        while (it != stack.end() && it->index <= index && separate(low - it->high, *it)) ++it;
        if (it != stack.end() && it->index <= index && !separate(it->low - high, *it)) {
            while (it + 1 != stack.end() && it[1].index <= index && !separate(it[1].low - high, it[1])) {
                it->absorb(it[1]);
                stack.erase(it + 1);
                --bands;
            }
            return *it;
        }
        // Retain the active surface at fine resolution. Mixing each new
        // hot course immediately into a 1 mm interval produces a spurious
        // temperature cycle at the bin spacing. Consolidate only buried
        // connected material, preserving heat and the deposition moments.
        if (grouping > 1 && it == stack.end() && stack.size() >= 5) {
            auto older = it - 5;
            if (older->index / grouping == older[1].index / grouping &&
                older->contact_area(older[1], limits.pitch_mm) > 0.) {
                older->absorb(older[1]);
                stack.erase(older + 1);
                --bands;
                it = stack.end();
            }
        }
        if (++bands > limits.max_bands) throw BudgetExceeded{};
        return *stack.insert(it, Band{index, index});
    }

    Column *find(int x, int y, bool auxiliary)
    {
        const auto it = columns.find(key(x, y, auxiliary));
        return it == columns.end() ? nullptr : &it->second;
    }

    // Integrate the covered fraction of the local road width. Each sample
    // contributes once even where several support beads overlap.
    double contact_fraction(const std::vector<SupportRoad> &face, double cx, double cy,
                            double dx, double dy, double radius)
    {
        if (face.empty()) return 0.;
        const double span = std::hypot(dx, dy);
        if (!(span > 0.)) return 0.;
        constexpr int across = 5;
        const int along = std::clamp(int(std::ceil(span / std::max(.1, radius * .5))), 1, 64);
        const double step = 2. * radius / (across * span);
        int covered = 0;
        for (int i = 0; i < along; ++i) {
            const double t = (i + .5) / along - .5;
            for (int j = -across / 2; j <= across / 2; ++j) {
                const double x = cx + t * dx - j * step * dy;
                const double y = cy + t * dy + j * step * dx;
                for (const SupportRoad &bead : face) {
                    if (++contact_checks > limits.max_contact_checks) throw BudgetExceeded{};
                    if (bead.covers(x, y)) {
                        ++covered;
                        break;
                    }
                }
            }
        }
        return double(covered) / (along * across);
    }

    void deposit(size_t move_id, const Eigen::Vector3f &start, const Move &move, const Filament &slot)
    {
        const auto &material = *slot.material;
        const bool auxiliary = auxiliary_road(move.extrusion_role);
        has_auxiliary |= auxiliary;
        const Bead bead = bead_section(move);
        const double mean_h = .5 * (bead.start_height + bead.end_height);
        const double dh = double(bead.end_height) - bead.start_height;
        const double area = move.mm3_per_mm > 0. ? move.mm3_per_mm : mean_h * (bead.width - .2146018366 * mean_h);
        const double temp = move.temperature > 0. ? move.temperature : slot.nozzle;
        if (!(temp > material.lock_c && temp < 500. && area > 0. && area < 25. && mean_h > 0. && mean_h < 5.) ||
            !std::isfinite(bead.width) || !std::isfinite(move.mm3_per_mm) || !std::isfinite(move.temperature) ||
            !std::isfinite(move.fan_speed)) throw MissingInput{};
        double angle = std::atan2(double(move.position.y()) - start.y(), double(move.position.x()) - start.x());
        const double axis = (angle / std::acos(-1.) + 1.) * 4.;
        const unsigned direction = unsigned(axis) % 4;
        const double fraction = axis - std::floor(axis);

        const double radius = .5 * (bead.width > 0.f ? bead.width : area / mean_h + .2146018366 * mean_h);
        const Eigen::Vector3d delta = move.position.template cast<double>() - start.cast<double>();
        traverse(start, move, [&](int x, int y, double length, double t, double half, double z, double slope) {
            const double h = bead.start_height + t * dh;
            const double rise = 2. * half * std::abs(slope);
            const double bottom_slope = slope - .5 * dh;
            const double bottom_rise = 2. * half * std::abs(bottom_slope);
            const double top = start.z() + t * (double(move.position.z()) - start.z());
            if (top > 10000. || top < -.01) throw MissingInput{};
            const double high = z + .5 * h + half * std::abs(slope + .5 * dh);
            height = std::max(height, high);
            Column &column = columns[key(x, y, auxiliary)];
            column.auxiliary = auxiliary;
            if (columns.size() > limits.max_cells) throw BudgetExceeded{};
            column.x = x;
            column.y = y;
            const double low = std::max(0., z - .5 * (h + bottom_rise));
            column.grounded |= low < .02;
            const double cx = start.x() + t * delta.x(), cy = start.y() + t * delta.y();
            const double rx = radius + half * std::abs(delta.x()), ry = radius + half * std::abs(delta.y());
            const Footprint bounds{cx - rx, cy - ry, cx + rx, cy + ry};
            Band &b = band_at(column, int(z / active_step), low, high, bounds);
            // A new course lands on a substrate that has already cooled.
            // Use the contiguous section immediately under this road, never
            // a lower floor seen through a cavity or a detachable support.
            if (b.volume == 0. && &b != column.bands.data()) {
                const Band &under = *(&b - 1);
                if (low <= under.high + .02 && bounds.overlaps(under.footprint))
                    b.section_strain = under.section_strain;
            }
            if (auxiliary) {
                if (high > b.high + .02) b.top_face.clear();
                if (high >= b.high - .02 && move.extrusion_role != erBrim) {
                    const double dx = 2. * half * delta.x(), dy = 2. * half * delta.y();
                    const double span_sq = dx * dx + dy * dy;
                    b.top_face.push_back({float(cx - .5 * dx), float(cy - .5 * dy), float(dx), float(dy),
                                          float(radius * radius), span_sq > 1.e-12 ? float(1. / span_sq) : 0.f});
                }
            } else if (has_auxiliary && low > .02 && (b.volume == 0. || low <= b.low + .02)) {
                if (Column *support = find(x, y, true)) {
                    for (auto it = support->bands.rbegin(); it != support->bands.rend(); ++it) {
                        if (it->high < low - .02) break;
                        if (it->high > low + .02) continue;
                        const double covered = contact_fraction(it->top_face, cx, cy, 2. * half * delta.x(),
                                                                2. * half * delta.y(), radius);
                        if (covered <= 0.) continue;
                        b.support_top = it->high;
                        b.support_center = it->center();
                        b.contact_patch += covered * area * length / mean_h;
                        if (!trial) b.contact_moves.push_back(move_id);
                        column.has_contact = support->has_contact = true;
                        break;
                    }
                }
            }
            b.footprint.include(bounds);
            if (low < .02) {
                // Only the portion resting on the bed conducts into it.
                // Later ribs and ceilings cannot change the first footprint.
                const double fraction = bottom_rise > 0. ? std::clamp((.5 * h + .02 - z) / bottom_rise + .5, 0., 1.) : 1.;
                // Never attribute a top filament's measurement to the material
                // at the bed. Leave cells with mixed/unknown contacts unscored.
                if (column.bed_area == 0.)
                    column.adhesion_j_m2 = slot.adhesion_j_m2;
                else if (column.adhesion_j_m2 != slot.adhesion_j_m2)
                    column.adhesion_j_m2 = 0.;
                column.bed_area = std::min(limits.pitch_mm * limits.pitch_mm,
                                           column.bed_area + area * length / h * fraction);
                const double shift = std::copysign(half * (fraction - 1.), -bottom_slope);
                const double bx = cx + shift * delta.x(), by = cy + shift * delta.y();
                const double brx = radius + fraction * half * std::abs(delta.x());
                const double bry = radius + fraction * half * std::abs(delta.y());
                column.base.include({bx - brx, by - bry, bx + brx, by + bry});
            }
            const double volume = area * length;
            if (!auxiliary) result.deposited_mm3 += volume;
            const double capacity = volume * material.capacity;
            b.low = b.volume == 0. ? low : std::min(b.low, low);
            b.high = std::max(b.high, high);
            b.temp = (b.capacity * b.temp + capacity * temp) / (b.capacity + capacity);
            b.capacity += capacity;
            b.volume += volume;
            b.moment_z += z * volume;
            b.conductance_weight += volume * material.conductivity;
            auto &material_moment = b.moments_for(slot.material);
            material_moment.volume += volume;
            const double height_span = 2. * half * dh;
            material_moment.second_z += volume * (z * z + (h * h + height_span * height_span / 12. + rise * rise) / 12.);
            material_moment.assigned += volume * b.section_strain;
            material_moment.assigned_z += volume * z * b.section_strain;
            auto &moments = material_moment.components;
            moments[direction] += (1. - fraction) * volume * z;
            moments[(direction + 1) % 4] += fraction * volume * z;
        });
    }

    // Cut through the current height field. Exposed walls exchange heat with
    // chamber air; opposing solid faces are insulated in this column model.
    double heat_balance(Column &col, double dt, double plate, double chamber, double h_air)
    {
        const double p = limits.pitch_mm;
        const double fan = std::clamp(col.fan_seconds / dt, 0., 1.);
        col.fan_seconds = 0.;
        // Interpolate between still and forced-air scenarios only on the
        // exposed top. PWM is not a measurement of local air speed.
        const double h_top = h_air + (100.e-6 - h_air) * fan;
        const std::array<Column *, 4> near = {
            find(col.x - 1, col.y, col.auxiliary), find(col.x + 1, col.y, col.auxiliary),
            find(col.x, col.y - 1, col.auxiliary), find(col.x, col.y + 1, col.auxiliary)
        };
        std::array<size_t, 4> neighbor_bands{};

        auto &stack = col.bands;
        for (auto &a : stack) a.update_transport();
        double below = col.bed_area;
        double g_down = below / (stack.front().center() / stack.front().k() + env.sheet_resistance);
        for (size_t i = 0; i < stack.size(); ++i) {
            Band &a = stack[i];
            const double area = a.area(p);
            double g_up = 0., above = 0.;
            if (i + 1 < stack.size()) {
                const Band &b = stack[i + 1];
                // Do not conduct heat across an empty band of a cavity.
                above = a.contact_area(b, p);
                if (above > 0.) {
                    if (!(b.center() > a.center())) throw MissingInput{};
                    const double face = std::clamp(.5 * (b.low + a.high), a.center(), b.center());
                    g_up = above / ((face - a.center()) / a.k() + (b.center() - face) / b.k());
                }
            }
            double sides = 0.;
            // A wall opposite an internal void can exchange heat with
            // chamber air even if there is material both above and below.
            const auto span = a.spans(p, area);
            for (size_t side = 0; side < near.size(); ++side) {
                const auto *n = near[side];
                double covered = 0.;
                if (n) {
                    size_t &j = neighbor_bands[side];
                    while (j < n->bands.size() && n->bands[j].high <= a.low) ++j;
                    double end = a.low;
                    for (size_t k = j; k < n->bands.size() && end < a.high; ++k) {
                        const Band &b = n->bands[k];
                        if (b.low >= a.high) break;
                        if (b.high <= end || !a.footprint.overlaps(b.footprint)) continue;
                        covered += std::min(b.high, a.high) - std::max(end, b.low);
                        end = b.high;
                    }
                }
                sides += span[side < 2 ? 1 : 0] * std::max(0., a.high - a.low - covered);
            }
            // A thin rib only covers its own footprint on a wider shoulder.
            const double bottom = std::max(0., area - below), top = std::max(0., area - above);
            a.exposed_face = col.auxiliary ? top : bottom;
            const double g_air = h_air * (sides + bottom) + top * (i + 1 == stack.size() ? h_top : h_air);
            const double c = a.capacity / dt;
            a.diag = c + g_air + g_up + g_down;
            a.up = g_up;
            a.rhs = c * a.temp + g_air * chamber + (i == 0 ? g_down * plate : 0.);
            g_down = g_up;
            below = above;
        }
        return h_top;
    }

    static double restrained_stress(const Material &mat, double temperature)
    {
        return mat.young(temperature) * mat.cte * std::max(0., mat.lock_c - temperature);
    }

    // A Timoshenko strip with a bonded base. The rotation theta describes
    // in-plane displacement z*theta within the polymer, even when the bed
    // cannot move. For each segment the energy density is
    // D*theta'^2/2 + M*theta' + S*(theta + w')^2/2, where w is bed lift.
    // D, M and S below are integrated over one cell, not per unit length.
    struct Joint {
        double diag = 0., off = 0., rhs = 0., reaction = 0.;
    };
    std::vector<Column *> strip;
    std::vector<Joint> joints;

    void solve_strip(size_t axis, double d)
    {
        const size_t n = strip.size();
        if (n < 3) return;
        joints.assign(n + 1, {});
        for (size_t i = 0; i < n; ++i) {
            const Column &col = *strip[i];
            // Exact element for -D theta'' + S theta = 0 at w = 0.
            // exp(-d/l) stays bounded even for very thin first layers.
            const double length = std::sqrt(col.bending / col.shear);
            const double r = d / length, e = std::exp(-r);
            const double k = col.bending / (d * length * -std::expm1(-2. * r));
            const double diag = k * (1. + e * e);
            joints[i].diag += diag;
            joints[i + 1].diag += diag;
            joints[i].off = -2. * k * e;
            joints[i].reaction = k * (1. - e) * (1. - e) / d;
            joints[i].rhs += col.moments[axis] / d;
            joints[i + 1].rhs -= col.moments[axis] / d;
        }
        // Condense the shared rotations with one tridiagonal solve.
        for (size_t i = 1; i <= n; ++i) {
            const Joint &prev = joints[i - 1];
            const double factor = prev.off / prev.diag;
            joints[i].diag -= factor * prev.off;
            joints[i].rhs -= factor * prev.rhs;
        }
        joints[n].rhs /= joints[n].diag;
        for (size_t i = n; i-- > 0;) {
            Joint &joint = joints[i];
            joint.rhs = (joint.rhs - joint.off * joints[i + 1].rhs) / joint.diag;
            if (!std::isfinite(joint.rhs)) throw MissingInput{};
        }
        // Virtual work with piecewise linear w. Each segment applies equal
        // and opposite nodal reactions; split interior nodes between cells.
        double left = 0.;
        for (size_t i = 0; i < n; ++i) {
            const double q = joints[i].reaction * (joints[i].rhs + joints[i + 1].rhs);
            strip[i]->supported = true;
            if (i == 0)
                strip[i]->pull_n += q;
            else {
                strip[i - 1]->pull_n += .5 * (q - left);
                strip[i]->pull_n += .5 * (q - left);
            }
            left = q;
        }
        strip.back()->pull_n -= left;
    }

    Column *connected_neighbor(const Column &a, int dx, int dy)
    {
        Column *b = find(a.x + dx, a.y + dy, a.auxiliary);
        if (!b || b->shear == 0.) return nullptr;
        if (a.base.overlaps(b->base)) return b;
        if (!dx || !dy) return nullptr;
        // A diagonal road can cross two faces in succession without
        // passing through the grid corner. Require the intervening road.
        const auto through = [&](const Column *mid) {
            return mid && mid->grounded && mid->base.overlaps(a.base) && mid->base.overlaps(b->base);
        };
        return through(find(a.x + dx, a.y, a.auxiliary)) || through(find(a.x, a.y + dy, a.auxiliary)) ? b : nullptr;
    }

    void reactions()
    {
        constexpr int axes[4][2] = {{1, 0}, {1, 1}, {0, 1}, {-1, 1}};
        for (size_t i = 0; i < 4; ++i) {
            const int dx = axes[i][0], dy = axes[i][1];
            const double d = limits.pitch_mm * std::sqrt(double(dx * dx + dy * dy));
            for (auto &item : columns) {
                auto *a = &item.second;
                if (a->shear == 0.) continue;
                if (connected_neighbor(*a, -dx, -dy)) continue;
                strip.clear();
                bool loaded = false, aligned = false;
                do {
                    strip.push_back(a);
                    loaded |= a->moments[i] > 0.;
                    aligned |= (a->directions & (1u << i)) != 0;
                    a = connected_neighbor(*a, dx, dy);
                } while (a);
                if (!aligned) continue;
                if (strip.size() < 3)
                    result.partial = true;
                else if (loaded) solve_strip(i, d);
                else
                    for (Column *c : strip) c->supported = true;
            }
        }
    }

    // Flat during deposition, free of net axial force. Releasing the
    // bending restraint gives the curvature of a local laminated section:
    // k = (M - N B/A) / (D - B²/A), A,B,D = integrals of E, Ez, Ez².
    // The unknown gauge length cancels. Never turn this into a predicted
    // lift without knowing which span, if any, actually separates.
    void integrate(Column &col, Observation &obs, bool cooling)
    {
        col.moments.fill(0.);
        col.directions = 0;
        col.bending = col.shear = col.pull_n = col.peak_mpa = 0.;
        col.supported = false;
        col.attached_runs = 0;
        bool connected = col.grounded;
        double stored_n_mm = 0.;
        const double p = limits.pitch_mm;
        const auto peak = [&](Result::Peak &target, double value, double z) {
            if (value > target.value)
                target = {value, origin_x + (col.x + .5) * p, origin_y + (col.y + .5) * p, z, obs.layer, {}};
        };
        auto &stack = col.bands;
        for (size_t i = 0; i < stack.size();) {
            const size_t first = i;
            double axial = 0., axial_z = 0., axial_zz = 0., contraction = 0., contraction_z = 0.;
            do {
                Band &a = stack[i];
                if (connected) ++col.attached_runs;
                for (auto &m : a.orientation) {
                    const auto &material = *m.material;
                    const double e = material.young(a.temp);
                    const double sigma = e * material.cte * std::max(0., material.lock_c - a.temp);
                    if (connected) {
                        if (col.adhesion_j_m2 > 0.)
                            stored_n_mm += .5 * sigma * sigma / e * m.volume;
                        col.bending += e * m.second_z;
                        // Reference isotropic Poisson ratio 0.35, not a weld measurement.
                        col.shear += e * m.volume / 2.7;
                    }
                    double vz = 0.;
                    for (size_t j = 0; j < m.components.size(); ++j) {
                        if (m.components[j] == 0.) continue;
                        vz += m.components[j];
                        if (connected) {
                            col.directions |= 1u << j;
                            col.moments[j] += sigma * m.components[j];
                        }
                    }
                    axial += e * m.volume;
                    axial_z += e * vz;
                    axial_zz += e * m.second_z;
                    contraction += sigma * m.volume + e * m.assigned;
                    contraction_z += sigma * vz + e * m.assigned_z;
                    obs.peak_mpa = std::max(obs.peak_mpa, sigma);
                    col.peak_mpa = std::max(col.peak_mpa, sigma);
                    if (printing) {
                        m.peak_stress = std::max(m.peak_stress, float(sigma));
                        peak(result.peak_stress, sigma, a.center());
                    }
                }
                ++i;
            } while (i < stack.size() && stack[i - 1].contact_area(stack[i], p) > 0.);
            const double strain = contraction / axial;
            // Positive: shorter upper fibers would lift an unrestrained edge.
            const double rigidity = axial_zz - axial_z * (axial_z / axial);
            const double moment = contraction_z - strain * axial_z;
            const double bend = rigidity > 1.e-12 * axial_zz && moment > 1.e-12 * contraction_z ?
                                1000. * moment / rigidity : 0.; // mm⁻¹ to m⁻¹
            Band &base = stack[first];
            if (printing) {
                peak(result.printing_curl, bend, base.low);
                if (base.support_top >= 0. && std::abs(base.support_top - base.low) <= .02) {
                    base.support_curl = std::max(base.support_curl, float(bend));
                    peak(result.support_curl, bend, base.support_top);
                }
            } else if (cooling)
                peak(result.cooling_curl, bend, base.low);
            for (size_t k = first; k < i; ++k) {
                auto &a = stack[k];
                a.section_strain = strain;
                if (printing)
                    a.print_curl = std::max(a.print_curl, float(bend));
                else if (cooling)
                    a.cool_curl = std::max(a.cool_curl, float(bend));
            }
            if (i < stack.size()) connected = false;
        }
        if (!connected) result.partial = true;
        // Fully restrained, uniaxial energy scale of the connected stack,
        // not an energy release rate. 1 N mm / mm² = 1000 J / m².
        if (col.bed_area > 0. && col.adhesion_j_m2 > 0.) {
            const double stored = 1000. * stored_n_mm / col.bed_area;
            const auto &prev_bond = obs.bed_bond;
            if (!prev_bond || stored * prev_bond->measured_j_m2 > prev_bond->stored_j_m2 * col.adhesion_j_m2)
                obs.bed_bond = Observation::BondComparison{stored, col.adhesion_j_m2,
                    origin_x + (col.x + .5) * limits.pitch_mm, origin_y + (col.y + .5) * limits.pitch_mm};
        }
    }

    // Heat can cross a detachable joint, but it is not a welded bending
    // section. Condense each joined pair of columns from bottom to top.
    // Each front has at most two unknowns (one model, one support); the
    // edge between them is carried forward when either row is eliminated.
    // This solves contact, diffusion and air/bed exchange in one implicit
    // time step, even if the next tool parks for a long time.
    struct HeatStep {
        Band *row;
        Band *other;
        double across;
    };
    std::vector<HeatStep> steps;

    static void eliminate(Band &a)
    {
        a.rhs /= a.diag;
        if (a.up > 0.) {
            Band &next = *(&a + 1);
            next.rhs += a.up * a.rhs;
            next.diag -= a.up * a.up / a.diag;
            a.up /= a.diag;
        }
    }

    static void temperature(Band &a)
    {
        a.temp = a.rhs + (a.up > 0. ? a.up * (&a + 1)->temp : 0.);
        if (!std::isfinite(a.temp)) throw MissingInput{};
    }

    void joint_temperature(Column &model, Column &support, double h_air, double h_top, double chamber)
    {
        auto &stack = support.bands;
        steps.clear();
        double across = 0.;
        auto reduce = [&](Band &row, Band *other) {
            steps.push_back({&row, other, across / row.diag});
            eliminate(row);
            if (across > 0.) {
                other->diag -= across * across / row.diag;
                other->rhs += across * row.rhs;
                across *= row.up;
            }
        };
        size_t j = 0;
        for (auto &a : model.bands) {
            if (a.contact_patch > 0. && std::abs(a.low - a.support_top) <= .02) {
                while (j < stack.size() && stack[j].high < a.support_center)
                    reduce(stack[j++], &a);
                if (j < stack.size() && stack[j].low <= a.support_center) {
                    Band &b = stack[j];
                    const double area = std::min({a.contact_patch, a.exposed_face, b.exposed_face});
                    const double resistance = (a.center() - a.low) / a.k() + (a.support_top - a.support_center) / b.k();
                    if (area > 0. && resistance > 0.) {
                        // Remove convection on exactly the coupled area.
                        const double g = area / resistance;
                        const double h = j + 1 == stack.size() ? h_top : h_air;
                        b.exposed_face -= area;
                        a.diag += g - h_air * area;
                        b.diag += g - h * area;
                        a.rhs -= h_air * area * chamber;
                        b.rhs -= h * area * chamber;
                        across += g;
                    }
                }
            }
            reduce(a, j < stack.size() ? &stack[j] : nullptr);
        }
        while (j < stack.size()) reduce(stack[j++], nullptr);
        for (auto it = steps.rbegin(); it != steps.rend(); ++it) {
            if (it->across > 0.) it->row->rhs += it->across * it->other->temp;
            temperature(*it->row);
        }
    }

    void advance(double duration, double plate, double chamber, double circulation = 0.)
    {
        if (duration <= 0.) return;
        if (bands > limits.max_band_steps - work) throw BudgetExceeded{};
        work += bands;
        const double h_air = (env.convection + (env.forced - env.convection) * circulation) * 1.e-6; // W/mm²/K
        size_t n = 0;
        for (auto &item : columns) {
            if ((n++ % 1024) == 0 && checkpoint) checkpoint();
            Column &col = item.second;
            if (col.has_contact && col.auxiliary) continue;
            heat_balance(col, duration, plate, chamber, h_air);
            if (col.has_contact) {
                auto &support = *find(col.x, col.y, true);
                const double h_top = heat_balance(support, duration, plate, chamber, h_air);
                joint_temperature(col, support, h_air, h_top, chamber);
            } else {
                for (Band &a : col.bands) eliminate(a);
                for (auto it = col.bands.rbegin(); it != col.bands.rend(); ++it) temperature(*it);
            }
        }
        elapsed += duration;
    }

    void project(Observation &obs, bool cooling) const
    {
        obs.footprint.assign(size_t(result.map_cols) * result.map_rows, {});
        for (const auto &entry : columns) {
            const Column &col = entry.second;
            auto &pixel = obs.footprint[(col.y / map_stride) * result.map_cols + col.x / map_stride];
            if (!cooling) pixel.peak_mpa = std::max(pixel.peak_mpa, float(col.peak_mpa));
            if (col.supported)
                pixel.peak_pull_n = std::max(pixel.peak_pull_n, float(cooling ? col.peak_cooldown_n : std::max(0., col.pull_n)));
        }
    }

    // A peak on one tiny fragment depends on the grid origin. Also report
    // a contact-area percentile and preserve the XY distribution where an
    // opaque roof hides the contact beads in 3-D.
    void summarize_sections()
    {
        if (!trial) {
            for (auto *field : {&result.peak_stress, &result.printing_curl, &result.cooling_curl, &result.support_curl})
                if (field->value >= 0.) field->footprint.assign(size_t(result.map_cols) * result.map_rows, -1.f);
        }
        std::vector<std::pair<float, double>> contacts;
        double total = 0.;
        for (const auto &item : columns) {
            const Column &col = item.second;
            const auto pixel = (col.y / map_stride) * result.map_cols + col.x / map_stride;
            const auto update = [pixel](Result::Peak &field, float value) {
                if (!field.footprint.empty())
                    field.footprint[pixel] = std::max(field.footprint[pixel], value);
            };
            for (const Band &b : col.bands) {
                if (!trial) {
                    for (const auto &m : b.orientation) update(result.peak_stress, m.peak_stress);
                    update(result.printing_curl, b.print_curl);
                    update(result.cooling_curl, b.cool_curl);
                    update(result.support_curl, b.support_curl);
                    for (size_t i : b.contact_moves)
                        result.support_curl_per_m[i] = std::max(result.support_curl_per_m[i], b.support_curl);
                }
                if (b.support_curl < 0.f) continue;
                const double area = std::min(b.contact_patch, b.area(limits.pitch_mm));
                if (area > 0.) {
                    contacts.emplace_back(b.support_curl, area);
                    total += area;
                }
            }
        }
        std::sort(contacts.begin(), contacts.end());
        double cumulative = 0.;
        for (const auto &[value, area] : contacts) {
            cumulative += area;
            if (cumulative >= .9 * total) {
                result.support_p90_per_m = value;
                break;
            }
        }
    }

    Observation observe(unsigned layer, double plate, double chamber, bool cooling)
    {
        Observation obs;
        obs.layer = layer;
        obs.time_s = elapsed;
        obs.height_mm = height;
        obs.bed_c = plate;
        obs.chamber_c = chamber;
        for (auto &item : columns) integrate(item.second, obs, cooling);
        reactions();
        for (auto &item : columns) {
            Column &col = item.second;
            if (!col.supported) continue;
            obs.has_bed_load = true;
            if (cooling) col.peak_cooldown_n = std::max(col.peak_cooldown_n, col.pull_n);
            if (col.pull_n > obs.peak_pull_n) {
                obs.peak_pull_n = col.pull_n;
                obs.x_mm = origin_x + (col.x + .5) * limits.pitch_mm;
                obs.y_mm = origin_y + (col.y + .5) * limits.pitch_mm;
            }
        }
        return obs;
    }

    // Revisit the polyline after the time step rather than retaining a
    // second copy of the toolpath or a list of all its grid intersections.
    void sample(size_t i, const Eigen::Vector3f &start, const Move &move, bool cooling)
    {
        const auto &material = *slots[move.extruder_id].material;
        traverse(start, move, [&](int x, int y, double, double, double, double z, double) {
            const auto *col = find(x, y, auxiliary_road(move.extrusion_role));
            if (!col) return;
            const int index = int(z / active_step);
            // A roof above a cavity must not inherit a separate foot's
            // reaction just because it occupies the same projected cell.
            const auto &stack = col->bands;
            auto b = std::lower_bound(stack.begin(), stack.end(), index,
                                      [](const Band &a, int j) { return a.last_index < j; });
            while (b != stack.end() && b->index <= index && b->high < z) ++b;
            if (b == stack.end() || b->index > index || b->low > z) return;
            const bool supported = col->supported && size_t(b - stack.begin()) < col->attached_runs;
            if (cooling) {
                result.printing_curl_per_m[i] = std::max(result.printing_curl_per_m[i], b->print_curl);
                for (const auto &m : b->orientation)
                    if (m.material == &material)
                        result.peak_stress_mpa[i] = std::max(result.peak_stress_mpa[i], m.peak_stress);
                if (env.elapsed > 0.)
                    result.cooling_curl_per_m[i] = std::max(result.cooling_curl_per_m[i], b->cool_curl);
                if (env.elapsed > 0. && supported)
                    result.cooldown_pull_n[i] = std::max(result.cooldown_pull_n[i], float(col->peak_cooldown_n));
                return;
            }
            if (supported)
                result.pull_n[i] = std::max(result.pull_n[i], float(std::max(0., col->pull_n)));
            result.stress_mpa[i] = std::max(result.stress_mpa[i], float(restrained_stress(material, b->temp)));
        });
    }

    template<class Callback>
    void each(size_t begin, size_t end, Eigen::Vector3f start, Callback visit, bool count_paths = false)
    {
        for (size_t i = begin; i < end; ++i) {
            if (i % 4096 == 0 && checkpoint) checkpoint();
            const Move &move = gcode.moves[i];
            if (move.internal_only || move.type == EMoveType::Seam) continue;
            if (move.deposition_vertical_extrusion) result.partial = true;
            // A rounded arc endpoint may be followed by an E-only residual
            // at the same XY. It has no in-plane direction or gauge length;
            // dividing its volume by a roundoff-sized chord is unphysical.
            const bool model = deposition(move);
            if (model && (!move.position.allFinite() || !start.allFinite())) throw MissingInput{};
            if (model && (move.position - start).template head<2>().squaredNorm() > 1.e-8f) {
                if (count_paths) ++result.eligible_paths;
                if (move.extruder_id < slots.size() && slots[move.extruder_id].material)
                    visit(i, start, move);
                else
                    result.partial = true;
            }
            start = move.position;
        }
    }

    // Center the grid on the model, not on the machine origin. Translating
    // the entire plate should not resample a different part of every bead.
    bool locate_grid()
    {
        Eigen::Vector2f lo = Eigen::Vector2f::Constant(std::numeric_limits<float>::max());
        Eigen::Vector2f hi = -lo;
        each(0, gcode.moves.size(), Eigen::Vector3f::Zero(),
             [&](size_t, const Eigen::Vector3f &from, const Move &move) {
            lo = lo.cwiseMin(from.head<2>()).cwiseMin(move.position.template head<2>());
            hi = hi.cwiseMax(from.head<2>()).cwiseMax(move.position.template head<2>());
        }, true);
        if (lo.x() > hi.x()) return false;
        if (!lo.allFinite() || !hi.allFinite() || lo.minCoeff() < -1.e6 || hi.maxCoeff() > 1.e6)
            throw MissingInput{};
        const auto cells = [&](double span) {
            return std::max(1, int(std::ceil((span - .00001) / limits.pitch_mm)));
        };
        nx = cells(double(hi.x()) - lo.x());
        ny = cells(double(hi.y()) - lo.y());
        origin_x = (double(hi.x()) + lo.x() - nx * limits.pitch_mm) * .5;
        origin_y = (double(hi.y()) + lo.y() - ny * limits.pitch_mm) * .5;
        // Limit the footprint history to 16 MB and the immediate-mode
        // drawing to 6400 quads. Coarsening here never changes the solve.
        size_t frames = 2;
        for (size_t i = 1; i < gcode.moves.size(); ++i)
            if (gcode.moves[i].layer_id != gcode.moves[i - 1].layer_id) ++frames;
        if (frames > 20001) throw BudgetExceeded{};
        const size_t pixels = std::min<size_t>(6400, 2000000 / frames);
        result.map_x_mm = origin_x;
        result.map_y_mm = origin_y;
        while (true) {
            result.map_cols = (nx + map_stride - 1) / map_stride;
            result.map_rows = (ny + map_stride - 1) / map_stride;
            if (size_t(result.map_cols) * result.map_rows <= pixels) break;
            ++map_stride;
        }
        result.map_pitch_mm = map_stride * limits.pitch_mm;
        return true;
    }

    double move_seconds(const Move &move, const Eigen::Vector3f &previous)
    {
        double dt = move.time[0];
        if (!(dt >= 0. && std::isfinite(dt))) throw MissingInput{};
        if (dt == 0. && (move.type == EMoveType::Travel || move.type == EMoveType::Extrude) &&
            move.feedrate > 0.) {
            dt = double((move.position - previous).norm()) / move.feedrate;
            if (dt > 0.) result.estimated_timing = true;
        }
        return dt;
    }

    // Integrate the duration of the moving fan footprint at each exposed
    // cell centre. A long TPU pass can cool nearby ASA; a short bridge does
    // not expose the entire layer to its fan setting for the rest of the job.
    void expose(size_t begin, size_t end, Eigen::Vector3f from, double start_s, double stop_s)
    {
        if (columns.empty() || start_s >= stop_s) return;
        const double p = limits.pitch_mm, r = env.fan_radius;
        double elapsed_s = 0.;
        for (size_t i = begin; i < end && elapsed_s < stop_s; ++i) {
            if (i % 4096 == 0 && checkpoint) checkpoint();
            const auto &move = gcode.moves[i];
            if (move.internal_only || move.type == EMoveType::Seam) continue;
            const auto first = from;
            const double dt = move_seconds(move, first), t = elapsed_s;
            from = move.position;
            elapsed_s += dt;
            if (dt <= 0. || elapsed_s <= start_s || move.type != EMoveType::Extrude || move.fan_speed <= 0. ||
                !deposition(move)) continue;
            if (!std::isfinite(move.fan_speed) || !first.allFinite() || !from.allFinite()) throw MissingInput{};
            const Eigen::Vector3d a = first.template cast<double>();
            const Eigen::Vector3d d = from.template cast<double>() - a;
            const double len2 = d.squaredNorm();
            if (len2 < 1.e-8) continue;
            if (len2 > 1.e8 || a.cwiseAbs().maxCoeff() > 1.e6) throw MissingInput{};
            const double low = std::max(0., (start_s - t) / dt), high = std::min(1., (stop_s - t) / dt);
            const double y0 = a.y() + low * d.y(), y1 = a.y() + high * d.y();
            const int bottom = std::max(0, int(std::floor((std::min(y0, y1) - r - origin_y) / p)));
            const int top = std::min(ny - 1, int(std::floor((std::max(y0, y1) + r - origin_y) / p)));
            for (int row = bottom; row <= top; ++row) {
                // Clip to this row before checking X so long diagonals do
                // work proportional to the swept area, not the bounding box.
                const double dy = origin_y + (row + .5) * p - a.y();
                double left = low, right = high;
                if (d.y() != 0.) {
                    const double offset = dy / d.y(), span = r / std::abs(d.y());
                    left = std::max(left, offset - span);
                    right = std::min(right, offset + span);
                    if (left >= right) continue;
                }
                const double x0 = a.x() + left * d.x(), x1 = a.x() + right * d.x();
                const int lo = std::max(0, int(std::floor((std::min(x0, x1) - r - origin_x) / p)));
                const int hi = std::min(nx - 1, int(std::floor((std::max(x0, x1) + r - origin_x) / p)));
                for (int x = lo; x <= hi; ++x)
                for (bool auxiliary : {false, true}) {
                    if (auxiliary && !has_auxiliary) break;
                    if (++fan_checks > limits.max_fan_checks) throw BudgetExceeded{};
                    if (fan_checks % 4096 == 0 && checkpoint) checkpoint();
                    auto *col = find(x, row, auxiliary);
                    if (!col) continue;
                    const Eigen::Vector3d v(origin_x + (x + .5) * p - a.x(), dy, col->bands.back().high - a.z());
                    const double mid = v.dot(d) / len2;
                    const double radial2 = r * r - (v - mid * d).squaredNorm();
                    if (radial2 <= 0.) continue;
                    const double half = std::sqrt(radial2 / len2);
                    const double time = dt * (std::min(high, mid + half) - std::max(low, mid - half));
                    if (time <= 0.) continue;
                    col->fan_seconds += time * std::min(1., move.fan_speed / 100.);
                    result.used_part_fan = true;
                }
            }
        }
    }

    // A single deposition instant misses the difference between a long
    // sweep and alternating bands. Resolve pauses, material changes and dense
    // courses in G-code order, retaining one set of samples per layer.
    void layer(size_t begin, size_t end, Eigen::Vector3f &previous)
    {
        const unsigned id = gcode.moves[begin].layer_id;
        if (id == std::numeric_limits<unsigned>::max()) throw MissingInput{};
        const auto start = previous;
        double nominal_z = 0.;
        size_t next = begin;
        const size_t detail_limit = limits.max_band_steps / 8;
        const auto can_split = [&] {
            return detail_work < detail_limit && bands <= (detail_limit - detail_work) / 2;
        };
        if (end - begin > 1 && can_split()) {
            // Keep at most six windows, even with many alternating tools.
            // Prefer the longest waits; a support pass before a tool change
            // must not age a model bead that hasn't been deposited yet.
            struct Cut { size_t index = 0; double wait = 0.; };
            std::array<Cut, 5> cuts{};
            size_t count = 0, previous_end = begin;
            // Use projected bead area rather than G-code line count. The
            // time to diffuse across a band is approximately h²/(2 alpha).
            double area = 0., periods = 0.;
            const auto rate = [&](const Move &move) {
                const Material &m = *slots[move.extruder_id].material;
                return 2. * m.conductivity / (m.capacity * active_step * active_step);
            };
            each(begin, end, start, [&](size_t i, const Eigen::Vector3f &from, const Move &move) {
                if (previous_end > begin) {
                    const auto &prior = gcode.moves[previous_end - 1];
                    double wait = 0.;
                    auto position = prior.position;
                    for (size_t j = previous_end; j < i; ++j) {
                        if (j % 4096 == 0 && checkpoint) checkpoint();
                        const auto &gap = gcode.moves[j];
                        if (gap.internal_only || gap.type == EMoveType::Seam) continue;
                        wait += move_seconds(gap, position);
                        position = gap.position;
                    }
                    if (prior.extruder_id != move.extruder_id || wait * rate(prior) >= 1. ||
                        auxiliary_road(prior.extrusion_role) != auxiliary_road(move.extrusion_role)) {
                        if (count < cuts.size())
                            cuts[count++] = {previous_end, wait};
                        else {
                            auto shortest = std::min_element(cuts.begin(), cuts.end(),
                                                             [](const Cut &a, const Cut &b) { return a.wait < b.wait; });
                            if (wait >= shortest->wait) *shortest = {previous_end, wait};
                        }
                    }
                }
                previous_end = i + 1;
                if (move.extrusion_role == erSolidInfill || move.extrusion_role == erInternalBridgeInfill)
                    area += (move.position - from).template head<2>().norm() * bead_section(move).width;
                periods += move_seconds(move, from) * rate(move);
            });
            if (count < cuts.size() && area >= 16. * limits.pitch_mm * limits.pitch_mm && periods > 1. && std::isfinite(periods)) {
                const unsigned windows = std::min(double(cuts.size() - count + 1), std::ceil(periods));
                const double interval = periods / windows;
                unsigned boundary = 1;
                double at = 0.;
                previous_end = begin;
                each(begin, end, start, [&](size_t i, const Eigen::Vector3f &from, const Move &move) {
                    if (boundary < windows && at >= boundary * interval) {
                        cuts[count++].index = previous_end;
                        do { ++boundary; } while (boundary < windows && at >= boundary * interval);
                    }
                    previous_end = i + 1;
                    at += move_seconds(move, from) * rate(move);
                });
            }
            std::sort(cuts.begin(), cuts.begin() + count, [](const Cut &a, const Cut &b) { return a.index < b.index; });
            for (size_t i = 0; i < count && can_split(); ++i) {
                if (cuts[i].index == next) continue;
                const size_t cost = work;
                window(next, cuts[i].index, previous, nominal_z);
                detail_work += work - cost;
                next = cuts[i].index;
            }
        }
        window(next, end, previous, nominal_z);
        if (columns.empty()) return;
        auto obs = observe(id + 1, bed, air, false);
        obs.first_move = begin;
        if (nominal_z > 0.) obs.height_mm = nominal_z;
        if ((!result.peak.has_bed_load && (result.layers.empty() || obs.has_bed_load)) || obs.peak_pull_n > result.peak.peak_pull_n)
            result.peak = obs;
        if (!trial) project(obs, false);
        result.layers.push_back(std::move(obs));
        if (trial) return;
        each(begin, end, start, [&](size_t i, const Eigen::Vector3f &from, const Move &move) {
            sample(i, from, move, false);
            if (result.stress_mpa[i] >= 0.f) ++result.sampled_paths;
        });
    }

    void window(size_t begin, size_t end, Eigen::Vector3f &previous, double &nominal_z)
    {
        const unsigned id = gcode.moves[begin].layer_id;
        double duration = 0.;
        double first_start = -1., last_end = 0.;
        // Time integrals before, during and after model deposition. A late
        // support change cannot retroactively cool a whole layer.
        struct Exposure { double plate = 0., chamber = 0., fan = 0.; };
        Exposure total, leading, last;
        bool part_fan = false;
        const auto start = previous;
        for (size_t i = begin; i < end; ++i) {
            if (i % 4096 == 0 && checkpoint) checkpoint();
            const auto &move = gcode.moves[i];
            if (move.internal_only || move.type == EMoveType::Seam) continue;
            const double dt = move_seconds(move, previous);
            part_fan |= env.fan_radius > 0. && move.type == EMoveType::Extrude && move.fan_speed > 0. && dt > 0.;
            duration += dt;
            previous = move.position;
            const auto *targets = move.temperature_targets_id < gcode.temperature_targets.size() ?
                                  &gcode.temperature_targets[move.temperature_targets_id] : nullptr;
            const auto prior = total;
            if (targets) {
                const double fan = env.circulation(*targets);
                double dock = 0.;
                if (env.dock) {
                    if (!targets->dock_cooldown_s) {
                        dock_remaining_s = 0.;
                        timed_dock_known = false;
                    } else if (targets->dock_park_id != last_park_id) {
                        // Assume that a commanded P0 parked a tool. A T
                        // command alone may just select the current tool.
                        timed_dock_known = true;
                        dock_remaining_s = targets->dock_cooldown_s;
                    }
                    last_park_id = targets->dock_park_id;
                    dock = std::min(dt, dock_remaining_s);
                    dock_remaining_s -= dock;
                    result.timed_dock_s += dock;
                    if (targets->dock_pwm_unknown && !timed_dock_known && dt > 0.) result.unknown_dock_duty = true;
                }
                total.fan += dock + (dt - dock) * fan;
            }
            const bool model = deposition(move) && move.extruder_id < slots.size() && slots[move.extruder_id].material;
            if (model && (!auxiliary_road(move.extrusion_role) || bed <= 0.)) {
                const auto &slot = slots[move.extruder_id];
                bed = id == 0 && slot.first_bed > 0. ? slot.first_bed : slot.bed;
                air = slot.air;
            }
            // M191 can be a minimum wait, not the operating target. An
            // explicit target during support or TPU deposition still affects
            // nearby model material. A heater-off command during deposition
            // invalidates the heated-bed scenario, unlike a final shutdown.
            if (targets && move.type == EMoveType::Extrude) {
                if (targets->bed && (*targets->bed > 0.f || deposition(move))) bed = *targets->bed;
                if (targets->chamber) air = *targets->chamber;
            }
            if (trial && trial->chamber_c) air = *trial->chamber_c;
            if (model || !columns.empty() || first_start >= 0.) {
                if (!(bed > 0. && bed <= 200. && air >= 0. && air <= 150.)) throw MissingInput{};
                result.estimated_chamber |= air <= 0.;
                if (air <= 0.) air = env.room;
            }
            total.plate += dt * bed;
            total.chamber += dt * air;
            if (!model) continue;
            if (first_start < 0.) {
                first_start = duration - dt;
                leading = prior;
            }
            last_end = duration;
            last = total;
            if (move.print_z > 0.f && std::isfinite(move.print_z)) nominal_z = move.print_z;
        }
        if (!std::isfinite(duration + total.fan + total.plate + total.chamber)) throw MissingInput{};
        result.used_circulation |= total.fan > 0. && env.forced > env.convection;
        // Approximate deposition at the midpoint of each model window. A
        // chamber wait or brim before the first road cannot cool that road.
        const double before = first_start < 0. ? duration * .5 : .5 * (first_start + last_end);
        if (first_start < 0.) last = total;
        const Exposure initial{.5 * (leading.plate + last.plate), .5 * (leading.chamber + last.chamber),
                               .5 * (leading.fan + last.fan)};
        if (part_fan) expose(begin, end, start, 0., before);
        if (before > 0.) {
            advance(before, initial.plate / before, initial.chamber / before, std::clamp(initial.fan / before, 0., 1.));
            if (first_start >= 0. && !columns.empty()) {
                auto prior = observe(id + 1, initial.plate / before, initial.chamber / before, false);
                if (prior.has_bed_load && (!result.peak.has_bed_load || prior.peak_pull_n > result.peak.peak_pull_n))
                    result.peak = std::move(prior);
            }
        }
        each(begin, end, start, [&](size_t i, const Eigen::Vector3f &from, const Move &move) {
            deposit(i, from, move, slots[move.extruder_id]);
        });
        if (!columns.empty() && duration == 0.)
            result.estimated_timing = true;
        if (part_fan) expose(begin, end, start, before, duration);
        const double after = duration - before;
        if (after > 0.)
            advance(after, (total.plate - initial.plate) / after, (total.chamber - initial.chamber) / after,
                    std::clamp((total.fan - initial.fan) / after, 0., 1.));
        else {
            // Even without a thermal step, the layer-end observation scans
            // every band. Marker-only layers must not bypass the work limit.
            if (bands > limits.max_band_steps - work) throw BudgetExceeded{};
            work += bands;
        }
    }

    static constexpr int cooling_steps = 16;

    Observation cooling_curve(double half_time, bool record, const Progress &progress)
    {
        const auto &last = result.layers.back();
        Observation peak = last;
        // Quadratic time spacing resolves the steep initial transient while
        // bounding work even when a user asks for several hours of cooling.
        double start = 0.;
        for (int n = 1; n <= cooling_steps; ++n) {
            const double end = env.elapsed * double(n * n) / (cooling_steps * cooling_steps);
            const double t = .5 * (start + end);
            const double plate = decay(bed, env.room, t, env.bed_half_time);
            const double chamber = decay(air, env.room, t, half_time);
            // Both cooling scenarios start from the same outstanding timer.
            const double dock = std::clamp((dock_remaining_s - start) / (end - start), 0., 1.);
            advance(end - start, plate, chamber, dock);
            const auto obs = observe(last.layer, decay(bed, env.room, end, env.bed_half_time),
                                     decay(air, env.room, end, half_time), record);
            if (obs.peak_pull_n > peak.peak_pull_n) peak = obs;
            if (progress) {
                const int start_percent = record ? 89 : 80;
                progress(start_percent + 9 * n / cooling_steps);
            }
            start = end;
        }
        return peak;
    }

    void cooldown(const Progress &progress)
    {
        result.cooldown_minutes = env.elapsed / 60.;
        result.cooldown_final_air_c = decay(air, env.room, env.elapsed, env.air_half_time);
        result.cooldown_final_bed_c = decay(bed, env.room, env.elapsed, env.bed_half_time);
        result.cooldown = result.layers.back();
        if (env.elapsed == 0.) return;
        printing = false;
        // The final layer is the initial condition of the cooldown peak.
        observe(result.layers.back().layer, bed, air, true);
        for (auto &item : columns) item.second.peak_cooldown_n = std::max(0., item.second.pull_n);
        if (!trial && air > env.room && env.air_half_time > 0. && env.air_half_time < 240. * 60. &&
            bands <= (limits.max_band_steps - work) / (2 * cooling_steps)) {
            // Column membership is fixed after the last layer. Only the
            // thermal state needs restoring; each solve rebuilds its loads.
            std::vector<double> temperatures;
            temperatures.reserve(bands);
            for (const auto &item : columns)
                for (const auto &band : item.second.bands) temperatures.push_back(band.temp);
            result.slower_half_time_minutes = std::min(240., env.air_half_time / 30.);
            result.slower_cooldown = cooling_curve(result.slower_half_time_minutes * 60., false, progress);
            size_t i = 0;
            for (auto &item : columns)
                for (auto &band : item.second.bands) band.temp = temperatures[i++];
            elapsed = result.layers.back().time_s;
        }
        result.cooldown = cooling_curve(env.air_half_time, true, progress);
        if (trial) return;
        if (progress) progress(99);
        project(result.cooldown, true);
    }

    Result run(const Progress &progress)
    {
        if (checkpoint) checkpoint();
        if (gcode.belt_tilt_angle != 0. || !(limits.pitch_mm >= 1. && limits.pitch_mm <= 30.) ||
            !(limits.band_mm >= .1 && limits.band_mm <= 10.)) throw MissingInput{};
        grouping = int(std::ceil(limits.band_mm / .2));
        active_step = limits.band_mm / grouping;
        if (std::none_of(slots.begin(), slots.end(), [](const auto &s) { return s.material != nullptr; }))
            return {};
        const size_t count = gcode.moves.size();
        if (count > limits.max_moves) throw BudgetExceeded{};
        if (!locate_grid()) return {};
        result.source_moves = count;
        if (!trial) {
            result.stress_mpa.assign(count, -1.f);
            result.pull_n.assign(count, -1.f);
            result.peak_stress_mpa.assign(count, -1.f);
            result.printing_curl_per_m.assign(count, -1.f);
            result.support_curl_per_m.assign(count, -1.f);
            if (env.elapsed > 0.) {
                result.cooldown_pull_n.assign(count, -1.f);
                result.cooling_curl_per_m.assign(count, -1.f);
            }
        }
        Eigen::Vector3f previous = Eigen::Vector3f::Zero();
        for (size_t begin = 0; begin < count;) {
            size_t end = begin + 1;
            while (end < count && gcode.moves[end].layer_id == gcode.moves[begin].layer_id) ++end;
            if (result.layers.size() >= 20000) throw BudgetExceeded{};
            layer(begin, end, previous);
            if (progress) progress(int(80. * end / count));
            begin = end;
        }
        if (result.layers.empty()) return {};
        if (elapsed <= 0.) throw MissingInput{};
        cooldown(progress);
        summarize_sections();
        if (!trial)
            each(0, count, Eigen::Vector3f::Zero(),
                 [&](size_t i, const Eigen::Vector3f &from, const Move &move) { sample(i, from, move, true); });
        result.state = Result::State::Ready;
        return std::move(result);
    }
};

template<class Source>
Result solve(const Source &gcode, const DynamicPrintConfig &config, const Limits &limits,
             const std::function<void()> &checkpoint, const Progress &progress = {},
             const std::optional<CoolingTrial> &trial = {})
{
    Result result;
    try {
        return Solver<Source>(gcode, config, limits, checkpoint, trial).run(progress);
    } catch (const MissingInput &) {
        result.state = Result::State::MissingInput;
    } catch (const BudgetExceeded &) {
        result.state = Result::State::BudgetExceeded;
    } catch (const std::bad_alloc &) {
        result.state = Result::State::BudgetExceeded;
    }
    return result;
}

struct PreviewSource {
    struct Move {
        Eigen::Vector3f position;
        Bead section;
        float mm3_per_mm, temperature, fan_speed, feedrate, print_z;
        std::array<float, 1> time;
        unsigned layer_id, temperature_targets_id;
        EMoveType type;
        ExtrusionRole extrusion_role;
        unsigned char extruder_id;
        bool internal_only, deposition_vertical_extrusion;
        friend Bead bead_section(const Move &move) { return move.section; }
    };
    struct Targets {
        std::optional<float> bed, chamber;
        float fan_p2, fan_p3, fan_p6;
        bool dock_pwm_unknown;
        unsigned dock_cooldown_s, dock_park_id;
    };
    std::vector<Move> moves;
    std::vector<Targets> temperature_targets;
    float belt_tilt_angle;
};
} // namespace

const Observation *Result::layer_at_move(std::size_t index) const
{
    if (index >= source_moves) return nullptr;
    const auto next = std::upper_bound(layers.begin(), layers.end(), index,
                                       [](std::size_t i, const Observation &obs) { return i < obs.first_move; });
    return next == layers.begin() ? nullptr : &*(next - 1);
}

Result analyze(const GCodeProcessorResult &gcode, const DynamicPrintConfig &config, const Limits &limits,
               const std::function<void()> &checkpoint)
{
    return solve(gcode, config, limits, checkpoint);
}

PreviewTask prepare_preview(const GCodeProcessorResult &gcode, const DynamicPrintConfig &config,
                            const Limits &limits, const std::optional<CoolingTrial> &trial)
{
    const auto *types = config.option<ConfigOptionStrings>("filament_type");
    if (!types || std::none_of(types->values.begin(), types->values.end(),
                               [](const auto &type) { return reference_material(type) != nullptr; }))
        return [](const auto &, const auto &) { return Result{}; };
    if (gcode.moves.size() > limits.max_moves || gcode.temperature_targets.size() > limits.max_moves)
        return [](const auto &, const auto &) {
            Result result;
            result.state = Result::State::BudgetExceeded;
            return result;
        };
    auto source = std::make_shared<PreviewSource>();
    source->belt_tilt_angle = gcode.belt_tilt_angle;
    source->moves.reserve(gcode.moves.size());
    for (const auto &m : gcode.moves)
        source->moves.push_back({m.position, bead_section(m), m.mm3_per_mm, m.temperature, m.fan_speed,
                                 m.feedrate, m.print_z, {m.time[0]}, m.layer_id, m.temperature_targets_id,
                                 m.type, m.extrusion_role, m.extruder_id, m.internal_only, m.deposition_vertical_extrusion});
    source->temperature_targets.reserve(gcode.temperature_targets.size());
    for (const auto &t : gcode.temperature_targets)
        source->temperature_targets.push_back({t.bed, t.chamber, t.fan_p2, t.fan_p3, t.fan_p6, t.dock_pwm_unknown,
                                               t.dock_cooldown_s, t.dock_park_id});
    return [source, config, limits, trial](const auto &check, const auto &progress) {
        return solve(*source, config, limits, check, progress, trial);
    };
}

} // namespace Slic3r::ThermalCurl
