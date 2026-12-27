#pragma once

#include "Config.hpp"
#include "PrintConfig.hpp"

#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace Slic3r {

// A named sheet is not a new firmware plate ID. Its base supplies the existing
// plate ID and per-filament temperatures, including each unsupported (0) slot.
struct BedSurface
{
    struct Material {
        int    offset_c = 0;
        double adhesion_j_m2 = 0.; // Optional measured interface work. Zero means unknown.
    };

    std::string name;
    BedType base = btDefault; // Inherit the project bed, including single-bed printers.
    WarpSurface reference = WarpSurface::Unspecified;
    std::set<std::string> printers; // Model IDs, independent of nozzle/preset. Empty = all.
    std::map<std::string, Material> materials;

    bool supports(const std::string &model) const { return printers.empty() || printers.count(model) != 0; }
    Material material(const std::string &type) const;
    std::string serialize() const;
    static std::optional<BedSurface> parse(const std::string &data);
    static std::vector<BedSurface> library(const std::string &data);
    static std::string serialize_library(const std::vector<BedSurface> &surfaces);
};

inline constexpr const char *bed_surface_key = "plate_surface_profile";
inline constexpr const char *bed_surface_work_key = "plate_surface_work";
std::string bed_surface_printer(const ConfigOptionResolver &config);
std::string bed_surface_snapshot(const ConfigOptionResolver &config);

// Only call on a private working copy. Resolves satin inheritance, applies the
// selected sheet once, and consumes its snapshot. On error, leave it intact so
// validation can report the problem without throwing inside background apply.
bool resolve_bed_surface(DynamicPrintConfig &config);

} // namespace Slic3r
