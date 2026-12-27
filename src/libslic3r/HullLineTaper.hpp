#pragma once

#include "Config.hpp"
#include "PrintConfig.hpp"

namespace Slic3r {

// Shared by the process editor and perimeter generation. Use the effective
// strategy, since a preset can ignore stored custom relief dimensions.
inline bool hull_line_taper_has_overlap(const ConfigOptionResolver &config)
{
    const auto *strategy = config.option("localized_shrinkage_strategy");
    const auto *walls = config.option<ConfigOptionInt>("wall_loops");
    const auto *overlap = config.option<ConfigOptionPercent>("infill_wall_overlap");
    if (!strategy || !walls || walls->value <= 0 || !overlap || overlap->value <= 0.)
        return false;
    const auto mode = static_cast<LocalizedShrinkageStrategy>(strategy->getInt());
    if (mode == LocalizedShrinkageStrategy::Disabled || mode == LocalizedShrinkageStrategy::StrengthPreserving)
        return false;
    const auto *gap = config.option<ConfigOptionFloat>("localized_shrinkage_infill_wall_gap");
    const auto *width = config.option<ConfigOptionFloat>("localized_shrinkage_section_width");
    const auto *pitch = config.option<ConfigOptionFloat>("localized_shrinkage_section_spacing");
    const auto *diameter = config.option<ConfigOptionFloat>("localized_shrinkage_perforation_diameter");
    const auto *spacing = config.option<ConfigOptionFloat>("localized_shrinkage_perforation_spacing");
    return gap && width && pitch && diameter && spacing &&
           localized_shrinkage_wall_relief(mode, gap->value) <= 0. &&
           (localized_shrinkage_section_width(mode, width->value) <= 0. ||
            localized_shrinkage_section_spacing(mode, pitch->value) <= 0.) &&
           (localized_shrinkage_perforation_diameter(mode, diameter->value) <= 0. ||
            localized_shrinkage_perforation_spacing(mode, spacing->value) <= 0.);
}

inline bool hull_line_taper_available(const ConfigOptionResolver &config)
{
    const auto *buried = config.option<ConfigOptionBool>("buried_top_relief");
    return buried && !buried->value && hull_line_taper_has_overlap(config);
}

} // namespace Slic3r
