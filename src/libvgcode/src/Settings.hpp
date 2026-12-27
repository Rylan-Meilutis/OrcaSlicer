///|/ Copyright (c) Prusa Research 2023 Enrico Turri @enricoturri1966, Pavel Mikuš @Godrak
///|/
///|/ libvgcode is released under the terms of the AGPLv3 or higher
///|/
#ifndef VGCODE_SETTINGS_HPP
#define VGCODE_SETTINGS_HPP

#include "../include/Types.hpp"
#include "../include/PathVertex.hpp"
#include <bitset>
#include "Utils.hpp"

#include <array>
#include <cstddef>
#include <map>

namespace libvgcode {

struct Settings
{
        // PathVertex stores a uint8_t logical filament id, not a physical tool.
        std::bitset<256> hidden_filaments;
		//
	  // Visualization parameters
		//
		EViewType view_type{ EViewType::FeatureType };
		// Orca: Default to angles; retain the percentage toggle across view switches and data reloads.
		bool overhang_percentage{ false };
		bool overhang_logarithmic{ false };
		bool hide_overhang_supports{ false };

		bool role_drawn(EGCodeExtrusionRole role) const
		{
			if (view_type == EViewType::Overhang && hide_overhang_supports && is_support(role))
				return false;
			return extrusion_roles_visibility[std::size_t(role)];
		}

		ETimeMode time_mode{ ETimeMode::Normal };
		bool top_layer_only_view_range{ false };
		// ORCA: when enabled, every layer the layer slider is not scrubbed to is rendered
		// darkened (keeping its color) while showing less than the full print
		bool dim_previous_layers{ false };
		// ORCA: how bright those darkened layers are rendered, 1.0 = unchanged, 0.0 = black
		float dim_previous_layers_brightness{ 0.4f };
		// ORCA: when disabled, the filaments are drawn opaque whatever their color's opacity
		bool translucent_filaments{ true };
		bool spiral_vase_mode{ false };
		// what the reduced set holds and whether it is drawn. Ignored on the OpenGL ES path.
		EReducedDetailMode reduced_detail_mode{ EReducedDetailMode::Off };
		// whether the shell mode may hide the infill roles: false when the profile leaves them on the surface
		bool reduced_detail_hide_infill{ true };
		bool reduced_detail{ false };
		//
		// Required update flags
		//
		bool update_view_full_range{ true };
		bool update_enabled_entities{ true };
		bool update_colors{ true };

		//
		// Visibility maps
		//
		std::array<bool, std::size_t(EOptionType::COUNT)> options_visibility{
			    false, // Travels
				false, // Wipes
				false, // Retractions
				false, // Unretractions
				true,  // Seams
				false, // ToolChanges
				false, // ColorChanges
				false, // PausePrints
				false, // CustomGCodes
#if VGCODE_ENABLE_COG_AND_TOOL_MARKERS
				false, // CenterOfGravity
				true   // ToolMarker
#endif // VGCODE_ENABLE_COG_AND_TOOL_MARKERS
		};

		std::array<bool, std::size_t(EGCodeExtrusionRole::COUNT)> extrusion_roles_visibility{
				true, // None
				true, // Perimeter
				true, // ExternalPerimeter
				true, // OverhangPerimeter
				true, // InternalInfill
                true, // SolidInfill
				true, // TopSolidInfill
				true, // Ironing
				true, // BridgeInfill
				true, // GapFill
				true, // Skirt
				true, // SupportMaterial
				true, // SupportMaterialInterface
				true, // WipeTower
				true, // Custom
		        // ORCA
		        true, // BottomSurface
		        true, // InternalBridgeInfill
		        true, // Brim
		        true, // SupportTransition
		        true, // Mixed
		        true, // ArcOverhang
		        true, // ArcBridge
		        true, // NonplanarSurface
		        true, // NonplanarSupport
		        true, // StaggeredPerimeter
		        true, // NonplanarInfill
		        true, // SmoothOuterWall
		        true, // NonplanarInterlockingWall
		        true, // ShrinkageCompensation
                true, // LSeam
                true, // ScarfSeam
                true, // ZContouredTop
		};
    void set_view_type(EViewType type)
    {
        if (type != view_type) {
            // Legend filters belong to their view. Automatic view changes on
            // loading a new print must restore paths just like manual changes.
            // Reapplying the same view preserves its user's visibility choices.
            hidden_filaments.reset();
            extrusion_roles_visibility.fill(true);
            update_enabled_entities = true;
        }
        view_type = type;
        update_colors = true;
    }
};

// Role/filament filters affect drawing, not playback. In particular, hiding
// the only role on the top layer must not move the slider into an earlier
// layer and turn all the remaining roles into gray historical geometry.
inline bool is_timeline_visible(const PathVertex &vertex, const Settings &settings)
{
    if (vertex.type == EMoveType::Extrude) return true;
    const EOptionType option = move_type_to_option(vertex.type);
    return option < EOptionType::COUNT && settings.options_visibility[size_t(option)];
}

} // namespace libvgcode

#endif // VGCODE_SETTINGS_HPP
