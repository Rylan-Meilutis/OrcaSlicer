#include "ProfileSourceManager.hpp"
#include "libslic3r/Semver.hpp"
#include <boost/optional/optional.hpp>
#include <iterator>
#include <boost/algorithm/string/case_conv.hpp>
#include <boost/algorithm/string/classification.hpp>
#include <boost/algorithm/string/constants.hpp>
#include <boost/algorithm/string/join.hpp>
#include <boost/algorithm/string/predicate.hpp>
#include <boost/algorithm/string/replace.hpp>
#include <boost/algorithm/string/split.hpp>
#include <boost/algorithm/string/trim.hpp>
#include <boost/filesystem/directory.hpp>
#include <boost/filesystem/operations.hpp>
#include <boost/filesystem/path.hpp>
#include <exception>
#include <initializer_list>
#include <ios>
#include <string>
#include <utility>
#include <vector>

#include "Http.hpp"
#include "libslic3r/AppConfig.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/Preset.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Utils.hpp"
#include "libslic3r_version.h"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cctype>
#include <cstring>
#include <ctime>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_map>

#include <boost/algorithm/string.hpp>
#include <boost/filesystem.hpp>
#include <boost/nowide/fstream.hpp>
#include <boost/property_tree/ini_parser.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/uuid/detail/sha1.hpp>
#include <miniz/miniz.h>
#include <nlohmann/json.hpp>

namespace fs = boost::filesystem;
using json = nlohmann::json;

namespace Slic3r {
namespace {

constexpr const char *CONFIG_KEY = "profile_sources";
constexpr const char *PROFILE_REVISION_PREFIX = "profiles-v1:";
constexpr size_t MAX_PROBE_ZIP = 32 * 1024 * 1024;
constexpr size_t MAX_PROBE_PROFILE = 8 * 1024 * 1024;
constexpr size_t MAX_PROBE_TOTAL = 64 * 1024 * 1024;
constexpr size_t MAX_PROBE_FILES = 50000;
constexpr size_t MAX_SYNC_BYTES = 512 * 1024 * 1024;

bool single_ini(const ProfileSource &source)
{
    return source.format == ProfileSource::Format::Prusa &&
        boost::iends_with(source.url.substr(0, source.url.find_first_of("?#")), ".ini");
}

std::string sanitize(std::string value)
{
    // A process locale change (for example when initializing a plugin) must
    // not turn one byte of a UTF-8 code point into part of a filename.
    for (char &ch : value)
        if (!(ch >= 'a' && ch <= 'z') && !(ch >= 'A' && ch <= 'Z') &&
            !(ch >= '0' && ch <= '9') && ch != '-' && ch != '_')
            ch = '_';
    while (value.find("__") != std::string::npos)
        boost::replace_all(value, "__", "_");
    boost::trim_if(value, boost::is_any_of("_"));
    return value.empty() ? "source" : value;
}

std::string http_cache_key(const std::string &headers)
{
    std::istringstream input(headers);
    std::string line;
    std::string value;
    while (std::getline(input, line)) {
        // Http reports all redirect responses, not just the final download.
        if (boost::istarts_with(line, "HTTP/"))
            value.clear();
        else if (boost::istarts_with(line, "ETag:"))
            value = boost::trim_copy(line.substr(5));
    }
    // Only a strong ETag can avoid a content probe. A changed tag, a weak
    // tag or a timestamp is never, by itself, a reason to offer an update.
    return value.size() >= 2 && value.front() == '"' && value.back() == '"' ? "http:" + value : std::string{};
}

bool cancelled(const ProfileSourceManager::CancelFn &cancel)
{
    return cancel && cancel();
}

std::string download(const std::string &url, std::string &error, std::string *revision,
                     const ProfileSourceManager::CancelFn &cancel, size_t limit = MAX_PROBE_ZIP, unsigned *http_status = nullptr)
{
    if (cancelled(cancel)) {
        error = "Profile source synchronization was cancelled.";
        return {};
    }
    std::string body;
    std::string headers;
    Http::get(url)
        .timeout_connect(15)
        .timeout_max(120)
        .size_limit(limit)
        .tls_verify(true)
        .on_header_callback([&](std::string response_headers) { headers = std::move(response_headers); })
        .on_complete([&](std::string response, unsigned status) {
            if (http_status)
                *http_status = status;
            if (status >= 200 && status < 300)
                body = std::move(response);
            else
                error = "HTTP " + std::to_string(status);
        })
        .on_error([&](std::string, std::string message, unsigned status) {
            if (http_status)
                *http_status = status;
            error = message.empty() ? "HTTP " + std::to_string(status) : std::move(message);
        })
        .on_progress([&](Http::Progress, bool &cancel_http) { cancel_http = cancelled(cancel); })
        .perform_sync();
    if (revision != nullptr)
        *revision = http_cache_key(headers);
    return body;
}

std::string remote_cache_key(const std::string &url, const ProfileSourceManager::CancelFn &cancel)
{
    std::string headers;
    bool success = false;
    Http::head(url)
        .timeout_connect(15)
        .timeout_max(30)
        .size_limit(64 * 1024)
        .tls_verify(true)
        .on_header_callback([&](std::string response_headers) { headers = std::move(response_headers); })
        .on_complete([&](std::string, unsigned status) { success = status == 200; })
        .on_progress([&](Http::Progress, bool &cancel_http) { cancel_http = cancelled(cancel); })
        .perform_sync();
    return success ? http_cache_key(headers) : std::string{};
}

std::string github_repository(const std::string &url)
{
    constexpr const char *prefix = "https://github.com/";
    if (!boost::starts_with(url, prefix) || boost::ends_with(boost::to_lower_copy(url), ".zip"))
        return {};
    std::string repository = url.substr(std::char_traits<char>::length(prefix));
    boost::trim_right_if(repository, boost::is_any_of("/"));
    if (boost::ends_with(repository, ".git"))
        repository.resize(repository.size() - 4);
    return std::count(repository.begin(), repository.end(), '/') == 1 ? repository : std::string{};
}

bool is_git_commit(const std::string &value)
{
    return value.size() == 40 && value.find_first_not_of("0123456789abcdefABCDEF") == std::string::npos;
}

std::string github_commit(const std::string &repository, bool native, std::string &error,
                          const ProfileSourceManager::CancelFn &cancel)
{
    // Cheap cache key, not proof of a profile change. The canonical tree
    // filter avoids re-reading a whole slicer repository on every code commit.
    const std::string body = download("https://api.github.com/repos/" + repository +
        (native ? "/commits?path=resources/profiles&per_page=1" : "/commits?per_page=1"), error, nullptr, cancel);
    if (!error.empty() || cancelled(cancel))
        return {};
    const json commits = json::parse(body, nullptr, false);
    if (native && commits.is_array() && commits.empty())
        return github_commit(repository, false, error, cancel); // Custom profile tree.
    if (!commits.is_array() || commits.empty() || !commits.front().contains("sha") ||
        !commits.front()["sha"].is_string() || !is_git_commit(commits.front()["sha"].get_ref<const std::string &>())) {
        error = "The profile source did not provide a profile revision.";
        return {};
    }
    return commits.front()["sha"].get<std::string>();
}

bool safe_archive_name(const std::string &name)
{
    const fs::path path(name);
    if (path.is_absolute())
        return false;
    for (const fs::path &part : path)
        if (part == "..")
            return false;
    return true;
}

bool extract_zip(const std::string &body, const fs::path &destination, std::string &error,
                 const ProfileSourceManager::CancelFn &cancel, bool direct)
{
    mz_zip_archive archive {};
    if (!mz_zip_reader_init_mem(&archive, body.data(), body.size(), 0)) {
        error = "The downloaded file is not a valid ZIP archive.";
        return false;
    }
    std::unique_ptr<mz_zip_archive, decltype(&mz_zip_reader_end)> close(&archive, mz_zip_reader_end);
    const mz_uint count = mz_zip_reader_get_num_files(&archive);
    if (direct && count > MAX_PROBE_FILES) {
        error = "The profile archive contains too many files.";
        return false;
    }
    size_t remaining = MAX_SYNC_BYTES;
    for (mz_uint i = 0; i < count; ++i) {
        if (cancelled(cancel)) {
            error = "Profile source synchronization was cancelled.";
            return false;
        }
        mz_zip_archive_file_stat stat {};
        if (!mz_zip_reader_file_stat(&archive, i, &stat) ||
            mz_zip_reader_get_filename(&archive, i, nullptr, 0) != std::strlen(stat.m_filename) + 1) {
            error = "The profile archive contains an invalid file entry.";
            return false;
        }
        const std::string name = stat.m_filename;
        if (!safe_archive_name(name)) {
            error = "The archive contains an unsafe path.";
            return false;
        }
        if (direct) {
            if (stat.m_uncomp_size > remaining) {
                error = "The expanded profile archive exceeds the download limit.";
                return false;
            }
            remaining -= static_cast<size_t>(stat.m_uncomp_size);
        }
        const fs::path output = destination / fs::path(name);
        if (mz_zip_reader_is_file_a_directory(&archive, i)) {
            fs::create_directories(output);
            continue;
        }
        fs::create_directories(output.parent_path());
        const std::string encoded_output = encode_path(output.string().c_str());
        if (!mz_zip_reader_extract_to_file(&archive, i, encoded_output.c_str(), 0)) {
            error = "Could not extract " + name;
            return false;
        }
    }
    return true;
}

std::string archive_url(std::string url)
{
    boost::trim_right_if(url, boost::is_any_of("/"));
    constexpr const char *github_prefix = "https://github.com/";
    if (boost::starts_with(url, github_prefix) && !boost::ends_with(url, ".zip")) {
        std::string repository = url.substr(std::char_traits<char>::length(github_prefix));
        boost::trim_right_if(repository, boost::is_any_of("/"));
        if (boost::ends_with(repository, ".git"))
            repository.resize(repository.size() - 4);
        // GitHub's zipball endpoint follows the repository's configured
        // default branch. Forks do not consistently use main or master.
        if (std::count(repository.begin(), repository.end(), '/') == 1)
            return "https://api.github.com/repos/" + repository + "/zipball";
    }
    return url;
}

using Section = std::map<std::string, std::string>;
using Sections = std::map<std::string, Section>;

Sections read_sections(const fs::path &path, std::string &error)
{
    boost::property_tree::ptree tree;
    try {
        boost::nowide::ifstream stream(path.string());
        boost::property_tree::read_ini(stream, tree);
    } catch (const std::exception &e) {
        error = e.what();
        return {};
    }
    Sections result;
    for (const auto &section : tree)
        for (const auto &item : section.second)
            result[section.first][item.first] = item.second.data();
    return result;
}

Section read_flat_ini(const fs::path &path)
{
    boost::nowide::ifstream stream(path.string());
    Section result;
    std::string line;
    bool saw_section = false;
    while (std::getline(stream, line)) {
        boost::trim(line);
        if (line.empty() || line.front() == '#' || line.front() == ';')
            continue;
        if (line.front() == '[') {
            saw_section = true;
            continue;
        }
        // A bundle is handled by read_sections(). Do not accidentally combine
        // all of its sections into one profile if its profile types are unsupported.
        if (saw_section)
            continue;
        const size_t separator = line.find('=');
        if (separator == std::string::npos)
            continue;
        std::string key = line.substr(0, separator);
        std::string value = line.substr(separator + 1);
        boost::trim(key);
        boost::trim(value);
        if (!key.empty())
            result[key] = value;
    }
    return result;
}

std::string detect_flat_type(const fs::path &path, const Section &input)
{
    if (auto explicit_type = input.find("ini_type"); explicit_type != input.end()) {
        const std::string value = boost::to_lower_copy(explicit_type->second);
        if (value == "print") return "print";
        if (value == "filament") return "filament";
        if (value == "printer" || value == "machine") return "printer";
    }
    for (fs::path parent = path.parent_path(); !parent.empty();) {
        const std::string directory = boost::to_lower_copy(parent.filename().string());
        if (directory == "print" || directory == "process") return "print";
        if (directory == "filament") return "filament";
        if (directory == "printer" || directory == "machine") return "printer";
        const fs::path next = parent.parent_path();
        if (next == parent)
            break;
        parent = next;
    }
    const auto count = [&](std::initializer_list<const char *> keys) {
        return std::count_if(keys.begin(), keys.end(), [&](const char *key) { return input.count(key) != 0; });
    };
    const size_t printer = count({"nozzle_diameter", "bed_shape", "gcode_flavor", "printer_technology",
                                  "max_print_height", "start_gcode"});
    const size_t filament = count({"filament_type", "filament_diameter", "temperature",
                                   "filament_max_volumetric_speed", "filament_colour"});
    const size_t print = count({"layer_height", "perimeters", "fill_density", "fill_pattern",
                                "perimeter_speed", "infill_speed"});
    const size_t best = std::max({printer, filament, print});
    if (best < 2)
        return {};
    return best == printer ? "printer" : best == filament ? "filament" : "print";
}

Section flatten(const std::string &name, const Sections &sections, std::set<std::string> &visiting,
                std::map<std::string, Section> &cache, size_t &skipped)
{
    if (auto found = cache.find(name); found != cache.end())
        return found->second;
    if (!visiting.insert(name).second) {
        ++skipped;
        return {};
    }
    Section result;
    auto found = sections.find(name);
    if (found == sections.end()) {
        visiting.erase(name);
        ++skipped;
        return result;
    }
    auto inherited = found->second.find("inherits");
    if (inherited != found->second.end()) {
        std::vector<std::string> parents;
        unescape_strings_cstyle(inherited->second, parents);
        for (const std::string &parent : parents) {
            const std::string prefix = name.substr(0, name.find(':') + 1);
            Section base = flatten(prefix + parent, sections, visiting, cache, skipped);
            result.insert(base.begin(), base.end());
        }
    }
    for (const auto &[key, value] : found->second)
        if (key != "inherits")
            result[key] = value;
    visiting.erase(name);
    return cache[name] = std::move(result);
}

const std::unordered_map<std::string, std::string> &key_map()
{
    // Translation coverage follows the GPLv3 SuperSlicer/PrusaSlicer to
    // OrcaSlicer converter by theophile, adapted here to Orca's live option
    // definitions so obsolete source fields are rejected safely.
    static const std::unordered_map<std::string, std::string> map {
        {"arc_fitting", "enable_arc_fitting"},
        {"perimeters", "wall_loops"},
        {"top_solid_layers", "top_shell_layers"},
        {"bottom_solid_layers", "bottom_shell_layers"},
        {"top_solid_min_thickness", "top_shell_thickness"},
        {"bottom_solid_min_thickness", "bottom_shell_thickness"},
        {"fill_density", "sparse_infill_density"},
        {"fill_pattern", "sparse_infill_pattern"},
        {"solid_fill_pattern", "internal_solid_infill_pattern"},
        {"top_fill_pattern", "top_surface_pattern"},
        {"bottom_fill_pattern", "bottom_surface_pattern"},
        {"perimeter_speed", "inner_wall_speed"},
        {"external_perimeter_speed", "outer_wall_speed"},
        {"small_perimeter_speed", "small_perimeter_speed"},
        {"infill_speed", "sparse_infill_speed"},
        {"solid_infill_speed", "internal_solid_infill_speed"},
        {"top_solid_infill_speed", "top_surface_speed"},
        {"gap_fill_speed", "gap_infill_speed"},
        {"support_material_speed", "support_speed"},
        {"support_material_interface_speed", "support_interface_speed"},
        {"bridge_speed_internal", "internal_bridge_speed"},
        {"first_layer_speed", "initial_layer_speed"},
        {"first_layer_infill_speed", "initial_layer_infill_speed"},
        {"extrusion_width", "line_width"},
        {"perimeter_extrusion_width", "inner_wall_line_width"},
        {"external_perimeter_extrusion_width", "outer_wall_line_width"},
        {"infill_extrusion_width", "sparse_infill_line_width"},
        {"solid_infill_extrusion_width", "internal_solid_infill_line_width"},
        {"top_infill_extrusion_width", "top_surface_line_width"},
        {"first_layer_extrusion_width", "initial_layer_line_width"},
        {"support_material_extrusion_width", "support_line_width"},
        {"skirts", "skirt_loops"},
        {"skirt_distance", "skirt_distance"},
        {"skirt_height", "skirt_height"},
        {"brim_separation", "brim_object_gap"},
        {"wipe_tower", "enable_prime_tower"},
        {"wipe_tower_width", "prime_tower_width"},
        {"wipe_tower_brim_width", "prime_tower_brim_width"},
        {"wipe_tower_no_sparse_layers", "wipe_tower_no_sparse_layers"},
        {"avoid_crossing_perimeters", "reduce_crossing_wall"},
        {"avoid_crossing_perimeters_max_detour", "max_travel_detour_distance"},
        {"only_retract_when_crossing_perimeters", "reduce_infill_retraction"},
        {"external_perimeters_first", "external_perimeters_first"},
        {"infill_first", "infill_first"},
        {"first_layer_height", "initial_layer_print_height"},
        {"first_layer_acceleration", "initial_layer_acceleration"},
        {"solid_infill_acceleration", "internal_solid_infill_acceleration"},
        {"top_solid_infill_acceleration", "top_surface_acceleration"},
        {"infill_acceleration", "sparse_infill_acceleration"},
        {"perimeter_acceleration", "inner_wall_acceleration"},
        {"external_perimeter_acceleration", "outer_wall_acceleration"},
        {"fill_angle", "infill_direction"},
        {"infill_overlap", "infill_wall_overlap"},
        {"solid_infill_below_area", "minimum_sparse_infill_area"},
        {"infill_every_layers", "infill_combination"},
        {"first_layer_size_compensation", "elefant_foot_compensation"},
        {"first_layer_size_compensation_layers", "elefant_foot_compensation_layers"},
        {"xy_size_compensation", "xy_contour_compensation"},
        {"xy_inner_size_compensation", "xy_hole_compensation"},
        {"output_filename_format", "filename_format"},
        {"complete_objects", "print_sequence"},
        {"perimeter_generator", "wall_generator"},
        {"overhangs", "detect_overhang_wall"},
        {"thin_walls", "detect_thin_wall"},
        {"extra_perimeters_odd_layers", "alternate_extra_wall"},
        {"extra_perimeters_on_overhangs", "extra_perimeters_on_overhangs"},
        {"extra_perimeters_overhangs", "extra_perimeters_on_overhangs"},
        {"only_one_perimeter_first_layer", "only_one_wall_first_layer"},
        {"only_one_perimeter_top", "only_one_wall_top"},
        {"small_perimeter_min_length", "small_perimeter_threshold"},
        {"slice_closing_radius", "slice_closing_radius"},
        {"slicing_mode", "slicing_mode"},
        {"resolution", "resolution"},
        {"seam_position", "seam_position"},
        {"seam_gap", "seam_gap"},
        {"staggered_inner_seams", "staggered_inner_seams"},
        {"support_material", "enable_support"},
        {"support_material_angle", "support_angle"},
        {"support_material_enforce_layers", "enforce_support_layers"},
        {"support_material_spacing", "support_base_pattern_spacing"},
        {"support_material_contact_distance", "support_top_z_distance"},
        {"support_material_bottom_contact_distance", "support_bottom_z_distance"},
        {"support_material_bottom_interface_layers", "support_interface_bottom_layers"},
        {"support_material_interface_layers", "support_interface_top_layers"},
        {"support_material_interface_spacing", "support_interface_spacing"},
        {"support_material_interface_contact_loops", "support_interface_loop_pattern"},
        {"support_material_buildplate_only", "support_on_build_plate_only"},
        {"support_material_threshold", "support_threshold_angle"},
        {"support_material_pattern", "support_base_pattern"},
        {"support_material_interface_pattern", "support_interface_pattern"},
        {"support_material_xy_spacing", "support_object_xy_distance"},
        {"support_material_layer_height", "independent_support_layer_height"},
        {"support_material_extruder", "support_filament"},
        {"support_material_interface_extruder", "support_interface_filament"},
        {"infill_extruder", "sparse_infill_filament"},
        {"solid_infill_extruder", "solid_infill_filament"},
        {"perimeter_extruder", "wall_filament"},
        {"first_layer_extruder", "first_layer_filament"},
        {"bridge_flow_ratio", "bridge_flow"},
        {"fill_top_flow_ratio", "top_solid_infill_flow_ratio"},
        {"first_layer_flow_ratio", "bottom_solid_infill_flow_ratio"},
        {"bridge_overlap_min", "bridge_density"},
        {"dont_support_bridges", "bridge_no_support"},
        {"machine_limits_usage", "emit_machine_limits_to_gcode"},
        {"remaining_times", "disable_m73"},
        {"draft_shield", "draft_shield"},
        {"spiral_vase", "spiral_mode"},
        {"fuzzy_skin_point_dist", "fuzzy_skin_point_distance"},
        {"fuzzy_skin_thickness", "fuzzy_skin_thickness"},
        {"init_z_rotate", "preferred_orientation"},
        {"retract_length", "retraction_length"},
        {"retract_speed", "retraction_speed"},
        {"deretract_speed", "deretraction_speed"},
        {"retract_lift", "z_hop"},
        {"retract_before_travel", "retraction_minimum_travel"},
        {"retract_layer_change", "retract_when_changing_layer"},
        {"retract_restart_extra", "retract_restart_extra"},
        {"retract_length_toolchange", "retract_length_toolchange"},
        {"retract_restart_extra_toolchange", "retract_restart_extra_toolchange"},
        {"retract_before_wipe", "retract_before_wipe"},
        {"wipe", "wipe"},
        {"retract_lift_top", "retract_lift_enforce"},
        {"before_layer_gcode", "before_layer_change_gcode"},
        {"toolchange_gcode", "change_filament_gcode"},
        {"layer_gcode", "layer_change_gcode"},
        {"feature_gcode", "change_extrusion_role_gcode"},
        {"end_gcode", "machine_end_gcode"},
        {"start_gcode", "machine_start_gcode"},
        {"pause_print_gcode", "machine_pause_gcode"},
        {"bed_shape", "printable_area"},
        {"max_print_height", "printable_height"},
        {"machine_max_feedrate_x", "machine_max_speed_x"},
        {"machine_max_feedrate_y", "machine_max_speed_y"},
        {"machine_max_feedrate_z", "machine_max_speed_z"},
        {"machine_max_feedrate_e", "machine_max_speed_e"},
        {"temperature", "nozzle_temperature"},
        {"first_layer_temperature", "nozzle_temperature_initial_layer"},
        {"bed_temperature", "hot_plate_temp"},
        {"first_layer_bed_temperature", "hot_plate_temp_initial_layer"},
        {"extrusion_multiplier", "filament_flow_ratio"},
        {"filament_colour", "default_filament_colour"},
        {"filament_deretract_speed", "filament_deretraction_speed"},
        {"filament_retract_before_travel", "filament_retraction_minimum_travel"},
        {"filament_retract_length", "filament_retraction_length"},
        {"filament_retract_lift", "filament_z_hop"},
        {"filament_retract_speed", "filament_retraction_speed"},
        {"filament_retract_layer_change", "filament_retract_when_changing_layer"},
        {"max_fan_speed", "fan_max_speed"},
        {"min_fan_speed", "fan_min_speed"},
        {"min_print_speed", "slow_down_min_speed"},
        {"slowdown_below_layer_time", "slow_down_layer_time"},
        {"disable_fan_first_layers", "close_fan_the_first_x_layers"},
        {"fan_below_layer_time", "fan_cooling_layer_time"},
        {"bridge_fan_speed", "overhang_fan_speed"},
        {"external_perimeter_fan_speed", "overhang_fan_threshold"},
        {"fan_always_on", "reduce_fan_stop_start_freq"},
        {"start_filament_gcode", "filament_start_gcode"},
        {"end_filament_gcode", "filament_end_gcode"},
        {"filament_max_volumetric_speed", "filament_max_volumetric_speed"}
    };
    return map;
}

bool is_custom_gcode(const std::string &key)
{
    static const std::set<std::string> keys {
        "before_layer_gcode", "end_filament_gcode", "end_gcode", "feature_gcode",
        "layer_gcode", "pause_print_gcode", "start_filament_gcode", "start_gcode",
        "toolchange_gcode"
    };
    return keys.count(key) != 0;
}

void erase_unsupported_gcode_argument(std::string &gcode, const std::string &argument,
                                      const std::string &identifier)
{
    size_t identifier_pos = 0;
    while ((identifier_pos = gcode.find(identifier, identifier_pos)) != std::string::npos) {
        const size_t argument_pos = gcode.rfind(argument, identifier_pos);
        if (argument_pos == std::string::npos ||
            gcode.find('\n', argument_pos) < identifier_pos) {
            identifier_pos += identifier.size();
            continue;
        }
        const size_t argument_end = gcode.find(")}", identifier_pos + identifier.size());
        if (argument_end == std::string::npos ||
            gcode.find('\n', identifier_pos) < argument_end) {
            identifier_pos += identifier.size();
            continue;
        }
        gcode.erase(argument_pos, argument_end + 2 - argument_pos);
        identifier_pos = argument_pos;
    }
}

std::string converted_custom_gcode(const std::string &value)
{
    std::string result = value;

    // These are Prusa INDX-only vectors. Orca has no equivalent per-tool
    // properties, so retain the nozzle diameter check while omitting only the
    // unsupported optional firmware arguments.
    erase_unsupported_gcode_argument(result, " A{(", "filament_abrasive[");
    erase_unsupported_gcode_argument(result, " F{(", "nozzle_high_flow[");

    static const std::unordered_map<std::string, std::string> placeholder_map = [] {
        auto map = key_map();
        map.emplace("filament_retract_length_toolchange", "retract_length_toolchange");
        return map;
    }();

    std::string converted;
    converted.reserve(result.size());
    int curly_depth = 0;
    int square_depth = 0;
    for (size_t pos = 0; pos < result.size();) {
        const unsigned char ch = static_cast<unsigned char>(result[pos]);
        if (!std::isalpha(ch) && result[pos] != '_') {
            if (result[pos] == '{')
                ++curly_depth;
            else if (result[pos] == '}' && curly_depth > 0)
                --curly_depth;
            else if (result[pos] == '[')
                ++square_depth;
            else if (result[pos] == ']' && square_depth > 0)
                --square_depth;
            converted.push_back(result[pos++]);
            continue;
        }
        size_t end = pos + 1;
        while (end < result.size()) {
            const unsigned char next = static_cast<unsigned char>(result[end]);
            if (!std::isalnum(next) && result[end] != '_')
                break;
            ++end;
        }
        const std::string identifier = result.substr(pos, end - pos);
        const auto mapped = curly_depth > 0 || square_depth > 0 ?
            placeholder_map.find(identifier) : placeholder_map.end();
        converted += mapped == placeholder_map.end() ? identifier : mapped->second;
        pos = end;
    }
    return converted;
}

bool is_percent(const std::string &value)
{
    return !value.empty() && value.back() == '%';
}

std::optional<double> number(const std::string &value)
{
    try {
        size_t consumed = 0;
        const double parsed = std::stod(value, &consumed);
        if (consumed == value.size() || (consumed + 1 == value.size() && value.back() == '%'))
            return parsed;
    } catch (...) {
    }
    return std::nullopt;
}

std::string scalar(double value)
{
    std::ostringstream stream;
    stream << std::fixed << std::setprecision(4) << value;
    std::string result = stream.str();
    while (result.size() > 1 && result.back() == '0')
        result.pop_back();
    if (!result.empty() && result.back() == '.')
        result.pop_back();
    return result;
}

std::string percent_to_absolute(const std::string &value, const std::string &base)
{
    if (!is_percent(value))
        return value;
    const auto percentage = number(value);
    const auto base_value = number(base);
    return percentage && base_value && !is_percent(base) ? scalar(*base_value * *percentage / 100.0) : value;
}

std::string converted_value(const std::string &source_key, const std::string &value,
                            const Section &input, const std::string &type)
{
    static const std::unordered_map<std::string, std::string> filament_types {
        {"PET", "PETG"}, {"FLEX", "TPU"}, {"NYLON", "PA"}
    };
    static const std::unordered_map<std::string, std::string> patterns {
        {"rectilinear", "zig-zag"}, {"rectilineargapfill", "zig-zag"},
        {"rectiwithperimeter", "zig-zag"}, {"sawtooth", "zig-zag"},
        {"scatteredrectilinear", "zig-zag"}, {"monotoniclines", "monotonicline"},
        {"smooth", "monotonic"}, {"smoothhilbert", "hilbertcurve"},
        {"smoothtriple", "triangles"}, {"stars", "tri-hexagon"},
        {"concentricgapfill", "concentric"}, {"monotonicgapfill", "monotonic"}
    };
    static const std::unordered_map<std::string, std::string> seams {
        {"cost", "nearest"}, {"random", "random"}, {"allrandom", "random"},
        {"aligned", "aligned"}, {"contiguous", "aligned"}, {"rear", "back"}, {"nearest", "nearest"}
    };
    static const std::unordered_map<std::string, std::string> flavors {
        {"klipper", "klipper"}, {"marlin", "marlin"}, {"marlin2", "marlin2"},
        {"reprap", "reprapfirmware"}, {"reprapfirmware", "reprapfirmware"},
        {"repetier", "reprapfirmware"}, {"smoothie", "reprapfirmware"},
        {"mach3", "reprapfirmware"}, {"machinekit", "reprapfirmware"},
        {"makerware", "reprapfirmware"}, {"sailfish", "reprapfirmware"},
        {"teacup", "reprapfirmware"}, {"sprinter", "reprapfirmware"},
        {"no-extrusion", "reprapfirmware"}
    };
    if (is_custom_gcode(source_key))
        return converted_custom_gcode(value);
    if (source_key == "filament_type") {
        auto found = filament_types.find(value);
        return found == filament_types.end() ? value : found->second;
    }
    if (source_key == "fill_pattern" || source_key == "solid_fill_pattern" ||
        source_key == "top_fill_pattern" || source_key == "bottom_fill_pattern") {
        auto found = patterns.find(value);
        return found == patterns.end() ? value : found->second;
    }
    if (source_key == "seam_position") {
        auto found = seams.find(value);
        return found == seams.end() ? value : found->second;
    }
    if (source_key == "gcode_flavor") {
        auto found = flavors.find(value);
        return found == flavors.end() ? value : found->second;
    }
    if (source_key == "complete_objects")
        return value == "0" ? "by layer" : "by object";
    if (source_key == "machine_limits_usage")
        return value == "emit_to_gcode" ? "1" : "0";
    if (source_key == "remaining_times")
        return value == "0" ? "1" : "0";
    if (source_key == "draft_shield")
        return value == "disabled" ? "0" : value == "enabled" ? "1" : value;
    if (source_key == "support_material_layer_height")
        return value == "0" ? "0" : "1";
    if (source_key == "infill_every_layers")
        return value == "0" ? "0" : "1";
    if (source_key == "output_filename_format") {
        std::string result = value;
        std::replace(result.begin(), result.end(), '[', '{');
        std::replace(result.begin(), result.end(), ']', '}');
        return result;
    }
    if (source_key == "bridge_flow_ratio" || source_key == "fill_top_flow_ratio" ||
        source_key == "first_layer_flow_ratio") {
        const auto parsed = number(value);
        return is_percent(value) && parsed ? scalar(std::min(2.0, *parsed / 100.0)) : value;
    }
    if (source_key == "external_perimeter_fan_speed") {
        const auto parsed = number(value);
        return parsed && *parsed >= 0 ? scalar(*parsed) + "%" : "0%";
    }
    if (source_key == "external_perimeter_speed" || source_key == "first_layer_speed") {
        auto base = input.find("perimeter_speed");
        return base == input.end() ? value : percent_to_absolute(value, base->second);
    }
    if (source_key == "solid_infill_speed") {
        auto base = input.find("infill_speed");
        return base == input.end() ? value : percent_to_absolute(value, base->second);
    }
    if (source_key == "first_layer_infill_speed") {
        auto base = input.find("infill_speed");
        return base == input.end() ? value : percent_to_absolute(value, base->second);
    }
    if (source_key == "support_material_interface_speed") {
        auto base = input.find("support_material_speed");
        return base == input.end() ? value : percent_to_absolute(value, base->second);
    }
    if (source_key == "support_material_bottom_contact_distance" && value == "0") {
        auto top = input.find("support_material_contact_distance");
        return top == input.end() ? value : top->second;
    }
    if (source_key == "filament_max_volumetric_speed" && number(value).value_or(0.0) <= 0.0) {
        static const std::unordered_map<std::string, std::string> defaults {
            {"PLA", "15"}, {"PET", "10"}, {"PETG", "10"}, {"ABS", "12"}, {"ASA", "12"},
            {"FLEX", "3.2"}, {"TPU", "3.2"}, {"NYLON", "12"}, {"PA", "12"},
            {"PVA", "12"}, {"PC", "12"}, {"HIPS", "8"}, {"PP", "8"}
        };
        auto material = input.find("filament_type");
        auto fallback = material == input.end() ? defaults.end() : defaults.find(material->second);
        return fallback == defaults.end() ? "8" : fallback->second;
    }
    // Prusa print flow is profile-wide, while Orca's similarly named option
    // under filament is the only compatible destination.
    if (source_key == "extrusion_multiplier" && type != "filament")
        return value;
    return value == "nil" ? std::string() : value;
}

bool is_vector_option(const std::string &key, const std::string &preset_type)
{
    const ConfigOptionDef *definition = print_config_def.get(key);
    if (definition == nullptr || (definition->type & coVectorType) == 0)
        return false;
    if (preset_type == "filament")
        return true;
    static const std::set<std::string> profile_vectors {
        "compatible_printers", "compatible_prints", "post_process",
        "printable_area", "thumbnails", "default_filament_profile",
        "machine_max_acceleration_e", "machine_max_acceleration_extruding",
        "machine_max_acceleration_retracting", "machine_max_acceleration_travel",
        "machine_max_acceleration_x", "machine_max_acceleration_y", "machine_max_acceleration_z",
        "machine_max_speed_e", "machine_max_speed_x", "machine_max_speed_y", "machine_max_speed_z",
        "machine_max_jerk_e", "machine_max_jerk_x", "machine_max_jerk_y", "machine_max_jerk_z",
        "machine_min_extruding_rate", "machine_min_travel_rate"
    };
    return profile_vectors.count(key) != 0;
}

void add_value(json &output, const std::string &key, const std::string &value,
               const std::string &preset_type)
{
    if (is_vector_option(key, preset_type)) {
        std::vector<std::string> values;
        unescape_strings_cstyle(value, values);
        if (values.size() <= 1 && value.find(';') != std::string::npos)
            boost::split(values, value, boost::is_any_of(";"), boost::token_compress_off);
        const bool literal_string = key.find("gcode") != std::string::npos ||
                                    key.find("notes") != std::string::npos ||
                                    key == "post_process";
        if (values.size() <= 1 && !literal_string && value.find(',') != std::string::npos)
            boost::split(values, value, boost::is_any_of(","), boost::token_compress_off);
        if (values.empty())
            values.push_back(value);
        output[key] = values;
    } else {
        output[key] = value;
    }
}

std::string preset_type(const std::string &section)
{
    if (boost::starts_with(section, "print:"))
        return "process";
    if (boost::starts_with(section, "filament:"))
        return "filament";
    if (boost::starts_with(section, "printer:"))
        return "machine";
    return {};
}

std::string preset_name(const std::string &section)
{
    const size_t colon = section.find(':');
    return colon == std::string::npos ? section : section.substr(colon + 1);
}

std::string qualified_name(const std::string &name, const std::string &source_namespace)
{
    return source_namespace.empty() ? name : name + " [" + source_namespace + "]";
}

void qualify_section_reference(Section &section, const char *key, const std::set<std::string> &available,
                               const std::string &source_namespace)
{
    auto found = section.find(key);
    if (found == section.end() || available.empty())
        return;
    std::vector<std::string> values;
    unescape_strings_cstyle(found->second, values);
    if (values.size() <= 1 && found->second.find(';') != std::string::npos)
        boost::split(values, found->second, boost::is_any_of(";"), boost::token_compress_off);
    if (values.empty())
        values.push_back(found->second);
    bool changed = false;
    for (std::string &value : values) {
        if (available.count(value) != 0) {
            value = qualified_name(value, source_namespace);
            changed = true;
        }
    }
    if (changed)
        found->second = boost::join(values, ";");
}

bool write_preset(const fs::path &root, const std::string &section_name, const Section &input,
                  ProfileSourceSyncResult &result, const std::string &source_namespace = {})
{
    const std::string type = preset_type(section_name);
    const std::string name = qualified_name(preset_name(section_name), source_namespace);
    if (type.empty() || name.empty() || name.front() == '*')
        return true;

    json output {
        {"type", type},
        {"name", name},
        {"from", "bundle"},
        {"version", SoftFever_VERSION},
        {"instantiation", "true"}
    };
    for (const auto &[source_key, value] : input) {
        if (source_key == "inherits" || source_key == "alias" || source_key == "renamed_from")
            continue;
        if (value == "nil")
            continue;
        auto mapped = key_map().find(source_key);
        std::string key = mapped == key_map().end() ? source_key : mapped->second;
        if (source_key == "extrusion_multiplier")
            key = type == "filament" ? "filament_flow_ratio" : "print_flow_ratio";
        if (!print_config_def.has(key)) {
            ++result.skipped_options;
            continue;
        }
        const std::string converted = converted_value(source_key, value, input, type);
        if (!converted.empty())
            add_value(output, key, converted, type);
        if (source_key == "bed_temperature" || source_key == "first_layer_bed_temperature") {
            const bool initial = source_key == "first_layer_bed_temperature";
            for (const char *plate : {"cool_plate_temp", "eng_plate_temp", "hot_plate_temp", "textured_plate_temp"}) {
                const std::string plate_key = std::string(plate) + (initial ? "_initial_layer" : "");
                if (print_config_def.has(plate_key))
                    add_value(output, plate_key, converted, type);
            }
        }
    }
    if (type == "process") {
        const bool outer_first = input.count("external_perimeters_first") &&
                                 input.at("external_perimeters_first") != "0";
        const bool infill_first = input.count("infill_first") && input.at("infill_first") != "0";
        output["wall_infill_order"] = infill_first ?
            (outer_first ? "infill/outer wall/inner wall" : "infill/inner wall/outer wall") :
            (outer_first ? "outer wall/inner wall/infill" : "inner wall/outer wall/infill");

        const bool ironing = input.count("ironing") && input.at("ironing") != "0";
        output["ironing_type"] = ironing && input.count("ironing_type") ?
            input.at("ironing_type") : "no ironing";

        const bool dynamic_overhang = input.count("enable_dynamic_overhang_speeds") &&
                                      input.at("enable_dynamic_overhang_speeds") != "0";
        output["enable_overhang_speed"] = dynamic_overhang ? "1" : "0";
        if (dynamic_overhang) {
            const std::array<const char *, 4> source {
                "overhang_speed_3", "overhang_speed_2", "overhang_speed_1", "overhang_speed_0"
            };
            const std::array<const char *, 4> destination {
                "overhang_1_4_speed", "overhang_2_4_speed", "overhang_3_4_speed", "overhang_4_4_speed"
            };
            for (size_t i = 0; i < source.size(); ++i)
                if (auto found = input.find(source[i]); found != input.end())
                    output[destination[i]] = found->second;
        }
    }
    if (type == "filament")
        output["filament_id"] = ProfileSourceManager::make_id(name, section_name + source_namespace);

    const char *subdir = type == "process" ? PRESET_PRINT_NAME :
                         type == "filament" ? PRESET_FILAMENT_NAME : PRESET_PRINTER_NAME;
    boost::system::error_code directory_error;
    fs::create_directories(root / subdir, directory_error);
    if (directory_error) {
        result.error = "Could not create converted preset directory " +
            (root / subdir).string() + ": " + directory_error.message();
        return false;
    }
    fs::path file = root / subdir / (sanitize(name) + ".json");
    // Upstream INI files are not guaranteed to be UTF-8. A malformed vendor
    // or preset description must not terminate OrcaSlicer while the daily
    // profile refresh is running. Preserve the preset and replace only invalid
    // input bytes in the generated JSON.
    const std::string contents = output.dump(1, '\t', false, json::error_handler_t::replace) + '\n';
    int io_error = 0;
    bool written = false;
    for (int attempt = 0; attempt < 3 && !written; ++attempt) {
        errno = 0;
        {
            boost::nowide::ofstream stream(file.string(), std::ios::binary | std::ios::trunc);
            if (stream.is_open()) {
                stream.write(contents.data(), static_cast<std::streamsize>(contents.size()));
                stream.flush();
                written = stream.good();
                stream.close();
                written = written && !stream.fail();
            }
        }
        if (written)
            break;
        io_error = errno;
        // GUI/WebKit/network activity may briefly exhaust the process file
        // descriptor table while a large source is producing thousands of
        // presets. All stream state is destroyed before yielding and retrying.
        if (io_error != EMFILE && io_error != ENFILE && io_error != EINTR && io_error != EAGAIN)
            break;
        std::this_thread::yield();
    }
    if (!written) {
        result.error = "Could not write converted preset " + file.string() +
            (io_error != 0 ? ": " + std::string(std::strerror(io_error)) : std::string());
        return false;
    }
    if (type == "process") ++result.processes;
    else if (type == "filament") ++result.filaments;
    else ++result.printers;
    return true;
}

using IniFilesByDirectory = std::map<fs::path, std::vector<fs::path>>;

std::vector<fs::path> selected_ini_files(const IniFilesByDirectory &by_directory)
{
    std::vector<fs::path> result;
    for (const auto &[directory, files] : by_directory) {
        fs::path newest;
        boost::optional<Semver> newest_version;
        for (const fs::path &file : files) {
            const auto version = Semver::parse(file.stem().string());
            if (version && (!newest_version || *newest_version < *version)) {
                newest = file;
                newest_version = version;
            }
        }
        if (newest_version)
            result.push_back(newest);
        else
            result.insert(result.end(), files.begin(), files.end());
    }
    return result;
}

ProfileSourceSyncResult convert_prusa_tree(const fs::path &input_root, const fs::path &output_root,
                                           const std::string &source_namespace = {},
                                           const ProfileSourceManager::CancelFn &cancel = {})
{
    ProfileSourceSyncResult result;
    IniFilesByDirectory by_directory;
    if (fs::exists(input_root)) {
        for (fs::recursive_directory_iterator it(input_root), end; it != end; ++it) {
            if (fs::is_regular_file(it->path()) && it->path().extension() == ".ini")
                by_directory[it->path().parent_path()].push_back(it->path());
        }
    }
    const auto files = selected_ini_files(by_directory);
    if (files.empty()) {
        result.error = "No PrusaSlicer INI profiles were found in the source.";
        return result;
    }
    for (const fs::path &file : files) {
        if (cancelled(cancel)) {
            result.error = "Profile source synchronization was cancelled.";
            return result;
        }
        const std::string file_namespace = source_namespace.empty() ? std::string() :
            source_namespace + " / " + file.parent_path().filename().string();
        std::string parse_error;
        Sections sections = read_sections(file, parse_error);
        if (!parse_error.empty())
            sections.clear();
        const bool has_profiles = std::any_of(sections.begin(), sections.end(),
            [](const auto &entry) { return !preset_type(entry.first).empty(); });
        if (!has_profiles) {
            const Section flat = read_flat_ini(file);
            const std::string flat_type = detect_flat_type(file, flat);
            if (!flat_type.empty()) {
                const std::string name = flat.count("profile_name") ?
                    flat.at("profile_name") : file.stem().string();
                if (!write_preset(output_root, flat_type + ":" + name, flat, result, file_namespace)) {
                    if (result.error.empty())
                        result.error = "Could not write converted preset " + name;
                    return result;
                }
            }
            continue;
        }
        std::map<std::string, std::set<std::string>> names;
        for (const auto &[name, section] : sections) {
            const std::string type = preset_type(name);
            const std::string profile_name = preset_name(name);
            if (!type.empty() && !profile_name.empty() && profile_name.front() != '*')
                names[type].insert(profile_name);
        }
        std::set<std::string> visiting;
        std::map<std::string, Section> cache;
        for (const auto &[name, section] : sections) {
            if (cancelled(cancel)) {
                result.error = "Profile source synchronization was cancelled.";
                return result;
            }
            if (preset_type(name).empty())
                continue;
            Section merged = flatten(name, sections, visiting, cache, result.skipped_options);
            qualify_section_reference(merged, "compatible_printers", names["machine"], file_namespace);
            qualify_section_reference(merged, "compatible_prints", names["process"], file_namespace);
            qualify_section_reference(merged, "default_print_profile", names["process"], file_namespace);
            qualify_section_reference(merged, "default_filament_profile", names["filament"], file_namespace);
            if (!write_preset(output_root, name, merged, result, file_namespace)) {
                if (result.error.empty())
                    result.error = "Could not write converted preset " + preset_name(name);
                return result;
            }
        }
    }
    if (result.printers + result.filaments + result.processes == 0)
        result.error = "No compatible printer, filament, or process profiles were found in the source.";
    return result;
}

struct NativePreset
{
    std::string category;
    std::string vendor;
    std::string name;
    json        contents;
};

void consider_profile_root(const fs::path &path, std::vector<fs::path> &roots, size_t &shallowest_depth)
{
    if (!boost::iequals(path.filename().string(), "profiles") ||
        !boost::iequals(path.parent_path().filename().string(), "resources"))
        return;
    const auto depth = static_cast<size_t>(std::distance(path.begin(), path.end()));
    if (depth < shallowest_depth) {
        roots.clear();
        shallowest_depth = depth;
    }
    if (depth == shallowest_depth)
        roots.push_back(path);
}

std::string preset_category(const fs::path &path, const fs::path &root, fs::path &category_path)
{
    for (fs::path parent = path.parent_path(); parent != root && !parent.empty(); parent = parent.parent_path()) {
        const std::string name = parent.filename().string();
        if (name == PRESET_PRINT_NAME || name == PRESET_FILAMENT_NAME || name == PRESET_PRINTER_NAME) {
            category_path = parent;
            return name;
        }
    }
    return {};
}

void qualify_reference(json &contents, const char *key, const std::set<std::string> &available,
                       const std::string &source_namespace)
{
    auto found = contents.find(key);
    if (found == contents.end())
        return;
    auto qualify = [&](json &value) {
        if (value.is_string()) {
            const std::string name = value.get<std::string>();
            if (available.count(name) != 0)
                value = qualified_name(name, source_namespace);
        }
    };
    if (found->is_array())
        for (json &value : *found)
            qualify(value);
    else
        qualify(*found);
}

ProfileSourceSyncResult import_native_tree(const fs::path &input_root, const fs::path &output_root,
                                            const ProfileSource &source,
                                            const ProfileSourceManager::CancelFn &cancel = {})
{
    ProfileSourceSyncResult result;
    std::vector<NativePreset> presets;
    if (!fs::exists(input_root)) {
        result.error = "The extracted profile source is empty.";
        return result;
    }

    // Fork repositories commonly contain generated build/resource copies of
    // the same profiles. Import only canonical resources/profiles trees when
    // they exist, otherwise retain support for a custom tree rooted directly
    // at machine/process/filament directories.
    std::vector<fs::path> profile_roots;
    size_t shallowest_depth = std::numeric_limits<size_t>::max();
    for (fs::recursive_directory_iterator it(input_root), end; it != end; ++it) {
        if (cancelled(cancel)) {
            result.error = "Profile source synchronization was cancelled.";
            return result;
        }
        if (fs::is_directory(it->path()))
            consider_profile_root(it->path(), profile_roots, shallowest_depth);
    }
    if (profile_roots.empty())
        profile_roots.push_back(input_root);

    for (const fs::path &profile_root : profile_roots) {
        for (fs::recursive_directory_iterator it(profile_root), end; it != end; ++it) {
            if (cancelled(cancel)) {
                result.error = "Profile source synchronization was cancelled.";
                return result;
            }
            if (!fs::is_regular_file(it->path()) || it->path().extension() != ".json")
                continue;
            fs::path category_path;
            const std::string category = preset_category(it->path(), profile_root, category_path);
            if (category.empty())
                continue;
            boost::nowide::ifstream stream(it->path().string());
            json contents = json::parse(stream, nullptr, false, true);
            if (contents.is_discarded() || !contents.is_object() ||
                !contents.contains("name") || !contents["name"].is_string()) {
                ++result.skipped_options;
                continue;
            }
            presets.push_back({category, category_path.parent_path().filename().string(),
                               contents["name"].get<std::string>(), std::move(contents)});
        }
    }

    using PresetNames = std::map<std::pair<std::string, std::string>, std::set<std::string>>;
    PresetNames names;
    for (const NativePreset &preset : presets)
        names[{preset.vendor, preset.category}].insert(preset.name);

    for (NativePreset &preset : presets) {
        if (cancelled(cancel)) {
            result.error = "Profile source synchronization was cancelled.";
            return result;
        }
        const std::string preset_namespace = source.name + " / " + preset.vendor;
        const auto names_for = [&](const std::string &category) -> const std::set<std::string> & {
            static const std::set<std::string> empty;
            auto found = names.find({preset.vendor, category});
            return found == names.end() ? empty : found->second;
        };

        preset.contents["name"] = qualified_name(preset.name, preset_namespace);
        qualify_reference(preset.contents, "inherits", names_for(preset.category), preset_namespace);
        qualify_reference(preset.contents, "compatible_printers", names_for(PRESET_PRINTER_NAME), preset_namespace);
        qualify_reference(preset.contents, "compatible_prints", names_for(PRESET_PRINT_NAME), preset_namespace);
        qualify_reference(preset.contents, "default_print_profile", names_for(PRESET_PRINT_NAME), preset_namespace);
        qualify_reference(preset.contents, "default_filament_profile", names_for(PRESET_FILAMENT_NAME), preset_namespace);
        if (preset.category == PRESET_FILAMENT_NAME)
            preset.contents["filament_id"] =
                ProfileSourceManager::make_id(preset.name, source.id + '\n' + preset.vendor);

        fs::create_directories(output_root / preset.category);
        const fs::path destination = output_root / preset.category /
            (sanitize(preset.vendor) + "__" + sanitize(preset.name) + ".json");
        boost::nowide::ofstream stream(destination.string());
        stream << preset.contents.dump(1, '\t', false, json::error_handler_t::replace) << '\n';
        if (!stream.good()) {
            result.error = "Could not write imported preset " + preset.name;
            return result;
        }
        if (preset.category == PRESET_PRINT_NAME) ++result.processes;
        else if (preset.category == PRESET_FILAMENT_NAME) ++result.filaments;
        else ++result.printers;
    }
    return result;
}

std::string profile_digest(boost::uuids::detail::sha1 &hash)
{
    unsigned int digest[5] {};
    hash.get_digest(digest);
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << PROFILE_REVISION_PREFIX << std::hex << std::setfill('0');
    for (const unsigned int word : digest)
        out << std::setw(8) << word;
    return out.str();
}

// Both transports must select the same inputs as the importers. GitHub
// supplies blob IDs; direct ZIPs only need to inflate the selected entries.
template<class Entry, class AddContents>
std::string profile_manifest(bool native, const std::map<fs::path, Entry> &blobs,
                             const std::vector<fs::path> &profile_roots, AddContents add_contents,
                             bool strip_archive_wrapper = false)
{
    boost::uuids::detail::sha1 hash;
    size_t count = 0;
    auto add_blob = [&](const fs::path &path, const Entry &entry) {
        const std::string filename = path.generic_string();
        hash.process_bytes(filename.c_str(), filename.size() + 1);
        ++count;
        return add_contents(hash, entry);
    };
    if (native) {
        const std::set<fs::path> roots(profile_roots.begin(), profile_roots.end());
        for (const auto &[path, entry] : blobs) {
            fs::path root, category;
            if (!roots.empty()) {
                root = path.parent_path();
                while (!root.empty() && !roots.count(root))
                    root = root.parent_path();
                if (root.empty())
                    continue;
            }
            if (preset_category(path, root, category).empty())
                continue;
            // ZIP release names can change on every build. Keep the vendor
            // and category which actually qualify imported preset names.
            const auto name = strip_archive_wrapper ?
                category.parent_path().filename() / category.filename() / path.lexically_relative(category) : path;
            if (!add_blob(name, entry))
                return {};
        }
    } else {
        IniFilesByDirectory ini_files;
        for (const auto &[path, entry] : blobs)
            ini_files[path.parent_path()].push_back(path);
        for (const fs::path &path : selected_ini_files(ini_files))
            if (!add_blob(strip_archive_wrapper ? path.parent_path().filename() / path.filename() : path, blobs.at(path)))
                return {};
    }
    return count ? profile_digest(hash) : std::string{};
}

} // namespace

bool ProfileSource::same_source(const ProfileSource &other) const
{
    return id == other.id && url == other.url && format == other.format && name == other.name;
}

bool ProfileSource::matches_request(const ProfileSource &request) const
{
    return enabled && same_source(request) && last_check == request.last_check && last_sync == request.last_sync &&
           revision == request.revision && seen_revision == request.seen_revision && seen_commit == request.seen_commit;
}

ProfileSourceManager::ProfileSourceManager(AppConfig &config)
    : m_config(config), m_user(config.get("preset_folder"))
{
    // A background sync must not read AppConfig while the GUI is editing it.
    if (m_user.empty())
        m_user = DEFAULT_USER_FOLDER_NAME;
}

std::string ProfileSourceManager::github_profile_revision(ProfileSource::Format format, const std::string &tree_json)
{
    const json tree = json::parse(tree_json, nullptr, false);
    if (!tree.is_object() || !tree.contains("truncated") || tree["truncated"] != false ||
        !tree.contains("tree") || !tree["tree"].is_array())
        return {};

    // Hash only the inputs to the converter. A changed ZIP, vendor index,
    // thumbnail, README, or old version of a Prusa INI is not an update.
    std::map<fs::path, std::string> blobs;
    const bool native = format == ProfileSource::Format::Orca;
    std::vector<fs::path> profile_roots;
    size_t shallowest_depth = std::numeric_limits<size_t>::max();
    for (const auto &item : tree["tree"]) {
        if (!item.contains("path") || !item["path"].is_string() ||
            !item.contains("type") || !item["type"].is_string())
            return {};
        const fs::path path(item["path"].get<std::string>());
        if (path.empty() || path.has_root_path())
            return {};
        if (native && item["type"] == "tree")
            consider_profile_root(path, profile_roots, shallowest_depth);
        if (item["type"] != "blob" || path.extension() != (native ? ".json" : ".ini"))
            continue;
        if (!item.contains("sha") || !item["sha"].is_string() || item["sha"].get_ref<const std::string &>().empty())
            return {};
        blobs.emplace(path, item["sha"].get<std::string>());
    }
    return profile_manifest(native, blobs, profile_roots, [](auto &hash, const std::string &sha) {
        hash.process_bytes(sha.c_str(), sha.size() + 1);
        return true;
    });
}

std::string ProfileSourceManager::direct_profile_revision(const ProfileSource &source, const std::string &body,
                                                           const CancelFn &cancel)
{
    if (cancelled(cancel) || body.empty() || body.size() > MAX_PROBE_ZIP)
        return {};
    if (single_ini(source)) {
        if (body.size() > MAX_PROBE_PROFILE || body.find('=') == std::string::npos || body.find('\0') != std::string::npos)
            return {};
        boost::uuids::detail::sha1 hash;
        hash.process_bytes(body.data(), body.size());
        return profile_digest(hash);
    }

    mz_zip_archive archive {};
    if (!mz_zip_reader_init_mem(&archive, body.data(), body.size(), MZ_ZIP_FLAG_DO_NOT_SORT_CENTRAL_DIRECTORY))
        return {};
    std::unique_ptr<mz_zip_archive, decltype(&mz_zip_reader_end)> close(&archive, mz_zip_reader_end);
    const mz_uint count = mz_zip_reader_get_num_files(&archive);
    if (count > MAX_PROBE_FILES)
        return {};
    const bool native = source.format == ProfileSource::Format::Orca;
    std::map<fs::path, mz_uint> blobs;
    std::vector<fs::path> roots;
    size_t depth = std::numeric_limits<size_t>::max();
    size_t expanded = MAX_SYNC_BYTES;
    for (mz_uint i = 0; i < count; ++i) {
        mz_zip_archive_file_stat stat {};
        if (cancelled(cancel) || !mz_zip_reader_file_stat(&archive, i, &stat) ||
            mz_zip_reader_get_filename(&archive, i, nullptr, 0) != std::strlen(stat.m_filename) + 1 ||
            !safe_archive_name(stat.m_filename) || stat.m_uncomp_size > expanded)
            return {};
        expanded -= static_cast<size_t>(stat.m_uncomp_size);
        const fs::path path(stat.m_filename);
        if (path.empty() || path.has_root_path())
            return {};
        // ZIP writers may omit directory records entirely.
        if (native)
            for (fs::path parent = path.parent_path(); !parent.empty(); parent = parent.parent_path())
                consider_profile_root(parent, roots, depth);
        if (!stat.m_is_directory && path.extension() == (native ? ".json" : ".ini") && !blobs.emplace(path, i).second)
            return {};
    }

    size_t remaining = MAX_PROBE_TOTAL;
    return profile_manifest(native, blobs, roots, [&](auto &hash, mz_uint index) {
        mz_zip_archive_file_stat stat {};
        if (cancelled(cancel) || !mz_zip_reader_file_stat(&archive, index, &stat) ||
            stat.m_uncomp_size > MAX_PROBE_PROFILE || stat.m_uncomp_size > remaining)
            return false;
        std::string bytes(static_cast<size_t>(stat.m_uncomp_size), '\0');
        if (!mz_zip_reader_extract_to_mem(&archive, index, bytes.data(), bytes.size(), 0))
            return false;
        remaining -= bytes.size();
        hash.process_bytes(bytes.c_str(), bytes.size() + 1);
        return true;
    }, true);
}

ProfileSourceSyncResult ProfileSourceManager::convert_prusa_profiles(const std::string &input_root,
                                                                      const std::string &output_root,
                                                                      const std::string &source_namespace,
                                                                      const CancelFn &cancel)
{
    return convert_prusa_tree(fs::path(input_root), fs::path(output_root), source_namespace, cancel);
}

ProfileSourceSyncResult ProfileSourceManager::convert_orca_profiles(const std::string &input_root,
                                                                     const std::string &output_root,
                                                                     const std::string &source_id,
                                                                     const std::string &source_name,
                                                                     const CancelFn &cancel)
{
    ProfileSource source;
    source.id = source_id;
    source.name = source_name;
    source.format = ProfileSource::Format::Orca;
    return import_native_tree(fs::path(input_root), fs::path(output_root), source, cancel);
}

std::vector<ProfileSource> ProfileSourceManager::sources() const
{
    const std::string serialized = m_config.get(CONFIG_KEY);
    if (serialized.empty())
        return default_sources();
    std::vector<ProfileSource> result;
    try {
        for (const json &entry : json::parse(serialized)) {
            ProfileSource source;
            source.id        = entry.value("id", "");
            source.name      = entry.value("name", "");
            source.url       = entry.value("url", "");
            source.format    = entry.value("format", "prusa") == "orca" ? ProfileSource::Format::Orca : ProfileSource::Format::Prusa;
            source.last_check = entry.value("last_check", 0LL);
            source.last_sync = entry.value("last_sync", 0LL);
            source.enabled   = entry.value("enabled", false);
            source.revision  = entry.value("revision", "");
            source.seen_revision = entry.value("seen_revision", "");
            source.seen_commit = entry.value("seen_commit", "");
            if (!source.id.empty() && !source.url.empty())
                result.push_back(std::move(source));
        }
    } catch (...) {
        return default_sources();
    }
    return result;
}

void ProfileSourceManager::set_sources(const std::vector<ProfileSource> &sources)
{
    json output = json::array();
    for (const ProfileSource &source : sources)
        output.push_back({{"id", source.id}, {"name", source.name}, {"url", source.url},
                          {"format", source.format == ProfileSource::Format::Orca ? "orca" : "prusa"},
                          {"last_check", source.last_check},
                          {"last_sync", source.last_sync}, {"enabled", source.enabled},
                          {"revision", source.revision}, {"seen_revision", source.seen_revision},
                          {"seen_commit", source.seen_commit}});
    m_config.set(CONFIG_KEY, output.dump(-1, ' ', false, json::error_handler_t::replace));
    m_config.save();
}

void ProfileSourceManager::add(const ProfileSource &source)
{
    auto current = sources();
    auto found = std::find_if(current.begin(), current.end(), [&](const ProfileSource &item) { return item.id == source.id; });
    if (found == current.end())
        current.push_back(source);
    else
        *found = source;
    set_sources(current);
}

bool ProfileSourceManager::remove(const std::string &id, std::string &error)
{
    auto current = sources();
    current.erase(std::remove_if(current.begin(), current.end(), [&](const ProfileSource &source) { return source.id == id; }), current.end());
    set_sources(current);
    boost::system::error_code ec;
    fs::remove_all(fs::path(data_dir()) / PRESET_USER_DIR / m_user / PRESET_LOCAL_DIR / ("profile_source_" + sanitize(id)), ec);
    if (ec)
        error = ec.message();
    return !ec;
}

void ProfileSourceUpdateResult::set_legacy_revision(std::string fingerprint, unsigned http_status)
{
    migrated_revision = std::move(fingerprint);
    // The repository may have dropped the installed commit. Only a missing
    // historical tree permits quietly baselining a verified current tree.
    // Leave network, rate-limit and incomplete-tree errors for the next check.
    if (!revision.empty() && migrated_revision.empty() && (http_status == 404 || http_status == 410))
        error.clear();
}

ProfileSourceUpdateResult ProfileSourceManager::check_for_update(const ProfileSource &source,
                                                                  const CancelFn &cancel) try
{
    if (cancelled(cancel))
        return {};
    ProfileSourceUpdateResult result;
    const std::string repository = github_repository(source.url);
    if (repository.empty()) {
        const std::string url = archive_url(source.url);
        if (boost::starts_with(source.seen_revision, PROFILE_REVISION_PREFIX) &&
            boost::starts_with(source.seen_commit, "http:") && source.seen_commit == remote_cache_key(url, cancel)) {
            result.revision = source.seen_revision;
            result.commit = source.seen_commit;
            return result;
        }
        if (cancelled(cancel))
            return {};
        const auto body = download(url, result.error, &result.commit, cancel, single_ini(source) ? MAX_PROBE_PROFILE : MAX_PROBE_ZIP);
        if (result.error.empty()) {
            result.revision = direct_profile_revision(source, body, cancel);
            if (result.revision.empty())
                result.error = "Could not verify direct profile contents within the automatic check limits.";
        }
        return result;
    }
    result.commit = github_commit(repository, source.format == ProfileSource::Format::Orca, result.error, cancel);
    if (result.commit.empty())
        return result;
    if (result.commit == source.seen_commit && !source.seen_revision.empty()) {
        result.revision = source.seen_revision;
        return result;
    }
    auto revision_at = [&](const std::string &commit, unsigned *status = nullptr) {
        const std::string tree = download("https://api.github.com/repos/" + repository +
            "/git/trees/" + commit + "?recursive=1", result.error, nullptr, cancel, MAX_PROBE_ZIP, status);
        if (!result.error.empty() || cancelled(cancel))
            return std::string{};
        const auto revision = github_profile_revision(source.format, tree);
        if (revision.empty())
            result.error = "The source did not provide a complete list of compatible profile files.";
        return revision;
    };
    result.revision = revision_at(result.commit);
    // Compare an older installation at the exact commit it recorded. Do not
    // swallow the first real update simply because our cache format changed.
    if (!result.revision.empty() && source.seen_revision.empty() && is_git_commit(source.revision)) {
        if (result.commit == source.revision)
            result.migrated_revision = result.revision;
        else {
            unsigned status = 0;
            auto installed = revision_at(source.revision, &status);
            if (cancelled(cancel))
                return {};
            result.set_legacy_revision(std::move(installed), status);
        }
    }
    return result;
}
catch (const std::exception &error) {
    return {{}, {}, error.what(), {}};
}
catch (...) {
    return {{}, {}, "Could not read the profile revision.", {}};
}

ProfileSourceSyncResult ProfileSourceManager::sync(const ProfileSource &source, bool save_result,
                                                    const CancelFn &cancel) try
{
    ProfileSourceSyncResult result;
    const std::string repository = github_repository(source.url);
    ProfileSourceUpdateResult update;
    // An accepted GitHub offer identifies the exact immutable archive. A
    // manual Sync must instead check the current revision, even if declined.
    if (!repository.empty()) {
        update = !save_result && is_git_commit(source.seen_commit) && !source.seen_revision.empty()
            ? ProfileSourceUpdateResult{source.seen_revision, source.seen_commit, {}, {}}
            : check_for_update(source, cancel);
        if (!update.error.empty() || update.revision.empty()) {
            if (!save_result || cancelled(cancel)) {
                result.error = update.error.empty() ? "Profile source synchronization was cancelled." : update.error;
                return result;
            }
            // A manual Sync can still import a valid archive if GitHub truncates its tree.
            update.revision.clear();
        }
    }
    if (save_result) {
        auto current = sources();
        for (ProfileSource &item : current)
            if (item.id == source.id)
                item.last_check = std::time(nullptr);
        set_sources(current);
    }
    const fs::path target = fs::path(data_dir()) / PRESET_USER_DIR / m_user / PRESET_LOCAL_DIR / ("profile_source_" + sanitize(source.id));
    // Keep transient trees outside _local. Preset loading enumerates that
    // directory, and an interrupted large import must never look like an
    // installed bundle or burden startup with tens of thousands of files.
    const fs::path work_root = fs::path(data_dir()) / "cache" / "profile_sources" / sanitize(m_user);
    const fs::path staging = work_root / ("profile_source_" + sanitize(source.id) + ".staging");
    const fs::path backup = work_root / ("profile_source_" + sanitize(source.id) + ".backup");
    const fs::path extracted = work_root / ("profile_source_" + sanitize(source.id) + ".download");
    boost::system::error_code ec;
    fs::create_directories(work_root, ec);
    if (ec) {
        result.error = ec.message();
        return result;
    }
    if (!fs::exists(target) && fs::exists(backup)) {
        fs::rename(backup, target, ec);
        if (ec) {
            result.error = ec.message();
            return result;
        }
    }
    fs::remove_all(staging, ec);
    ec.clear();
    fs::remove_all(extracted, ec);
    ec.clear();
    fs::create_directories(staging, ec);
    if (ec) {
        result.error = ec.message();
        return result;
    }

    std::string error;
    const std::string url = archive_url(source.url) + (update.commit.empty() ? "" : "/" + update.commit);
    const size_t limit = save_result || !repository.empty() ? MAX_SYNC_BYTES : (single_ini(source) ? MAX_PROBE_PROFILE : MAX_PROBE_ZIP);
    std::string body = download(url, error, repository.empty() ? &update.commit : nullptr, cancel, limit);
    if (!error.empty() && !repository.empty() && !cancelled(cancel)) {
        error.clear();
        body = download("https://github.com/" + repository + "/archive/" +
            (update.commit.empty() ? "HEAD" : update.commit) + ".zip", error, nullptr, cancel, MAX_SYNC_BYTES);
    }
    if (!error.empty()) {
        result.error = error;
        return result;
    }
    if (repository.empty()) {
        // Direct links are mutable. Check the bytes we will actually install
        // rather than trusting a timestamp or the contents of an earlier GET.
        update.revision = direct_profile_revision(source, body, cancel);
        if (!save_result && (update.revision.empty() || update.revision != source.seen_revision)) {
            result.error = "The profile source changed after it was checked.";
            return result;
        }
    }

    fs::create_directories(extracted);
    if (source.format == ProfileSource::Format::Prusa) {
        if (single_ini(source)) {
            boost::nowide::ofstream stream((extracted / "source.ini").string(), std::ios::binary);
            stream.write(body.data(), body.size());
        } else if (!extract_zip(body, extracted, result.error, cancel, repository.empty())) {
            return result;
        }
        result = convert_prusa_tree(extracted, staging, source.name, cancel);
        if (!result.success())
            return result;
    } else {
        if (!extract_zip(body, extracted, result.error, cancel, repository.empty()))
            return result;
        result = import_native_tree(extracted, staging, source, cancel);
        if (!result.success())
            return result;
    }
    result.revision = update.revision;
    fs::remove_all(extracted, ec);

    if (result.printers + result.filaments + result.processes == 0) {
        result.error = "No compatible printer, filament, or process profiles were found in the source.";
        return result;
    }

    BundleMetadata metadata;
    metadata.id            = "profile_source_" + sanitize(source.id);
    metadata.name          = source.name;
    metadata.version       = "1.0.0";
    // Direct download URLs can contain temporary query credentials. Only
    // AppConfig needs the URL, not the shareable preset bundle.
    metadata.description   = "Profiles synchronized from " + source.name;
    metadata.author        = source.format == ProfileSource::Format::Prusa ? "PrusaSlicer profile source" : "OrcaSlicer profile source";
    metadata.imported_time = metadata.updated_time = std::time(nullptr);
    if (!metadata.save_to_json((staging / PRESET_BUNDLE_METADATA).string())) {
        result.error = "Could not save source metadata.";
        return result;
    }

    if (cancelled(cancel)) {
        result.error = "Profile source synchronization was cancelled.";
        return result;
    }
    fs::remove_all(backup, ec);
    ec.clear();
    if (fs::exists(target)) {
        fs::rename(target, backup, ec);
        if (ec) {
            result.error = ec.message();
            return result;
        }
    }
    fs::rename(staging, target, ec);
    if (ec) {
        result.error = ec.message();
        boost::system::error_code rollback_error;
        if (fs::exists(backup))
            fs::rename(backup, target, rollback_error);
        return result;
    }
    fs::remove_all(backup, ec);
    if (save_result) {
        auto current = sources();
        for (ProfileSource &item : current)
            if (item.id == source.id) {
                record_sync(item, result.revision, std::time(nullptr));
                item.seen_commit = update.commit;
            }
        set_sources(current);
    }
    return result;
}
catch (const std::exception &exception) {
    ProfileSourceSyncResult result;
    result.error = "Could not synchronize profile source: " + std::string(exception.what());
    return result;
}
catch (...) {
    ProfileSourceSyncResult result;
    result.error = "Could not synchronize profile source because it contains invalid data.";
    return result;
}

std::vector<ProfileSource> ProfileSourceManager::stale_enabled_sources(long long max_age_seconds) const
{
    std::vector<ProfileSource> result;
    if (m_config.get_stealth_mode())
        return result;
    const long long now = std::time(nullptr);
    for (const ProfileSource &source : sources())
        if (source.enabled && (source.last_check == 0 || now - source.last_check >= max_age_seconds))
            result.push_back(source);
    return result;
}

std::vector<ProfileSource> ProfileSourceManager::prusa_sources()
{
    return {
        {"prusa-fff", "Prusa Research FFF", "https://github.com/prusa3d/PrusaSlicer-settings-prusa-fff", ProfileSource::Format::Prusa},
        {"non-prusa-fff", "PrusaSlicer community FFF", "https://github.com/prusa3d/PrusaSlicer-settings-non-prusa-fff", ProfileSource::Format::Prusa}
    };
}

std::vector<ProfileSource> ProfileSourceManager::default_sources()
{
    std::vector<ProfileSource> result = prusa_sources();
    const std::vector<ProfileSource> native_sources {
        {"orca", "OrcaSlicer", "https://github.com/OrcaSlicer/OrcaSlicer", ProfileSource::Format::Orca},
        {"bambu", "Bambu Studio", "https://github.com/bambulab/BambuStudio", ProfileSource::Format::Orca},
        {"creality", "Creality Print", "https://github.com/CrealityOfficial/CrealityPrint", ProfileSource::Format::Orca},
        {"qidi", "QIDI Studio", "https://github.com/QIDITECH/QIDIStudio", ProfileSource::Format::Orca},
        {"superslicer", "SuperSlicer", "https://github.com/supermerill/SuperSlicer", ProfileSource::Format::Prusa}
    };
    result.insert(result.end(), native_sources.begin(), native_sources.end());
    return result;
}

std::string ProfileSourceManager::make_id(const std::string &name, const std::string &url)
{
    boost::uuids::detail::sha1 sha;
    const std::string value = name + '\n' + url;
    sha.process_bytes(value.data(), value.size());
    unsigned int digest[5] {};
    sha.get_digest(digest);
    std::ostringstream output;
    output << sanitize(name) << '_';
    output << std::hex << digest[0] << digest[1];
    return output.str();
}

bool ProfileSourceManager::has_update(const ProfileSource &source, const std::string &remote_revision)
{
    if (remote_revision.empty() || remote_revision == source.revision || remote_revision == source.seen_revision)
        return false;
    // The old GitHub cache held a ZIP ETag or a commit, not a content
    // fingerprint. A format change alone must not produce an update offer.
    if (source.seen_revision.empty() && boost::starts_with(remote_revision, PROFILE_REVISION_PREFIX) &&
        !boost::starts_with(source.revision, PROFILE_REVISION_PREFIX))
        return false;
    return !source.seen_revision.empty() || !source.revision.empty();
}

bool ProfileSourceManager::record_check(ProfileSource &source, const ProfileSourceUpdateResult &result, long long now)
{
    source.last_check = now;
    if (!result.error.empty() || result.revision.empty())
        return false;
    if (!result.migrated_revision.empty())
        source.revision = result.migrated_revision;
    const bool offer = has_update(source, result.revision);
    source.seen_revision = result.revision;
    source.seen_commit = result.commit;
    return offer;
}

void ProfileSourceManager::record_sync(ProfileSource &source, const std::string &revision, long long now)
{
    if (source.seen_revision != revision)
        source.seen_commit.clear();
    source.revision = source.seen_revision = revision;
    source.last_check = source.last_sync = now;
}

} // namespace Slic3r
