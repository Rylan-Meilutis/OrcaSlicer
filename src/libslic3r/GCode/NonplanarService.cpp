#include "NonplanarService.hpp"
#include "../PrintConfig.hpp"
#include "fast_float/fast_float.h"

#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>

namespace Slic3r {
namespace {

// A stock sequence has no line numbers, checksums or inline commands. Strip
// only semicolon comments and ordinary whitespace, retaining source offsets.
std::string_view next_line(std::string_view &script)
{
    const auto end = script.find_first_of("\r\n");
    auto line = script.substr(0, end);
    script.remove_prefix(end == script.npos ? script.size() : end + 1);
    line = line.substr(0, line.find(';'));
    const auto first = line.find_first_not_of(" \t\r");
    if (first == line.npos) return {};
    return line.substr(first, line.find_last_not_of(" \t\r") - first + 1);
}

enum class Calibration { None, Native, Unknown };

// Reject alternate spellings or line numbers on commands that can alter
// offsets. A second calibration must not silently replace the first one.
Calibration calibration_command(std::string_view line)
{
    Calibration result = Calibration::None;
    for (auto i = line.find_first_of("mMgG"); i != line.npos; i = line.find_first_of("mMgG", i + 1)) {
        const auto digit = line.find_first_not_of("0 \t", i + 1);
        if (digit == line.npos) continue;
        const auto code = line.substr(digit, 3);
        if (line[i] == 'M' || line[i] == 'm') {
            if (code == "218") return Calibration::Unknown;
        } else if (code == "427") {
            if (i != 0 || line[i] != 'G') return Calibration::Unknown;
            result = Calibration::Native;
        }
    }
    return result;
}

// Reject repeated axes, non-numeric suffixes, and compact/multi-command
// forms that a permissive imported-G-code parser might silently ignore.
bool read_params(std::istringstream &stream, std::map<char, double> &params)
{
    std::string field;
    while (stream >> field) {
        if (field.size() < 2 || field.size() > 16 || field.front() < 'A' || field.front() > 'Z' ||
            field.find_first_not_of("0123456789.+-", 1) != field.npos)
            return false;
        double value = 0.;
        const char *end = field.data() + field.size();
        const auto parsed = fast_float::from_chars(field.data() + 1, end, value);
        if (parsed.ec != std::errc() || parsed.ptr != end || !std::isfinite(value) || !params.emplace(field.front(), value).second)
            return false;
    }
    return true;
}
} // namespace

bool nonplanar_bounded_service_requested(const PrintConfig &pc)
{
    const double excursion = pc.nonplanar_service_z_drop.value;
    if (!std::isfinite(excursion) || excursion < 0. || pc.print_sequence != PrintSequence::ByLayer ||
        pc.belt_printer.value || pc.enable_prime_tower.value || pc.manual_filament_change.value ||
        pc.single_extruder_multi_material.value || !pc.use_relative_e_distances.value ||
        pc.gcode_flavor != gcfMarlinFirmware)
        return false;

    std::string_view startup = pc.machine_start_gcode.value;
    bool calibration = false;
    while (!startup.empty()) {
        const auto line = next_line(startup);
        if (calibration_command(line) == Calibration::Unknown) return false;
        if (line.substr(0, 6) == "G427 T") calibration = true;
    }
    std::string_view change = pc.change_filament_gcode.value;
    bool park = false, select = false, enter = false, leave = false;
    while (!change.empty()) {
        const auto line = next_line(change);
        if (calibration_command(line) != Calibration::None) return false;
        if (line.substr(0, 7) == "G27 W3 ") park = true;
        if (!line.empty() && line.front() == 'T' && line.find(" S1 L0 D0") != line.npos) select = true;
        if (line == "G12 S90") enter = true;
        if (line == "G12 S91") leave = true;
    }
    return calibration && park && select && enter && leave;
}

bool nonplanar_service_calibration_changed(std::string_view script)
{
    while (!script.empty())
        if (calibration_command(next_line(script)) != Calibration::None) return true;
    return false;
}

std::set<unsigned> nonplanar_calibrated_tools(std::string_view startup)
{
    std::set<unsigned> tools;
    while (!startup.empty()) {
        const auto line = next_line(startup);
        const auto command = calibration_command(line);
        if (command == Calibration::None) continue;
        if (command != Calibration::Native) return {};
        if (!tools.empty() || line.substr(0, 6) != "G427 T") return {};
        const auto end = line.find_first_of(" \t", 6);
        if (end == line.npos || line.substr(end) != " R2 P3") return {};
        auto list = line.substr(6, end - 6);
        for (;;) {
            const auto comma = list.find(',');
            const auto token = list.substr(0, comma);
            // The stock tool-list grammar is exactly one physical index
            // per entry. Do not accept padded or arbitrarily long numbers.
            if (token.size() != 1 || token[0] < '0' || token[0] > '7' ||
                !tools.insert(unsigned(token[0] - '0')).second)
                return {};
            if (comma == list.npos) break;
            list.remove_prefix(comma + 1);
        }
    }
    return tools;
}

std::optional<NonplanarService> nonplanar_bounded_service(std::string_view script, unsigned next_tool)
{
    if (next_tool >= 8) return std::nullopt;
    enum class Stage { Start, Parked, Empty, Selected, InBin, Wiped, Purge, Clean, Ejected, Exit, Restored };
    Stage stage = Stage::Start;
    NonplanarService service{};
    const char *begin = script.data();
    const std::string selection = "T" + std::to_string(next_tool) + " S1 L0 D0";
    bool relative = false, requires_m83 = false, heated = false, purge_current = false, heatbreak_set = false;
    unsigned purge_step = 0;
    while (!script.empty()) {
        const auto line = next_line(script);
        if (line.empty()) continue;
        if (line == "M83") {
            requires_m83 = false;
            continue;
        }
        if (requires_m83) return std::nullopt;
        const bool eject = line == "G12 S30" || line == "G12 S30 F1";
        if (line == "P0 S1 L0 D0" && stage == Stage::Parked) stage = Stage::Empty;
        else if (line == selection && (stage == Stage::Parked || stage == Stage::Empty)) stage = Stage::Selected;
        else if (line == "G12 S90" && stage == Stage::Selected) stage = Stage::InBin;
        else if (line == "G12 S1" && stage == Stage::InBin) stage = Stage::Wiped;
        else if (eject && stage == Stage::Wiped) stage = Stage::Purge;
        else if (line == "G12 S1" && stage == Stage::Purge && purge_step == 6 && !relative) stage = Stage::Clean;
        else if (eject && stage == Stage::Clean) stage = Stage::Ejected;
        else if (line == "G12 S91" && (stage == Stage::Clean || stage == Stage::Ejected)) stage = Stage::Exit;
        else if (line == "M906 P1" && stage == Stage::Purge && heated && !purge_current && purge_step == 0) purge_current = true;
        else if (line == "M906 P0" && stage == Stage::Purge && purge_current && !relative && purge_step == 5) purge_current = false;
        else if (line == "G91" && stage == Stage::Purge && purge_step == 2 && !relative) relative = requires_m83 = true;
        else if (line == "G90" && relative && purge_step == 5) {
            relative = false;
            requires_m83 = true;
        } else {
            std::istringstream stream{std::string(line)};
            std::string cmd;
            std::map<char, double> params;
            if (!(stream >> cmd) || !read_params(stream, params)) return std::nullopt;
            const auto only = [&](std::string_view axes) {
                for (const auto &p : params)
                    if (axes.find(p.first) == axes.npos) return false;
                return true;
            };
            // Limit recognition to the stock service operating envelope;
            // in particular W and P are integer fields in the firmware.
            if (cmd == "G27" && stage == Stage::Start && only("WZPRVA") && params.size() == 6 &&
                line.substr(0, 7) == "G27 W3 " && line.find(" P2 ") != line.npos &&
                params['Z'] >= 0. && params['Z'] <= 5. && params['R'] >= 0. && params['R'] <= 20. &&
                params['V'] > 0. && params['V'] <= 200. && params['A'] >= 0. && params['A'] < 90.) {
                service.park_lift = params['Z'];
                stage = Stage::Parked;
            } else if (cmd == "G0" && stage == Stage::Exit && only("Z") && params.size() == 1 && params['Z'] > 0.) {
                service.restore_offset = std::size_t(line.data() - begin);
                service.restore_length = line.size();
                stage = Stage::Restored;
            } else if (cmd == "G1" && only("EFY") && params.count('F') && params['F'] > 0. && params['F'] <= 60000.) {
                if (params.size() == 1) continue; // Feedrate only.
                if (!params.count('E') || std::abs(params['E']) > 100.) return std::nullopt;
                if (stage == Stage::Start && !params.count('Y') && params['E'] <= 0.) continue;
                // Reinsert and prime, then one relative E-only stroke and a
                // balanced pair of lateral strokes, finally retract in G90.
                if (stage != Stage::Purge || !heated || purge_step >= 6 || (purge_step == 5 && purge_current) ||
                    relative != (purge_step >= 2 && purge_step < 5) ||
                    (purge_step < 5 ? params['E'] <= 0. : params['E'] >= 0.) ||
                    bool(params.count('Y')) != (purge_step == 3 || purge_step == 4) ||
                    (purge_step == 3 && params['Y'] != -1.5) || (purge_step == 4 && params['Y'] != 1.5))
                    return std::nullopt;
                ++purge_step;
            } else if (cmd == "M109" && stage == Stage::Purge && !heated && only("S") && params['S'] > 0.) {
                heated = true;
            } else if (cmd == "M142" && stage == Stage::Restored && !heatbreak_set &&
                       params.size() == 1 && params.count('S') && params['S'] >= 0. && params['S'] <= 100.) {
                // Filament start can set the selected heatbreak target
                // after returning from the station. No T override or axes.
                heatbreak_set = true;
            } else if (!(line == "M400" || line == "G92 E0" || line == "M107" ||
                         (cmd == "M104" && stage == Stage::Selected && only("S") && params['S'] > 0.) ||
                         (cmd == "M106" && only("S") && params.count('S') && params['S'] >= 0. && params['S'] <= 255.) ||
                         (cmd == "M201" && stage == Stage::Purge && only("E") && params['E'] > 0.) ||
                         (cmd == "M204" && stage == Stage::Start && only("S") && params['S'] > 0.) ||
                         (cmd == "M572" && only("DS") && params.count('S')) ||
                         (cmd == "M900" && only("KT") && params.count('K'))))
                return std::nullopt;
        }
    }
    if (stage != Stage::Restored) return std::nullopt;
    return service;
}
} // namespace Slic3r
