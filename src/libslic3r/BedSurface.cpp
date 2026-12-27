#include "BedSurface.hpp"

#include "Config.hpp"
#include "PrintConfig.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <nlohmann/json.hpp>

namespace Slic3r {
namespace {
using Json = nlohmann::json;

bool valid_label(const std::string &name)
{
    return !name.empty() && name.size() <= 256 && name.find_first_not_of(' ') != std::string::npos &&
           std::none_of(name.begin(), name.end(), [](unsigned char c) { return c < 32 || c == 127; });
}

Json encode(const BedSurface &surface)
{
    Json materials = Json::object();
    for (const auto &[type, entry] : surface.materials)
        materials[type] = {{"offset_c", entry.offset_c}, {"adhesion_j_m2", entry.adhesion_j_m2}};
    const auto base = surface.base == btDefault ? "inherit" : ConfigOptionEnum<BedType>(surface.base).serialize();
    return {{"version", 1}, {"name", surface.name}, {"base", base},
            {"reference", ConfigOptionEnum<WarpSurface>(surface.reference).serialize()},
            {"printers", surface.printers}, {"materials", std::move(materials)}};
}

std::optional<BedSurface> decode(const Json &data)
{
    BedSurface surface;
    if (!data.is_object() || data.value("version", 0) != 1)
        return {};
    surface.name = data.at("name").get<std::string>();
    const auto base = data.at("base").get<std::string>();
    if (!valid_label(surface.name) ||
        (base != "inherit" && !ConfigOptionEnum<BedType>::from_string(base, surface.base)) ||
        !ConfigOptionEnum<WarpSurface>::from_string(data.at("reference").get<std::string>(), surface.reference))
        return {};
    const auto &printers = data.at("printers");
    const auto &materials = data.at("materials");
    if (!printers.is_array() || !materials.is_object() || materials.size() > 256)
        return {};
    for (const auto &id : printers) {
        auto model = id.get<std::string>();
        if (!valid_label(model))
            return {};
        surface.printers.insert(std::move(model));
    }
    for (auto it = materials.begin(); it != materials.end(); ++it) {
        const auto &offset = it->at("offset_c");
        const double work = it->value("adhesion_j_m2", 0.);
        if (!valid_label(it.key()) || !offset.is_number_integer() || offset < -60 || offset > 60 ||
            !std::isfinite(work) || work < 0.)
            return {};
        surface.materials[it.key()] = {offset.get<int>(), work};
    }
    return surface;
}
} // namespace

BedSurface::Material BedSurface::material(const std::string &type) const
{
    const auto found = materials.find(type);
    return found == materials.end() ? Material{} : found->second;
}

std::string BedSurface::serialize() const { return encode(*this).dump(); }

std::optional<BedSurface> BedSurface::parse(const std::string &data)
{
    if (data.empty() || data.size() > 256 * 1024)
        return {};
    try {
        return decode(Json::parse(data));
    } catch (const Json::exception &) {
        return {};
    }
}

std::vector<BedSurface> BedSurface::library(const std::string &data)
{
    std::vector<BedSurface> result;
    if (data.empty())
        return result;
    const auto entries = Json::parse(data, nullptr, false);
    if (entries.is_array())
        for (const auto &entry : entries) {
            try {
                if (auto surface = decode(entry))
                    result.push_back(std::move(*surface));
            } catch (const Json::exception &) {
                // A damaged entry should not prevent opening the other sheets.
            }
        }
    return result;
}

std::string BedSurface::serialize_library(const std::vector<BedSurface> &surfaces)
{
    Json entries = Json::array();
    for (const auto &surface : surfaces)
        entries.push_back(encode(surface));
    return entries.dump();
}

std::string bed_surface_printer(const ConfigOptionResolver &config)
{
    const auto *model = config.option<ConfigOptionString>("printer_model");
    if (model && !model->value.empty())
        return model->value;
    const auto *preset = config.option<ConfigOptionString>("printer_settings_id");
    return preset && !preset->value.empty() ? "preset:" + preset->value : std::string{};
}

std::string bed_surface_snapshot(const ConfigOptionResolver &config)
{
    const auto *opt = config.option<ConfigOptionString>(bed_surface_key);
    return opt ? opt->value : std::string{};
}

bool resolve_bed_surface(DynamicPrintConfig &config)
{
    const auto snapshot = bed_surface_snapshot(config);
    const auto *plate = config.option<ConfigOptionEnum<BedType>>("curr_bed_type");
    if (snapshot.empty() && (!plate || plate->value != btSatin))
        return true;
    const auto sheet = BedSurface::parse(snapshot);
    if (!snapshot.empty() && (!sheet || !plate || plate->value <= btDefault || plate->value >= btCount ||
                              (sheet->base != btDefault && sheet->base != plate->value) ||
                              !sheet->supports(bed_surface_printer(config))))
        return false;

    const auto *types = config.option<ConfigOptionStrings>("filament_type");
    const BedType type = plate->value;
    const std::array<std::string, 2> keys{get_bed_temp_1st_layer_key(type), get_bed_temp_key(type)};
    std::array<ConfigOptionInts, 2> temps;
    for (size_t k = 0; k < keys.size(); ++k) {
        temps[k] = bed_temperatures(config, type, k == 0);
        auto &values = temps[k].values;
        if (!sheet || !types || values.empty())
            continue;
        const double max_temp = print_config_def.get(keys[k])->max;
        if (values.size() < types->values.size())
            values.resize(types->values.size(), values.front());
        for (size_t i = 0; i < values.size(); ++i) {
            if (values[i] <= 0 || types->values.empty())
                continue;
            const int delta = sheet->material(types->get_at(i)).offset_c;
            if (delta == 0)
                continue;
            if (values[i] <= -delta || values[i] > max_temp - delta)
                return false;
            values[i] += delta;
        }
    }
    for (size_t k = 0; k < keys.size(); ++k)
        if (!temps[k].values.empty())
            config.set_key_value(keys[k], new ConfigOptionInts(std::move(temps[k])));
    if (sheet) {
        config.set_key_value("warp_surface_reference", new ConfigOptionEnum<WarpSurface>(sheet->reference));
        // Carry only the measured work (per logical filament) into the
        // preview. No library lookup or second application of the offsets.
        ConfigOptionFloats work;
        if (types)
            for (const auto &material : types->values)
                work.values.push_back(sheet->material(material).adhesion_j_m2);
        config.set_key_value(bed_surface_work_key, new ConfigOptionFloats(std::move(work)));
        config.set_key_value(bed_surface_key, new ConfigOptionString(""));
    }
    return true;
}

} // namespace Slic3r
