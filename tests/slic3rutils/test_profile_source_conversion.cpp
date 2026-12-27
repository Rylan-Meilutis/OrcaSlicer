#include <catch2/catch_test_macros.hpp>
#include <catch2/catch_message.hpp>
#include <boost/filesystem/operations.hpp>
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "libslic3r/AppConfig.hpp"
#include "slic3r/Utils/ProfileSourceManager.hpp"

#include <boost/filesystem.hpp>
#include <boost/nowide/fstream.hpp>
#include <miniz/miniz.h>
#include <nlohmann/json.hpp>

namespace fs = boost::filesystem;
using json = nlohmann::json;

namespace {

struct TemporaryDirectory
{
    TemporaryDirectory()
        : path(fs::temp_directory_path() / fs::unique_path("orca-profile-source-%%%%-%%%%"))
    {
        fs::create_directories(path);
    }

    ~TemporaryDirectory()
    {
        boost::system::error_code error;
        fs::remove_all(path, error);
    }

    fs::path path;
};

void write_file(const fs::path &path, const std::string &contents)
{
    fs::create_directories(path.parent_path());
    boost::nowide::ofstream stream(path.string());
    stream << contents;
}

json read_json(const fs::path &path)
{
    boost::nowide::ifstream stream(path.string());
    return json::parse(stream);
}

std::string profiles_zip(std::initializer_list<std::pair<std::string, std::string>> entries, mz_uint level = MZ_DEFAULT_LEVEL)
{
    mz_zip_archive zip {};
    REQUIRE(mz_zip_writer_init_heap(&zip, 0, 0));
    std::unique_ptr<mz_zip_archive, decltype(&mz_zip_writer_end)> close(&zip, mz_zip_writer_end);
    for (const auto &[name, content] : entries)
        REQUIRE(mz_zip_writer_add_mem(&zip, name.c_str(), content.data(), content.size(), level));
    void *data = nullptr;
    size_t size = 0;
    REQUIRE(mz_zip_writer_finalize_heap_archive(&zip, &data, &size));
    std::unique_ptr<void, decltype(&mz_free)> buffer(data, mz_free);
    return {static_cast<const char *>(data), size};
}

} // namespace

TEST_CASE("Prusa profile sources convert bundles and standalone presets", "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";

    write_file(input / "vendor" / "1.2.3.ini",
        "[print:*base*]\n"
        "perimeters = 3\n"
        "fill_pattern = rectilinear\n"
        "perimeter_speed = 60\n"
        "\n"
        "[print:Converted Process]\n"
        "inherits = *base*\n"
        "external_perimeter_speed = 50%\n"
        "complete_objects = 1\n"
        "\n"
        "[filament:Converted PET]\n"
        "filament_type = PET\n"
        "filament_max_volumetric_speed = 0\n"
        "bed_temperature = 80\n");
    write_file(input / "printer" / "Standalone Printer.ini",
        "nozzle_diameter = 0.4\n"
        "bed_shape = 0x0,250x0,250x210,0x210\n"
        "gcode_flavor = reprap\n"
        "max_print_height = 220\n");

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_prusa_profiles(input.string(), output.string());

    REQUIRE(result.success());
    REQUIRE(result.processes == 1);
    REQUIRE(result.filaments == 1);
    REQUIRE(result.printers == 1);

    const json process = read_json(output / "process" / "Converted_Process.json");
    CHECK(process.at("wall_loops") == "3");
    CHECK(process.at("sparse_infill_pattern") == "zig-zag");
    CHECK(process.at("outer_wall_speed") == "30");
    CHECK(process.at("print_sequence") == "by object");

    const json filament = read_json(output / "filament" / "Converted_PET.json");
    CHECK(filament.at("filament_type") == std::vector<std::string>{"PETG"});
    CHECK(filament.at("filament_max_volumetric_speed") == std::vector<std::string>{"10"});
    CHECK(filament.at("hot_plate_temp") == std::vector<std::string>{"80"});
    CHECK(filament.at("textured_plate_temp") == std::vector<std::string>{"80"});

    const json printer = read_json(output / "machine" / "Standalone_Printer.json");
    CHECK(printer.at("gcode_flavor") == "reprapfirmware");
    CHECK(printer.at("printable_height") == "220");
    CHECK(printer.at("printable_area").size() == 4);
}

TEST_CASE("Prusa profile sources replace malformed UTF-8 without terminating synchronization",
          "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";

    std::string contents =
        "[filament:Imported filament]\n"
        "filament_type = PLA\n"
        "notes = Bad ";
    contents.push_back(static_cast<char>(0xc3));
    contents += "_description\n";
    write_file(input / "malformed.ini", contents);

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_prusa_profiles(input.string(), output.string());

    REQUIRE(result.success());
    REQUIRE(result.filaments == 1);
    const json filament = read_json(output / "filament" / "Imported_filament.json");
    CHECK(filament.at("notes").get<std::string>().find("\xef\xbf\xbd") != std::string::npos);
}

TEST_CASE("Large Prusa profile sources write Unicode filament names reliably",
          "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";

    std::string contents;
    for (size_t index = 0; index < 6000; ++index)
        contents += "[filament:Generated " + std::to_string(index) + "]\nfilament_type = PLA\n";
    contents += "[filament:igus\xc2\xae iglidur\xc2\xae i150]\nfilament_type = PETG\n";
    write_file(input / "profiles.ini", contents);

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_prusa_profiles(input.string(), output.string());

    INFO(result.error);
    REQUIRE(result.success());
    CHECK(result.filaments == 6001);
    const json filament = read_json(output / "filament" / "igus_iglidur_i150.json");
    CHECK(filament.at("name") == "igus\xc2\xae iglidur\xc2\xae i150");
}

TEST_CASE("Prusa custom G-code uses Orca placeholders", "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";

    write_file(input / "PrusaResearch" / "printer.ini",
        "[printer:Converted INDX]\n"
        "nozzle_diameter = 0.4,0.4\n"
        "start_gcode = {if is_extruder_used[0]}M862.1 T0 P{nozzle_diameter[0]} "
            "A{(filament_abrasive[0] ? 1 : 0)} F{(nozzle_high_flow[0] ? 1 : 0)}{endif}\\n"
            "G1 E{retract_length[0]} F{deretract_speed[0] * 60}\\n"
            "M201 E{default_acceleration * extrusion_width * layer_height}\\n"
            "M574 F{external_perimeter_speed * external_perimeter_extrusion_width}\\n"
            "M106 S{max_fan_speed[0]} ; preserve temperature comment\\n"
            "{if wipe_tower}M117 Prime tower enabled{endif}\\n\n"
        "toolchange_gcode = G1 E{filament_retract_length_toolchange[next_extruder]} "
            "F{retract_speed[next_extruder] * 60}\\n\n");

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_prusa_profiles(input.string(), output.string());

    REQUIRE(result.success());
    REQUIRE(result.printers == 1);
    const json printer = read_json(output / "machine" / "Converted_INDX.json");
    const std::string start = printer.at("machine_start_gcode");
    CHECK(start.find("filament_abrasive") == std::string::npos);
    CHECK(start.find("nozzle_high_flow") == std::string::npos);
    CHECK(start.find("M862.1 T0 P{nozzle_diameter[0]}") != std::string::npos);
    CHECK(start.find("retraction_length[0]") != std::string::npos);
    CHECK(start.find("deretraction_speed[0]") != std::string::npos);
    CHECK(start.find("line_width * layer_height") != std::string::npos);
    CHECK(start.find("outer_wall_speed * outer_wall_line_width") != std::string::npos);
    CHECK(start.find("fan_max_speed[0]") != std::string::npos);
    CHECK(start.find("{if enable_prime_tower}") != std::string::npos);
    CHECK(start.find("preserve temperature comment") != std::string::npos);

    const std::string toolchange = printer.at("change_filament_gcode");
    CHECK(toolchange.find("retract_length_toolchange[next_extruder]") != std::string::npos);
    CHECK(toolchange.find("retraction_speed[next_extruder]") != std::string::npos);
}

TEST_CASE("Imported profile names are isolated by source", "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path first_output = temporary.path / "first";
    const fs::path second_output = temporary.path / "second";
    write_file(input / "Vendor" / "profiles.ini",
        "[printer:Shared printer]\n"
        "nozzle_diameter = 0.4\n"
        "bed_shape = 0x0,200x0,200x200,0x200\n"
        "max_print_height = 200\n"
        "default_print_profile = Shared process\n"
        "\n"
        "[print:Shared process]\n"
        "layer_height = 0.2\n"
        "compatible_printers = Shared printer\n");

    REQUIRE(Slic3r::ProfileSourceManager::convert_prusa_profiles(
        input.string(), first_output.string(), "First source").success());
    REQUIRE(Slic3r::ProfileSourceManager::convert_prusa_profiles(
        input.string(), second_output.string(), "Second source").success());

    const json first = read_json(first_output / "machine" / "Shared_printer_First_source_Vendor.json");
    const json second = read_json(second_output / "machine" / "Shared_printer_Second_source_Vendor.json");
    CHECK(first.at("name") == "Shared printer [First source / Vendor]");
    CHECK(second.at("name") == "Shared printer [Second source / Vendor]");
    CHECK(first.at("name") != second.at("name"));
    CHECK(first.at("default_print_profile") == "Shared process [First source / Vendor]");
    const json process = read_json(first_output / "process" / "Shared_process_First_source_Vendor.json");
    CHECK(process.at("compatible_printers") ==
          std::vector<std::string>{"Shared printer [First source / Vendor]"});
}

TEST_CASE("Native profile sources preserve namespaced dependencies", "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";
    const fs::path vendor = input / "resources" / "profiles" / "Example";

    write_file(vendor / "machine" / "base.json",
        R"({"name":"Shared machine","type":"machine","nozzle_diameter":["0.4"]})");
    write_file(vendor / "machine" / "derived.json",
        R"({"name":"Derived machine","type":"machine","inherits":"Shared machine","default_print_profile":"Shared process"})");
    write_file(vendor / "process" / "process.json",
        R"({"name":"Shared process","type":"process","compatible_printers":["Derived machine"]})");
    write_file(vendor / "filament" / "filament.json",
        R"({"name":"Shared filament","type":"filament","compatible_printers":["Derived machine"]})");
    // Packaged/build copies must not be imported alongside the repository's
    // canonical resources/profiles tree.
    write_file(input / "build" / "package" / "resources" / "profiles" / "Example" / "machine" / "duplicate.json",
        R"({"name":"Packaged duplicate","type":"machine","nozzle_diameter":["0.4"]})");

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_orca_profiles(
            input.string(), output.string(), "example-source", "Example source");

    REQUIRE(result.success());
    REQUIRE(result.printers == 2);
    REQUIRE(result.processes == 1);
    REQUIRE(result.filaments == 1);

    const json machine = read_json(output / "machine" / "Example__Derived_machine.json");
    CHECK(machine.at("name") == "Derived machine [Example source / Example]");
    CHECK(machine.at("inherits") == "Shared machine [Example source / Example]");
    CHECK(machine.at("default_print_profile") == "Shared process [Example source / Example]");

    const json process = read_json(output / "process" / "Example__Shared_process.json");
    CHECK(process.at("compatible_printers") ==
          std::vector<std::string>{"Derived machine [Example source / Example]"});
}

TEST_CASE("Profile source conversion can be cancelled between presets", "[ProfileSources][Regression]")
{
    TemporaryDirectory temporary;
    const fs::path input = temporary.path / "input";
    const fs::path output = temporary.path / "output";
    write_file(input / "profiles.ini",
        "[printer:Printer]\n"
        "nozzle_diameter = 0.4\n"
        "bed_shape = 0x0,200x0,200x200,0x200\n"
        "max_print_height = 200\n");

    const Slic3r::ProfileSourceSyncResult result =
        Slic3r::ProfileSourceManager::convert_prusa_profiles(
            input.string(), output.string(), {}, [] { return true; });
    CHECK_FALSE(result.success());
    CHECK(result.error == "Profile source synchronization was cancelled.");
}

TEST_CASE("Profile source prompts are limited to new remote revisions", "[ProfileSources][Regression]")
{
    Slic3r::ProfileSource source;
    source.last_sync = 100;

    CHECK_FALSE(Slic3r::ProfileSourceManager::has_update(source, R"("revision-a")"));

    source.revision = R"("revision-a")";
    CHECK_FALSE(Slic3r::ProfileSourceManager::has_update(source, R"("revision-a")"));
    CHECK(Slic3r::ProfileSourceManager::has_update(source, R"("revision-b")"));

    source.last_sync = 0;
    CHECK_FALSE(Slic3r::ProfileSourceManager::has_update(source, R"("revision-a")"));
    CHECK(Slic3r::ProfileSourceManager::has_update(source, R"("revision-b")"));
}

TEST_CASE("Automatic profile checks distinguish an offer from an installation", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source;
    source.enabled = true;
    source.last_check = 1; // Legacy, previously declined first download: no installed revision.
    const Slic3r::ProfileSourceUpdateResult baseline{"profiles-v1:a", "commit-1", {}, {}};
    const Slic3r::ProfileSourceUpdateResult changed{"profiles-v1:b", "commit-2", {}, {}};
    CHECK_FALSE(Manager::record_check(source, baseline, 2));
    CHECK_FALSE(Manager::record_check(source, baseline, 3));
    CHECK(source.revision.empty());
    CHECK(source.last_sync == 0);
    CHECK(source.seen_revision == baseline.revision);

    SECTION("A failed check does not consume an update")
    {
        CHECK_FALSE(Manager::record_check(source, {{}, {}, "offline", {}}, 4));
        CHECK_FALSE(Manager::record_check(source, {}, 5));
        CHECK(source.last_check == 5);
        CHECK(source.seen_revision == baseline.revision);
        CHECK(source.seen_commit == baseline.commit);
        CHECK(Manager::record_check(source, changed, 6));
    }
    SECTION("Declining an update silences only that revision")
    {
        REQUIRE(Manager::record_check(source, changed, 4));
        CHECK_FALSE(Manager::record_check(source, changed, 5));
        CHECK_FALSE(Manager::record_check(source, {changed.revision, "unrelated-commit", {}, {}}, 6));
        CHECK(source.revision.empty());
        CHECK(source.last_sync == 0);
        CHECK(Manager::record_check(source, {"profiles-v1:c", "commit-3", {}, {}}, 7));
    }
    SECTION("An unsuccessful import does not repeat the offer or prevent a manual retry")
    {
        REQUIRE(Manager::record_check(source, changed, 4));
        // No record_sync() for a failed import.
        CHECK_FALSE(Manager::record_check(source, changed, 5));
        CHECK(source.revision.empty());
        CHECK(source.last_sync == 0);
        Manager::record_sync(source, changed.revision, 5);
        CHECK(source.revision == changed.revision);
        CHECK(source.last_sync == 5);
        CHECK_FALSE(Manager::record_check(source, changed, 6));
        CHECK(Manager::record_check(source, baseline, 7));
        CHECK_FALSE(Manager::record_check(source, changed, 8)); // Upstream reverted to installed content.
    }
}

TEST_CASE("Automatic profile checks respect stealth mode and keep manual sources available", "[ProfileSources][Regression]")
{
    Slic3r::AppConfig config;
    config.set("firstguide", "finish", true);
    config.set("profile_sources", json::array({
        {{"id", "enabled"}, {"url", "https://example.org/latest.zip"}, {"enabled", true}},
        {{"id", "disabled"}, {"url", "https://example.org/custom.ini"}, {"enabled", false}}
    }).dump());
    Slic3r::ProfileSourceManager manager(config);
    config.set_bool("stealth_mode", true);
    CHECK(manager.stale_enabled_sources().empty());
    CHECK(manager.sources().size() == 2);
    config.set_bool("stealth_mode", false);
    const auto candidates = manager.stale_enabled_sources();
    REQUIRE(candidates.size() == 1);
    CHECK(candidates.front().id == "enabled");
}

TEST_CASE("Profile source requests ignore stale results after a preference change or manual sync", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source{"custom", "Custom", "https://example.org/latest.zip"};
    source.enabled = true;
    Manager::record_sync(source, "profiles-v1:a", 1);
    const auto dialog = source;
    CHECK(source.matches_request(dialog));
    REQUIRE(Manager::record_check(source, {"profiles-v1:b", "http:2", {}, {}}, 2));
    CHECK_FALSE(source.matches_request(dialog));
    REQUIRE(source.same_source(dialog));
    const auto offered = source;
    source.enabled = false;
    CHECK_FALSE(source.matches_request(offered));
    source.enabled = true;
    CHECK_FALSE(Manager::record_check(source, {"profiles-v1:b", "http:2", {}, {}}, 3));
    CHECK(source.revision == "profiles-v1:a");
    Manager::record_sync(source, "profiles-v1:c", 4);
    CHECK_FALSE(source.matches_request(offered));
    source.format = Slic3r::ProfileSource::Format::Orca;
    CHECK_FALSE(source.same_source(dialog));
}

TEST_CASE("Changing the profile cache format is not an update", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source;
    source.last_sync = 1;
    source.revision = std::string(40, 'a');
    SECTION("The installed legacy commit and current tree have identical profiles")
    {
        CHECK_FALSE(Manager::record_check(source, {"profiles-v1:a", "new", {}, "profiles-v1:a"}, 2));
        CHECK(source.revision == "profiles-v1:a");
        CHECK(source.last_sync == 1);
    }
    SECTION("The installed legacy commit has different profiles")
    {
        CHECK(Manager::record_check(source, {"profiles-v1:b", "new", {}, "profiles-v1:a"}, 2));
        CHECK(source.revision == "profiles-v1:a");
        CHECK(source.last_sync == 1);
    }
    SECTION("A deleted historical commit establishes a baseline without pretending to install it")
    {
        for (const unsigned status : {404u, 410u}) {
            CAPTURE(status);
            auto old = source;
            Slic3r::ProfileSourceUpdateResult result{"profiles-v1:a", "latest", "missing old tree", {}};
            result.set_legacy_revision({}, status);
            REQUIRE(result.error.empty());
            CHECK_FALSE(Manager::record_check(old, result, 2));
            CHECK(old.revision == source.revision);
            CHECK(old.last_sync == 1);
            CHECK(old.seen_revision == result.revision);
            CHECK_FALSE(Manager::record_check(old, result, 3));

            // Manual Sync can still install this exact, never-offered version.
            Manager::record_sync(old, result.revision, 4);
            CHECK(old.revision == result.revision);
            CHECK(old.last_sync == 4);
            CHECK_FALSE(Manager::record_check(old, result, 5));
            CHECK(Manager::record_check(old, {"profiles-v1:b", "newer", {}, {}}, 6));
        }
    }
    SECTION("A transient error or incomplete historical tree does not replace the comparison")
    {
        for (const unsigned status : {0u, 200u, 403u, 429u, 503u}) {
            CAPTURE(status);
            auto old = source;
            Slic3r::ProfileSourceUpdateResult result{"profiles-v1:b", "latest", "lookup failed", {}};
            result.set_legacy_revision({}, status);
            CHECK_FALSE(result.error.empty());
            CHECK_FALSE(Manager::record_check(old, result, 2));
            CHECK(old.seen_revision.empty());
            CHECK(old.revision == source.revision);
            CHECK(Manager::record_check(old, {"profiles-v1:b", "latest", {}, "profiles-v1:a"}, 3));
        }
        CHECK_FALSE(Manager::record_check(source, {{}, "latest", "HTTP 404", {}}, 2));
        CHECK(source.seen_revision.empty());
    }
    SECTION("A ZIP ETag cannot be compared to a profile fingerprint")
    {
        source.revision = "W/\"tag\"";
        CHECK_FALSE(Manager::record_check(source, {"profiles-v1:a", "new", {}, {}}, 2));
        CHECK(source.revision == "W/\"tag\"");
        CHECK(Manager::record_check(source, {"profiles-v1:b", "newer", {}, {}}, 3));
    }
}

TEST_CASE("Repacking a direct profile archive does not generate another offer", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source;
    source.format = Slic3r::ProfileSource::Format::Orca;
    source.url = "https://example.org/releases/latest/download/presets.zip";
    source.revision = R"("legacy-tag")";
    const std::string printer = R"({"name":"Printer"})";
    const auto initial = profiles_zip({{"v1/resources/profiles/Vendor/machine/Printer.json", printer},
                                       {"v1/resources/profiles/Vendor.json", "old index"}}, MZ_NO_COMPRESSION);
    const auto repacked = profiles_zip({{"v2/README.md", "new docs"},
                                        {"v2/build/resources/profiles/Vendor/machine/copy.json", "generated"},
                                        {"v2/resources/profiles/Vendor.json", "new index"},
                                        {"v2/resources/profiles/Vendor/machine/Printer.json", printer}});
    const auto changed = profiles_zip({{"v3/resources/profiles/Vendor/machine/Printer.json", R"({"name":"Other"})"}});
    const auto revision = Manager::direct_profile_revision(source, initial);
    REQUIRE_FALSE(revision.empty());
    CHECK_FALSE(Manager::record_check(source, {revision, "http:1", {}, {}}, 1));
    CHECK(Manager::direct_profile_revision(source, repacked) == revision);
    CHECK_FALSE(Manager::record_check(source, {revision, "http:2", {}, {}}, 2));
    const auto next = Manager::direct_profile_revision(source, changed);
    REQUIRE(Manager::record_check(source, {next, "http:3", {}, {}}, 3));
    CHECK_FALSE(Manager::record_check(source, {next, "http:4", {}, {}}, 4));
}

TEST_CASE("Direct Prusa source checks compare the current INI data", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source;
    source.url = "https://example.org/prusa.zip";
    const std::string ini = "[print:custom]\nlayer_height = 0.2\n";
    const std::string changed = "[print:custom]\nlayer_height = 0.3\n";
    const auto zip = profiles_zip({{"Vendor/1.10.0.ini", ini}});
    const auto revision = Manager::direct_profile_revision(source, zip);
    REQUIRE_FALSE(revision.empty());
    CHECK(Manager::direct_profile_revision(source, profiles_zip({{"Vendor/1.9.0.ini", changed}, {"Vendor/1.10.0.ini", ini}})) == revision);
    CHECK(Manager::direct_profile_revision(source, profiles_zip({{"Vendor/1.10.0.ini", changed}})) != revision);

    source.url = "https://example.org/custom.INI?version=2";
    const auto direct = Manager::direct_profile_revision(source, ini);
    REQUIRE_FALSE(direct.empty());
    CHECK(Manager::direct_profile_revision(source, changed) != direct);
    CHECK(Manager::direct_profile_revision(source, "").empty());
    CHECK(Manager::direct_profile_revision(source, ini, [] { return true; }).empty());
}

TEST_CASE("Incomplete or oversized direct archives cannot replace a profile baseline", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    Slic3r::ProfileSource source;
    source.url = "https://example.org/prusa.zip";
    CHECK(Manager::direct_profile_revision(source, "not a zip").empty());
    CHECK(Manager::direct_profile_revision(source, profiles_zip({{"README.txt", "no profiles"}})).empty());
    CHECK(Manager::direct_profile_revision(source, profiles_zip({{"../outside.ini", "unexpected"}})).empty());
    CHECK(Manager::direct_profile_revision(source, profiles_zip({{"oversize.ini", std::string(8 * 1024 * 1024 + 1, 'a')}})).empty());
    const auto zip = profiles_zip({{"Vendor/1.2.3.ini", "[print:Custom]\nlayer_height = 0.2\n"}});
    size_t calls = 0;
    CHECK(Manager::direct_profile_revision(source, zip, [&] { return ++calls > 1; }).empty());
}

TEST_CASE("Profile revision metadata follows the native and Prusa import filters", "[ProfileSources][Regression]")
{
    using Manager = Slic3r::ProfileSourceManager;
    using Format = Slic3r::ProfileSource::Format;
    json tree = {{"truncated", false}, {"tree", json::array()}};
    auto add = [&](const std::string &path, const std::string &sha, const std::string &type = "blob") {
        tree["tree"].push_back({{"type", type}, {"path", path}, {"sha", sha}});
    };
    SECTION("Only canonical machine, filament and process JSON influence a native source")
    {
        add("resources/profiles", "root", "tree");
        add("resources/profiles/Vendor/machine/Printer.json", "a");
        const auto revision = Manager::github_profile_revision(Format::Orca, tree.dump());
        REQUIRE_FALSE(revision.empty());
        add("resources/profiles/Vendor.json", "vendor-index");
        add("resources/profiles/Vendor/machine/image.png", "thumbnail");
        add("build/resources/profiles/Vendor/filament/ignored.json", "duplicate");
        add("src/main.cpp", "code");
        CHECK(Manager::github_profile_revision(Format::Orca, tree.dump()) == revision);
        tree["tree"][1]["sha"] = "b";
        CHECK(Manager::github_profile_revision(Format::Orca, tree.dump()) != revision);
        tree["tree"][1]["sha"] = "a";
        add("resources/profiles/Vendor/process/Default.json", "process");
        CHECK(Manager::github_profile_revision(Format::Orca, tree.dump()) != revision);
    }
    SECTION("Standalone repositories and the newest INI in each versioned directory")
    {
        add("Vendor/1.10.0.ini", "a");
        const auto revision = Manager::github_profile_revision(Format::Prusa, tree.dump());
        REQUIRE_FALSE(revision.empty());
        add("README.md", "docs");
        add("Vendor/1.9.0.ini", "b");
        CHECK(Manager::github_profile_revision(Format::Prusa, tree.dump()) == revision);
        add("Vendor/1.11.0.ini", "c");
        const auto newer = Manager::github_profile_revision(Format::Prusa, tree.dump());
        CHECK(newer != revision);
        add("Second/Standalone.ini", "d");
        CHECK(Manager::github_profile_revision(Format::Prusa, tree.dump()) != newer);
        add("filament/PETG.json", "e");
        CHECK_FALSE(Manager::github_profile_revision(Format::Orca, tree.dump()).empty());
    }
    SECTION("Invalid or partial metadata cannot replace the baseline")
    {
        CHECK(Manager::github_profile_revision(Format::Prusa, "{").empty());
        CHECK(Manager::github_profile_revision(Format::Orca, tree.dump()).empty());
        add("Vendor/1.0.0.ini", "a");
        tree["truncated"] = true;
        CHECK(Manager::github_profile_revision(Format::Prusa, tree.dump()).empty());
        tree["truncated"] = false;
        tree["tree"][0].erase("sha");
        CHECK(Manager::github_profile_revision(Format::Prusa, tree.dump()).empty());
    }
}
