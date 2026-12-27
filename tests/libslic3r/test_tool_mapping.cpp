#include <catch2/catch_test_macros.hpp>
#include "libslic3r/GCode/ToolMapping.hpp"
#include "libslic3r/PlaceholderParser.hpp"
#include "libslic3r/Config.hpp"
#include "libslic3r/PrintConfig.hpp"
#include <cstdint>
#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>

using namespace Slic3r;

TEST_CASE("Tall prints share exact immutable dispatch state within the capture budget", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 2);
    for (int i = 0; i < 20; ++i) parser.set("runtime_value_" + std::to_string(i), 0.);
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0., 0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string script = ";" + std::string(500, 'x') + "\nT{initial_tool}\n";
    GCodeDispatchData data;
    for (int layer = 0; layer < 3300; ++layer) {
        parser.set("layer_num", layer);
        if (layer == 1)
            for (int i = 0; i < 20; ++i) parser.set("runtime_value_" + std::to_string(i), 1.);
        for (int call = 0; call < 2; ++call) {
            auto snapshot = GCodeTemplateSnapshot::capture("layer_gcode", script, 2, parser, nullptr, outputs, context,
                data.templates.empty() ? nullptr : data.templates.front().environment,
                data.templates.empty() ? nullptr : data.templates.front().text,
                data.templates.empty() ? nullptr : data.templates.back().rng_after,
                data.templates.empty() ? nullptr : &data.templates.back());
            snapshot.finish(parser.process(script, 2, nullptr, &outputs, &context), outputs, context);
            data.memory_bytes += snapshot.retained_memory_bytes(data.templates.empty());
            data.templates.push_back(std::move(snapshot));
        }
    }
    REQUIRE(data.templates.size() == 6600);
    CHECK(data.memory_bytes < 16 * 1024 * 1024);
    CHECK(data.templates.front().text == data.templates.back().text);
    CHECK(data.templates.front().rng_before == data.templates.back().rng_after);
    CHECK(data.templates.front().outputs_before == data.templates.back().outputs_after);
    CHECK(data.templates.front().globals_before == data.templates.back().globals_after);
    // Overlapping source/destination slots are a simultaneous mapping, not
    // successive replacements: Tool 3 -> 1 must not then become Tool 2.
    CHECK(replay_tool_mapped_template(data.templates.back(), DynamicPrintConfig{}, {1, 2, 0}) ==
          ";" + std::string(500, 'x') + "\nT0\n");
}

TEST_CASE("Dispatch parser checkpoints retain removed and reintroduced exact values", "[ToolMapping]")
{
    PlaceholderParser parser;
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    std::vector<GCodeTemplateSnapshot> snapshots;
    bool checkpoint_seen = false;
    for (int i = 0; i < 100; ++i) {
        parser.set("counter", i);
        if (i % 2 == 0) parser.set("optional_value", 1. + i * 1e-12);
        else parser.config_writable().erase("optional_value");
        const std::string script = i % 2 == 0 ? "{if optional_value > 1}M106 S1{else}M106 S0{endif}\n" : "; absent\n";
        auto snapshot = GCodeTemplateSnapshot::capture("layer_gcode", script, 0, parser, nullptr, outputs, context,
            snapshots.empty() ? nullptr : snapshots.front().environment, {}, {},
            snapshots.empty() ? nullptr : &snapshots.back());
        snapshot.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
        REQUIRE(snapshot.parser_state->depth < 32);
        checkpoint_seen |= i > 0 && snapshot.parser_state->depth == 0;
        CHECK(replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {0}) ==
              (i % 2 != 0 ? "; absent\n" : i == 0 ? "M106 S0\n" : "M106 S1\n"));
        snapshots.push_back(std::move(snapshot));
    }
    CHECK(checkpoint_seen);
}

TEST_CASE("Tool replay rejects even tiny changes to surrounding extrusion state", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string script = "{e_retracted[initial_tool] = 1 + initial_tool * 0.000000000001}\n";
    auto snapshot = GCodeTemplateSnapshot::capture("machine_start_gcode", script, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {1, 0}), std::runtime_error);
}

TEST_CASE("Dispatch sharing preserves changed random states and script sources", "[ToolMapping]")
{
    PlaceholderParser parser;
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string script = ";{random(0,100000)}\n";
    auto first = GCodeTemplateSnapshot::capture("layer_gcode", script, 0, parser, nullptr, outputs, context);
    first.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(first.rng_before != first.rng_after);
    CHECK(replay_tool_mapped_template(first, DynamicPrintConfig{}, {1}) == first.rendered);
    auto second = GCodeTemplateSnapshot::capture("layer_gcode", script + "; changed\n", 0, parser, nullptr,
        outputs, context, first.environment, first.text, first.rng_after);
    CHECK(second.text != first.text);
    CHECK(second.rng_before == first.rng_after);
    second.finish(parser.process(*second.text, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(replay_tool_mapped_template(second, DynamicPrintConfig{}, {1}) == second.rendered);
    // A different caller RNG cannot accidentally inherit the reusable state.
    context.rng.discard(1);
    auto third = GCodeTemplateSnapshot::capture("layer_gcode", script, 0, parser, nullptr,
        outputs, context, first.environment, first.text, first.rng_before);
    CHECK(third.rng_before != first.rng_before);
    CHECK(*third.rng_before == context.rng);
}

TEST_CASE("Dispatch shares unchanged output states without aliasing changed values", "[ToolMapping]")
{
    PlaceholderParser parser;
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string script = "{e_retracted[0] = 0.7}\n";
    auto first = GCodeTemplateSnapshot::capture("filament_start_gcode", script, 0, parser, nullptr, outputs, context);
    first.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(first.outputs_before != first.outputs_after);
    CHECK(first.outputs_before->option<ConfigOptionFloats>("e_retracted")->get_at(0) == 0.);
    CHECK(first.outputs_after->option<ConfigOptionFloats>("e_retracted")->get_at(0) == 0.7);
    auto second = GCodeTemplateSnapshot::capture("filament_start_gcode", script, 0, parser, nullptr, outputs, context,
        first.environment, first.text, first.rng_after, &first);
    second.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(second.outputs_before == first.outputs_after);
    CHECK(second.outputs_after == second.outputs_before);
    CHECK(replay_tool_mapped_template(first, DynamicPrintConfig{}, {0, 1}) == first.rendered);
    CHECK(replay_tool_mapped_template(second, DynamicPrintConfig{}, {0, 1}) == second.rendered);
}

TEST_CASE("Dispatch never merges near-equal floating states across a script threshold", "[ToolMapping]")
{
    PlaceholderParser parser;
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{1.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    context.global_config->set_key_value("threshold_value", new ConfigOptionFloat(1.));
    const std::string script = "{if threshold_value > 1}M106 S1{else}M106 S0{endif}\n";
    auto first = GCodeTemplateSnapshot::capture("layer_gcode", script, 0, parser, nullptr, outputs, context);
    first.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{1. + 1e-12});
    context.global_config->set_key_value("threshold_value", new ConfigOptionFloat(1. + 1e-12));
    auto second = GCodeTemplateSnapshot::capture("layer_gcode", script, 0, parser, nullptr, outputs, context,
        first.environment, first.text, first.rng_after, &first);
    second.finish(parser.process(script, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(second.outputs_before != first.outputs_after);
    CHECK(second.globals_before != first.globals_after);
    CHECK(replay_tool_mapped_template(first, DynamicPrintConfig{}, {0}) == "M106 S0\n");
    CHECK(replay_tool_mapped_template(second, DynamicPrintConfig{}, {0}) == "M106 S1\n");
}

TEST_CASE("Identity dispatch reuse requires the entire effective configuration to match", "[ToolMapping]")
{
    DynamicPrintConfig source;
    source.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.4, 0.4});
    source.set_key_value("machine_start_gcode", new ConfigOptionString("T0\nM151 T500\n"));
    auto target = source;
    CHECK(can_reuse_identity_tool_mapping(source, target, {0, 1}));
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {1, 0}));
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {-1, 1}));
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {}));
    target.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.4, 0.6});
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {0, 1}));
    target = source;
    target.set_key_value("machine_start_gcode", new ConfigOptionString("T1\nM151 T500\n"));
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {0, 1}));
    target = source;
    target.set_key_value("filament_flow_ratio", new ConfigOptionFloats{1., 0.98});
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {0, 1}));
    CHECK_FALSE(can_reuse_identity_tool_mapping(target, source, {0, 1}));
}

TEST_CASE("Bound tool substitution leaves motion and literal printer commands untouched", "[ToolMapping]")
{
    const std::string original = "T0\nM151 T500\nM104 T1 S265\n; filament 2\nT0 ; literal custom command\nG1 X10 Y20 E.2\n";
    const std::vector<GCodeToolBinding> bindings{
        {1, 0}, {original.find("T1") + 1, 1}, {original.find("filament 2") + 9, 1, 1}};
    std::istringstream source(original);
    std::ostringstream target;
    std::vector<std::uint64_t> progress;
    remap_gcode_bindings(source, target, bindings, {12, 7},
        [&](std::uint64_t bytes) { progress.push_back(bytes); });
    CHECK(target.str() == "T12\nM151 T500\nM104 T7 S265\n; filament 8\nT0 ; literal custom command\nG1 X10 Y20 E.2\n");
    REQUIRE_FALSE(progress.empty());
    CHECK(progress.back() == original.size());
    for (std::size_t i = 1; i < progress.size(); ++i) CHECK(progress[i] >= progress[i-1]);
}

TEST_CASE("Dispatch equivalence checks used material rows and destination nozzle properties", "[ToolMapping]")
{
    DynamicPrintConfig source;
    source.set_key_value("filament_map", new ConfigOptionInts{1, 2});
    source.set_key_value("filament_type", new ConfigOptionStrings{"ASA", "TPU"});
    source.set_key_value("filament_flow_ratio", new ConfigOptionFloats{1., 0.98});
    source.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.4, 0.4, 0.4});
    source.set_key_value("sparse_infill_filament_id", new ConfigOptionInt(1));
    auto target = source;
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {1, 0}));
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3});
    target.set_key_value("filament_type", new ConfigOptionStrings{"ASA", "TPU", "ASA"});
    target.set_key_value("filament_flow_ratio", new ConfigOptionFloats{1., 0.98, 1.});
    CHECK(can_reuse_identity_tool_mapping(source, target, {0, 1}));

    target.set_key_value("filament_type", new ConfigOptionStrings{"TPU", "ASA", "ASA"});
    target.set_key_value("filament_flow_ratio", new ConfigOptionFloats{0.98, 1., 1.});
    target.set_key_value("sparse_infill_filament_id", new ConfigOptionInt(3));
    CHECK(equivalent_tool_mapping_config(source, target, {2, 0}));
    CHECK_FALSE(can_reuse_identity_tool_mapping(source, target, {2, 0}));
    source.set_key_value("filament_settings_id", new ConfigOptionStrings{"ASA preset", "TPU preset"});
    target.set_key_value("filament_settings_id", new ConfigOptionStrings{"TPU preset", "ASA preset", "ASA preset"});
    source.set_key_value("filament_ids", new ConfigOptionStrings{"ASA id", "TPU id"});
    target.set_key_value("filament_ids", new ConfigOptionStrings{"TPU id", "ASA id", "ASA id"});
    source.set_key_value("filament_self_index", new ConfigOptionInts{1, 2});
    target.set_key_value("filament_self_index", new ConfigOptionInts{1, 2, 3});
    CHECK(equivalent_tool_mapping_config(source, target, {2, 0}));
    target.set_key_value("filament_self_index", new ConfigOptionInts{1, 1, 2});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {2, 0}));
    target.set_key_value("filament_self_index", new ConfigOptionInts{1, 2, 3});
    target.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.4, 0.4, 0.6});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {2, 0}));
    target.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.4, 0.4, 0.4});
    target.set_key_value("sparse_infill_filament_id", new ConfigOptionInt(1));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {2, 0}));
    target.set_key_value("sparse_infill_filament_id", new ConfigOptionInt(3));
    target.set_key_value("filament_flow_ratio", new ConfigOptionFloats{0.98, 1., 0.9});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {2, 0}));
    target.set_key_value("filament_flow_ratio", new ConfigOptionFloats{0.98, 1., 1.});
    // Logical materials may share one nozzle-property row during preview,
    // without being a single-extruder multi-material printer.
    source.set_key_value("filament_map", new ConfigOptionInts{1, 1});
    CHECK(equivalent_tool_mapping_config(source, target, {2, 0}));
    source.set_key_value("nozzle_diameter", new ConfigOptionFloats{0.6, 0.4, 0.4});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, {2, 0}));
}

TEST_CASE("Custom tool templates replay expressions without rewriting literal command parameters", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    parser.set("current_filament_id", 1);
    parser.set("current_hotend", 0);
    parser.set("nozzle_temperature", new ConfigOptionInts{265, 220});
    parser.set("is_extruder_used", new ConfigOptionBools{true, true});
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text =
        "M151 W255 D0 T500\n"
        "T{initial_tool} S1 L2 D0\n"
        "M104 T{initial_tool} S{nozzle_temperature[initial_tool]}\nM104 T{current_hotend} S220\n"
        "{if is_extruder_used[0]}M976 A 0:0:{nozzle_temperature[0]}\n{endif}"
        "{if is_extruder_used[2]}M976 A 2:2:{nozzle_temperature[2]}\n{endif}";
    // Physical-slot loops already see the printer's full capacity when slicing.
    parser.set("nozzle_temperature", new ConfigOptionInts{265, 220, 0});
    parser.set("is_extruder_used", new ConfigOptionBools{true, true, false});
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0., 0.});
    auto snapshot = GCodeTemplateSnapshot::capture("machine_start_gcode", text, 0, parser, nullptr, outputs, context);
    const auto rendered = parser.process(text, 0, nullptr, &outputs, &context);
    snapshot.finish(rendered, outputs, context);
    DynamicPrintConfig target;
    target.set_key_value("filament_type", new ConfigOptionStrings{"TPU", "ASA", "ASA"});
    target.set_key_value("nozzle_temperature", new ConfigOptionInts{220, 265, 265});
    const auto mapped = replay_tool_mapped_template(snapshot, target, {2, 0});
    CHECK(mapped.find("M151 W255 D0 T500") != std::string::npos);
    CHECK(mapped.find("T2 S1 L2 D0") != std::string::npos);
    CHECK(mapped.find("M104 T2 S265") != std::string::npos);
    CHECK(mapped.find("M104 T0 S220") != std::string::npos);
    CHECK(mapped.find("M976 A 0:0:220") != std::string::npos);
    CHECK(mapped.find("M976 A 2:2:265") != std::string::npos);
    CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, target, {0, 0}), std::invalid_argument);
    snapshot.rendered += "changed";
    CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, target, {2, 0}), std::runtime_error);
}

TEST_CASE("Dispatch checks device values after padding physical slots, not their project split counts", "[ToolMapping][Regression]")
{
    DynamicPrintConfig source;
    source.set_key_value("filament_map", new ConfigOptionInts{1, 1, 3});
    source.set_key_value("filament_dev_value_count", new ConfigOptionStrings{"filament_dev_ams_drying_temperature:1,1,1"});
    source.set_key_value("filament_dev_ams_drying_temperature", new ConfigOptionFloats{60., 60., 50.});
    DynamicPrintConfig target;
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3, 4, 5, 6, 7, 8});
    target.set_key_value("filament_dev_value_count", new ConfigOptionStrings{"filament_dev_ams_drying_temperature:1,1,1,1,1,1,1,1"});
    target.set_key_value("filament_dev_ams_drying_temperature", new ConfigOptionFloats{50., 60., 60., 60., 60., 60., 60., 60.});
    const std::vector<int> tools{1, 2, 0};
    CHECK(equivalent_tool_mapping_config(source, target, tools));
    auto &temperatures = target.option<ConfigOptionFloats>("filament_dev_ams_drying_temperature")->values;
    temperatures[0] = 60.;
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
    temperatures[0] = 50.;
    temperatures.push_back(60.); // More than one value per slot needs a separate mapping.
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
}

TEST_CASE("Dispatch ignores unused derived nozzle groups only with explicit slice usage", "[ToolMapping]")
{
    DynamicPrintConfig source;
    source.set_key_value("filament_map", new ConfigOptionInts{1, 1});
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 1});
    source.set_key_value("nozzle_diameter", new ConfigOptionFloats(std::vector<double>(8, 0.4)));
    auto target = source;
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3, 4, 5, 6, 7, 8});
    target.set_key_value("filament_nozzle_map", new ConfigOptionInts(std::vector<int>(8, 0)));
    const std::vector<int> tools{4, 0};
    const std::vector<unsigned int> used{0}, both{0, 1}, empty, invalid{2}, repeated{0, 0};
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
    CHECK(equivalent_tool_mapping_config(source, target, tools, &used));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &both));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &empty));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &invalid));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &repeated));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{1, 0});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &used));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 8});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &used));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 1});
    target.option<ConfigOptionFloats>("nozzle_diameter")->values[4] = 0.6;
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools, &used));
}

TEST_CASE("Dispatch accepts only unresolved or static physical nozzle maps", "[ToolMapping]")
{
    DynamicPrintConfig source;
    source.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3});
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 0, 0});
    source.set_key_value("nozzle_diameter", new ConfigOptionFloats(std::vector<double>(8, 0.4)));
    source.set_key_value("enable_filament_dynamic_map", new ConfigOptionBool(false));
    auto target = source;
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3, 4, 5, 6, 7, 8});
    target.set_key_value("filament_nozzle_map", new ConfigOptionInts(std::vector<int>(8, 0)));
    const std::vector<int> tools{1, 2, 4};
    CHECK(equivalent_tool_mapping_config(source, target, tools));
    // Source after processing versus target before processing is the GUI path.
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 1, 2});
    CHECK(equivalent_tool_mapping_config(source, target, tools));
    target.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 1, 2, 3, 4, 5, 6, 7});
    CHECK(equivalent_tool_mapping_config(source, target, tools));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 0, 0});
    CHECK(equivalent_tool_mapping_config(source, target, tools));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 2, 1});
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
    source.set_key_value("filament_nozzle_map", new ConfigOptionInts{0, 1, 2});
    source.set_key_value("enable_filament_dynamic_map", new ConfigOptionBool(true));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
    source.set_key_value("enable_filament_dynamic_map", new ConfigOptionBool(false));
    target.set_key_value("enable_filament_dynamic_map", new ConfigOptionBool(true));
    CHECK_FALSE(equivalent_tool_mapping_config(source, target, tools));
}

TEST_CASE("Tool replay relocates first-layer lists and effective retract aliases", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("first_tools", new ConfigOptionInts{1, 0});
    parser.set("first_filaments", new ConfigOptionInts{0, 1});
    parser.set("initial_tool", 0);
    parser.set("retract_length", new ConfigOptionFloats{0.7, 1.2});
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "T{first_tools[0]}\nT{first_filaments[0]}\nG1 E-{retract_length[initial_tool]}\n";
    auto snapshot = GCodeTemplateSnapshot::capture("machine_start_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {2, 4}) == "T4\nT2\nG1 E-0.7\n");
}

TEST_CASE("Bounded service dispatch remaps calibrated tools without changing native service commands", "[ToolMapping][Service]")
{
    const auto replay = [](const std::string &name, const std::string &text, bool service = true) {
        PlaceholderParser parser;
        parser.set("initial_tool", 0);
        parser.set("first_tools", new ConfigOptionInts{0, 1});
        DynamicConfig outputs;
        PlaceholderParser::ContextData context;
        context.global_config = std::make_unique<DynamicConfig>();
        auto snapshot = GCodeTemplateSnapshot::capture(name, text, 0, parser, nullptr, outputs, context);
        snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
        return replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {2, 4}, service);
    };
    const std::string startup = "G427 T{first_tools[0]},{first_tools[1]} R2 P3\nT{initial_tool} S1 L2 D0\n";
    CHECK(replay("machine_start_gcode", startup) == "G427 T2,4 R2 P3\nT2 S1 L2 D0\n");
    CHECK_THROWS_AS(replay("machine_start_gcode", "G427 T0,1 R2 P3\n"), std::runtime_error);
    CHECK_THROWS_AS(replay("machine_start_gcode", startup + "M218 T0 Z1\n"), std::runtime_error);
    CHECK(replay("change_filament_gcode", "T{initial_tool} S1 L0 D0\n") == "T2 S1 L0 D0\n");
    CHECK_THROWS_AS(replay("change_filament_gcode", "T{initial_tool} S1 L{initial_tool} D0\n"), std::runtime_error);
    CHECK_THROWS_AS(replay("change_filament_gcode", "T0 S1 L0 D0\n"), std::runtime_error);
    CHECK_THROWS_AS(replay("filament_start_gcode", "M218 T{initial_tool} Z1\n"), std::runtime_error);
    CHECK(replay("machine_start_gcode", "G28\nT{initial_tool}\n", false) == "G28\nT2\n");
}

TEST_CASE("Remapping above a completed curved roof preserves station commands without a startup calibration", "[ToolMapping][Service]")
{
    const auto replay = [](const std::string &text, bool checked = true) {
        PlaceholderParser parser;
        parser.set("next_extruder", 0);
        DynamicConfig outputs;
        PlaceholderParser::ContextData context;
        context.global_config = std::make_unique<DynamicConfig>();
        auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
        snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
        snapshot.preserve_service_motion = checked;
        return replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {2, 4});
    };
    const std::string park = "G27 W3 Z0.2 P2 R8 V45 A1\n";
    const std::string restore = "G0 Z14.4\nM572 S0.02\nM142 S40\n";
    CHECK(replay(park + "T{next_extruder} S1 L0 D0\n" + restore) == park + "T2 S1 L0 D0\n" + restore);
    const std::string branch = park + "T{next_extruder} S1 L{next_extruder} D0\n" + restore;
    CHECK_THROWS_AS(replay(branch), std::runtime_error);
    CHECK_THROWS_AS(replay("T{next_extruder}\n{if next_extruder > 0}PARK_HEAD\n{endif}"), std::runtime_error);
    CHECK(replay(branch, false) == park + "T2 S1 L2 D0\n" + restore);
}

TEST_CASE("Remapping a calibrated service station keeps the protected return Z", "[ToolMapping][Service]")
{
    PlaceholderParser parser;
    parser.set("next_extruder", 1);
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "T{next_extruder} S1 L0 D0\nG0 Z2.4\n";
    auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    GCodeDispatchData data;
    data.uses_bounded_service = true;
    data.templates.push_back(snapshot);
    const std::string before = "G1 Z5.6\n; ORCA_DISPATCH_BEGIN 0\n";
    const std::string after = "G1 Z5.6\n; ORCA_DISPATCH_END 0\nG1 X20 Y51\n";
    const std::string original = before + "T1 S1 L0 D0\n" + after;
    std::istringstream seal(original), preflight(original), source(original);
    seal_gcode_dispatch(seal, data);
    DynamicPrintConfig target;
    target.set_key_value("gcode_flavor", new ConfigOptionEnum<GCodeFlavor>(gcfMarlinFirmware));
    const auto plan = prepare_tool_mapped_gcode(preflight, data, target, {2, 4}, "");
    std::ostringstream result;
    apply_tool_mapped_gcode(source, result, plan);
    CHECK(result.str() == before + "T4 S1 L0 D0\n" + after);
}

TEST_CASE("Custom tool replay rejects changes to surrounding extrusion state", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0., 0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "{e_retracted[initial_tool] = initial_tool + 1}T{initial_tool}\n";
    auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    DynamicPrintConfig target;
    target.set_key_value("filament_type", new ConfigOptionStrings{"ASA", "ASA"});
    CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, target, {1, 0}), std::runtime_error);
}

TEST_CASE("Fast dispatch preserves motion while replaying macros and remapping native tool operands", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "M151 W255 D0 T500\nT{initial_tool} S1 L2 D0\nM106 S200\nM555 X0 Y0 W20 H20\n";
    auto snapshot = GCodeTemplateSnapshot::capture("machine_start_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    GCodeDispatchData data;
    data.templates.push_back(snapshot);
    auto processed_macro = snapshot.rendered;
    processed_macro.insert(processed_macro.find("M106 S200"), "M106 S255 ; enable fan\n");
    processed_macro.insert(processed_macro.find("T0 S1"), "M73 P4 R12\n");
    processed_macro += "M73 P5 R12\n";
    processed_macro.replace(processed_macro.find("M555 X0 Y0 W20 H20"), std::string("M555 X0 Y0 W20 H20").size(),
                            "M555 X1.0000 Y2.0000 W22.0000 H23.0000");
    const std::string motion = "G1 X10.125 Y20.250 Z.2 E.424 F1200 ; external perimeter\n";
    const std::string original = "; ORCA_DISPATCH_BEGIN 0\n" + processed_macro + "; ORCA_DISPATCH_END 0\n"
        "T0\nM104 T1 S220\nM204 P7000 R2500 T7000\nM205 S0 T0\n" + motion +
        "; filament: 1,2\n; CONFIG_BLOCK_START\n; filament_type = ASA;TPU\n; CONFIG_BLOCK_END\n"
        "; filament used [mm] = 12.5, 3.25\n";
    DynamicPrintConfig target;
    target.set_key_value("gcode_flavor", new ConfigOptionEnum<GCodeFlavor>(gcfMarlinFirmware));
    target.set_key_value("filament_type", new ConfigOptionStrings{"TPU", "ASA", "ASA"});
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3});
    std::istringstream generated(original);
    seal_gcode_dispatch(generated, data);
    std::istringstream input(original);
    const auto plan = prepare_tool_mapped_gcode(input, data, target, {2, 0},
        "; filament_type = TPU;ASA;ASA\n; filament_nozzle_map = 0,0,0\n");
    CHECK(plan.source_bytes == original.size());
    std::istringstream source(original);
    std::ostringstream mapped;
    apply_tool_mapped_gcode(source, mapped, plan);
    CHECK(mapped.str().find(motion) != std::string::npos);
    CHECK(mapped.str().find("M151 W255 D0 T500\nM73 P4 R12\nT2 S1 L2 D0\n") != std::string::npos);
    CHECK(mapped.str().find("M73 P5 R12\n; ORCA_DISPATCH_END") != std::string::npos);
    CHECK(mapped.str().find("T2 S1 L2 D0\nM106 S255 ; enable fan\nM106 S200\n") != std::string::npos);
    CHECK(mapped.str().find("T2\nM104 T0 S220\n") != std::string::npos);
    CHECK(mapped.str().find("M204 P7000 R2500 T7000\nM205 S0 T0\n") != std::string::npos);
    CHECK(mapped.str().find("M555 X1.0000 Y2.0000 W22.0000 H23.0000\n") != std::string::npos);
    CHECK(mapped.str().find("; filament: 3,1\n") != std::string::npos);
    CHECK(mapped.str().find("; filament used [mm] = 3.25, 0, 12.5\n") != std::string::npos);
    CHECK(mapped.str().find("; filament_type = TPU;ASA;ASA\n") != std::string::npos);
    CHECK(mapped.str().find("; filament_nozzle_map = 0,1,2\n") != std::string::npos);

    auto rewritten_macro = original;
    rewritten_macro.replace(rewritten_macro.find("T0 S1"), std::string("T0 S1").size(), "T9 S1");
    auto rewritten_data = data;
    std::istringstream rewritten_seal(rewritten_macro);
    seal_gcode_dispatch(rewritten_seal, rewritten_data);
    std::istringstream rewritten_input(rewritten_macro);
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(rewritten_input, rewritten_data, target, {2, 0},
        "; filament_type = TPU;ASA;ASA\n"), std::runtime_error);

    auto changed = original;
    changed.replace(changed.find("X10.125"), 7, "X90.125");
    std::istringstream stale(changed);
    std::ostringstream discarded;
    CHECK_THROWS_AS(apply_tool_mapped_gcode(stale, discarded, plan), std::runtime_error);
    std::istringstream edited_before_preflight(changed);
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(edited_before_preflight, data, target, {2, 0},
        "; filament_type = TPU;ASA;ASA\n"), std::runtime_error);
    std::istringstream cancel_source(original);
    std::ostringstream cancel_target;
    CHECK_THROWS_AS(apply_tool_mapped_gcode(cancel_source, cancel_target, plan,
        [](std::uint64_t) { throw std::runtime_error("cancelled"); }), std::runtime_error);
}

TEST_CASE("Template edits retain relocated cooling and split motions without cascading substitutions", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    parser.set("next_extruder", 1);
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "T{initial_tool}\nG1 X10 E1 F1200\nM106 S200\nT{next_extruder}\n";
    auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    const std::string split_motion = "G1 X5 E.5 F1200\nM106 S200\nG1 X10 E.5 F1200\n";
    const std::string processed = "T0\n" + split_motion + "T1\n";
    DynamicPrintConfig target;
    target.set_key_value("gcode_flavor", new ConfigOptionEnum<GCodeFlavor>(gcfMarlinFirmware));
    const auto remap = [&](const std::string &body) {
        GCodeDispatchData data;
        data.templates.push_back(snapshot);
        const auto original = "; ORCA_DISPATCH_BEGIN 0\n" + body + "; ORCA_DISPATCH_END 0\n";
        std::istringstream seal(original);
        seal_gcode_dispatch(seal, data);
        std::istringstream preflight(original);
        const auto plan = prepare_tool_mapped_gcode(preflight, data, target, {1, 0}, "");
        std::istringstream input(original);
        std::ostringstream output;
        apply_tool_mapped_gcode(input, output, plan);
        return output.str();
    };
    // Changing T0 to T1 must not subsequently remap that newly-written T1.
    CHECK(remap(processed) == "; ORCA_DISPATCH_BEGIN 0\nT1\n" + split_motion + "T0\n; ORCA_DISPATCH_END 0\n");
    CHECK_THROWS_AS(remap(processed + "T0\n"), std::runtime_error);
    CHECK_THROWS_AS(remap(split_motion + "T1\n"), std::runtime_error);
    auto rewritten = processed;
    rewritten.replace(0, 3, "T9\n");
    CHECK_THROWS_AS(remap(rewritten), std::runtime_error);
}

TEST_CASE("Custom tool replay rejects changed RME cleaning parking and driver control", "[ToolMapping]")
{
    for (const std::string command : {"G12 S", "G27 Z", "G4 P", "M906 P", "M569 S", "M593 F"}) {
        PlaceholderParser parser;
        parser.set("initial_tool", 0);
        DynamicConfig outputs;
        PlaceholderParser::ContextData context;
        context.global_config = std::make_unique<DynamicConfig>();
        const auto text = command + "{initial_tool}\n";
        auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
        snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
        CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {1}), std::runtime_error);
    }
}

TEST_CASE("Tool replay retains effective material retraction overrides", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 0);
    parser.set("retraction_length", new ConfigOptionFloats{0.7});
    DynamicConfig outputs;
    outputs.set_key_value("e_retracted", new ConfigOptionFloats{0.});
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    const std::string text = "T{initial_tool}\n{e_retracted[initial_tool] = retraction_length[initial_tool]}";
    auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    DynamicPrintConfig target;
    target.set_key_value("filament_map", new ConfigOptionInts{1, 2, 3});
    target.set_key_value("retraction_length", new ConfigOptionFloats{1., 1., 1.});
    target.set_key_value("filament_retraction_length", new ConfigOptionFloatsNullable{1., 1., 0.7});
    CHECK(replay_tool_mapped_template(snapshot, target, {2}) == "T2\n");
    target.set_key_value("filament_retraction_length", new ConfigOptionFloatsNullable{1., 1., 0.9});
    CHECK_THROWS_AS(replay_tool_mapped_template(snapshot, target, {2}), std::runtime_error);
}

TEST_CASE("Tool replay relocates both first-layer bed temperature aliases", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("initial_tool", 2);
    parser.set("first_layer_bed_temperature", new ConfigOptionInts{115, 110, 50});
    parser.set("bed_temperature_initial_layer", new ConfigOptionInts{115, 110, 50});
    const std::string text = "T{initial_tool}\n"
        "M140 S{first_layer_bed_temperature[initial_tool]}\n"
        "M190 R{bed_temperature_initial_layer[initial_tool]}\n"
        "{if bed_temperature_initial_layer[initial_tool] <= 60}G4 P20\n{endif}";
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    auto snapshot = GCodeTemplateSnapshot::capture("machine_start_gcode", text, 2, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 2, nullptr, &outputs, &context), outputs, context);
    const auto mapped = replay_tool_mapped_template(snapshot, DynamicPrintConfig{}, {1, 2, 4});
    CHECK(mapped.find("T4\n") != std::string::npos);
    CHECK(mapped.find("M140 S50\n") != std::string::npos);
    CHECK(mapped.find("M190 R50\n") != std::string::npos);
    CHECK(mapped.find("G4 P20\n") != std::string::npos);
}

TEST_CASE("Tool replay retains implicit machine modes without changing explicit mode indices", "[ToolMapping]")
{
    PlaceholderParser parser;
    parser.set("machine_max_acceleration_e", new ConfigOptionFloats{5000., 2500.});
    parser.set("initial_tool", 0);
    const std::string text = "T{initial_tool}\nM201 E[machine_max_acceleration_e]\nM201 E[machine_max_acceleration_e_1]\n";
    // Normal generation remains backward-compatible: its implicit legacy
    // index is still the supplied tool. Only certified replay pins that index.
    CHECK(parser.process("[machine_max_acceleration_e]", 1) == "2500");
    DynamicConfig outputs;
    PlaceholderParser::ContextData context;
    context.global_config = std::make_unique<DynamicConfig>();
    auto snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    DynamicPrintConfig target;
    target.set_key_value("machine_max_acceleration_e", new ConfigOptionFloats{5000., 2500.});
    CHECK(replay_tool_mapped_template(snapshot, target, {1}) == "T1\nM201 E5000\nM201 E2500\n");

    context.legacy_machine_mode_index = 1;
    snapshot = GCodeTemplateSnapshot::capture("change_filament_gcode", text, 0, parser, nullptr, outputs, context);
    snapshot.finish(parser.process(text, 0, nullptr, &outputs, &context), outputs, context);
    CHECK(replay_tool_mapped_template(snapshot, target, {1}) == "T1\nM201 E2500\nM201 E2500\n");
}

TEST_CASE("Fast dispatch refuses unproven commands and transformed macro spans", "[ToolMapping]")
{
    DynamicPrintConfig target;
    target.set_key_value("gcode_flavor", new ConfigOptionEnum<GCodeFlavor>(gcfMarlinFirmware));
    GCodeDispatchData data;
    std::istringstream seal_source("M151 T500\nG1 X0\n");
    seal_gcode_dispatch(seal_source, data);
    std::istringstream unknown("M151 T500\nG1 X0\n");
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(unknown, data, target, {1}, ""), std::runtime_error);
    std::istringstream malformed("T0.5\n");
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(malformed, data, target, {1}, ""), std::runtime_error);
    std::istringstream missing("; ORCA_DISPATCH_BEGIN 0\nT0\n; ORCA_DISPATCH_END 0\n");
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(missing, data, target, {1}, ""), std::runtime_error);
    target.set_key_value("post_process", new ConfigOptionStrings{"script.sh"});
    std::istringstream postprocessed("T0\n");
    CHECK_THROWS_AS(prepare_tool_mapped_gcode(postprocessed, data, target, {1}, ""), std::runtime_error);
}

TEST_CASE("Fast dispatch reports fixed failure categories without exposing script details", "[ToolMapping]")
{
    DynamicPrintConfig target;
    target.set_key_value("gcode_flavor", new ConfigOptionEnum<GCodeFlavor>(gcfMarlinFirmware));
    GCodeDispatchData data;
    const auto reason = [&](const std::string &text) {
        std::istringstream input(text);
        try {
            prepare_tool_mapped_gcode(input, data, target, {1}, "");
        } catch (const ToolMappingFailure &failure) {
            return failure.reason();
        }
        return ToolMappingFailureReason::Unknown;
    };
    CHECK(reason("G1 X0\n") == ToolMappingFailureReason::MissingCapture);
    std::istringstream seal_source("G1 X0\n");
    seal_gcode_dispatch(seal_source, data);
    CHECK(reason("G1 X1\n") == ToolMappingFailureReason::FileIntegrity);
    CHECK(reason("M151 T500\n") == ToolMappingFailureReason::UnsupportedCommand);
    CHECK(reason("T99\n") == ToolMappingFailureReason::UnsupportedCommand);
    CHECK(reason(std::string(1024 * 1024 + 1, ';')) == ToolMappingFailureReason::ResourceLimit);
    CHECK(reason("; ORCA_DISPATCH_BEGIN 0\n") == ToolMappingFailureReason::FileIntegrity);
    target.set_key_value("post_process", new ConfigOptionStrings{"private-script.sh"});
    CHECK(reason("G1 X0\n") == ToolMappingFailureReason::UnsupportedMode);
}

TEST_CASE("Bound tool substitution rejects stale or ambiguous bindings and cancels copying", "[ToolMapping]")
{
    const auto rewrite = [](const std::string &text, const std::vector<GCodeToolBinding> &bindings,
                            const std::vector<int> &tools) {
        std::istringstream source(text);
        std::ostringstream target;
        remap_gcode_bindings(source, target, bindings, tools);
        return target.str();
    };
    CHECK_THROWS_AS(rewrite("T0\n", {{1,0}}, {}), std::invalid_argument);
    CHECK_THROWS_AS(rewrite("T0\n", {{1,0}}, {1,1}), std::invalid_argument);
    CHECK_THROWS_AS(rewrite("T0\n", {{1,0}}, {-1}), std::invalid_argument);
    CHECK_THROWS_AS(rewrite("T0\n", {{1,1}}, {1}), std::invalid_argument);
    CHECK_THROWS_AS(rewrite("T0\n", {{1,0}, {1,0}}, {1}), std::invalid_argument);
    CHECK_THROWS_AS(rewrite("T1\n", {{1,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T0\n", {{100,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T01\n", {{1,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T10\n", {{2,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T-0\n", {{2,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T+0\n", {{2,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T0.5\n", {{1,0}}, {1}), std::runtime_error);
    CHECK_THROWS_AS(rewrite("T.0\n", {{2,0}}, {1}), std::runtime_error);
    std::istringstream source(std::string(200000, 'x'));
    std::ostringstream target;
    CHECK_THROWS_AS(remap_gcode_bindings(source, target, {}, {0}, [](std::uint64_t bytes) {
        if (bytes >= 65536) throw std::runtime_error("cancelled");
    }), std::runtime_error);
    CHECK(target.str().size() == 65536);
}
