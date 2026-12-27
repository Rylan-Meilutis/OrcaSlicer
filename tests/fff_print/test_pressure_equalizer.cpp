#include <catch2/catch_message.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "libslic3r/libslic3r.h"
#include "libslic3r/ExtrusionEntity.hpp"
#include "libslic3r/GCode.hpp"
#include "libslic3r/GCode/GCodeProcessor.hpp"
#include "libslic3r/GCode/PressureEqualizer.hpp"
#include "libslic3r/GCodeReader.hpp"
#include "libslic3r/Machine.hpp"
#include "libslic3r/PrintConfig.hpp"

#include <algorithm>
#include <cstddef>
#include <map>
#include <sstream>
#include <limits>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace Slic3r;

TEST_CASE("Unsmoothed arcs retain their input modal feed after linear smoothing", "[PressureEqualizer]")
{
    const bool full_circle = GENERATE(false, true);
    GCodeConfig config;
    config.filament_diameter.values = {1.75};
    config.use_relative_e_distances.value = true;
    config.max_volumetric_extrusion_rate_slope.value = .5;
    config.max_volumetric_extrusion_rate_slope_segment_length.value = 1.;
    config.extrusion_rate_smoothing_external_perimeter_only.value = false;
    std::string input = "G1 X0 Y0 Z0.2 F600\n;_EXTRUSION_ROLE:" + std::to_string(int(erInternalInfill)) + "\n";
    for (int i = 1; i <= 80; ++i) {
        input += i == 80 ? ";_EXTRUDE_SET_SPEED\n" :
            "G1 F" + std::to_string(i % 3 == 0 ? 600 : 6000) + " ;_EXTRUDE_SET_SPEED\n";
        input += "G1 X" + std::to_string(i * 4) + " Y0 E0.4\n;_EXTRUDE_END\n";
    }
    const std::string arc = full_circle ? "G2 X320 Y0 I0 J10 E0.5" : "G2 X330 Y10 I0 J10 E0.5";
    input += arc + '\n';
    PressureEqualizer filter(config, false, false);
    CHECK(filter.process_layer(LayerResult{input, 0}).nop_layer_result);
    const auto output = filter.process_layer(LayerResult::make_nop_layer_result()).gcode;
    REQUIRE(output.find(arc + '\n') != std::string::npos);
    GCodeReader reader;
    double feed = 0.;
    bool found_arc = false, reduced_feed = false;
    reader.parse_buffer(output, [&](GCodeReader&, const GCodeReader::GCodeLine& line) {
        if (line.has_f()) feed = line.f();
        if (line.cmd_is("G1") && line.has_e() && feed > 600. && feed < 6000.) reduced_feed = true;
        if (line.cmd_is("G2")) {
            found_arc = true;
            CHECK_THAT(feed, Catch::Matchers::WithinAbs(6000., 1e-6));
        }
    });
    CHECK(found_arc);
    CHECK(reduced_feed);
}

TEST_CASE("Pressure smoothing starts linear subdivisions at the actual arc endpoint", "[PressureEqualizer]")
{
    const bool relative_e = GENERATE(false, true);
    const std::string arc_command = GENERATE("G2", "G3");
    GCodeConfig config;
    config.filament_diameter.values = {1.75};
    config.use_relative_e_distances.value = relative_e;
    config.max_volumetric_extrusion_rate_slope.value = .5;
    config.max_volumetric_extrusion_rate_slope_segment_length.value = 1.;
    config.extrusion_rate_smoothing_external_perimeter_only.value = false;
    const std::string arc = arc_command + " X10 Y10 Z0.4 I0 J10 E0.5 F6000";
    std::string input = "G1 X0 Y0 Z0.2 F600\n;_EXTRUSION_ROLE:" + std::to_string(int(erInternalInfill)) +
        "\n" + arc + "\n";
    constexpr int lines = 80;
    for (int i = 1; i <= lines; ++i) {
        // The first line inherits the arc's feed; later lines force genuine
        // smoothing and subdivision rather than a pass-through-only test.
        input += i == 1 ? ";_EXTRUDE_SET_SPEED\n" :
            "G1 F" + std::to_string(i % 3 == 0 ? 600 : 6000) + " ;_EXTRUDE_SET_SPEED\n";
        input += "G1 X" + std::to_string(10 + i * 4) + " Y10 E" +
            std::to_string(relative_e ? .4 : .5 + i * .4) + "\n;_EXTRUDE_END\n";
    }
    PressureEqualizer filter(config, false, false);
    CHECK(filter.process_layer(LayerResult{input, 0}).nop_layer_result);
    const auto output = filter.process_layer(LayerResult::make_nop_layer_result()).gcode;
    REQUIRE(output.find(arc + '\n') != std::string::npos);
    GCodeReader reader;
    bool after_arc = false;
    double y = 0., z = 0., extrusion = 0.;
    std::size_t subdivisions = 0;
    reader.parse_buffer(output, [&](GCodeReader&, const GCodeReader::GCodeLine& line) {
        if (line.has_y()) y = line.y();
        if (line.has_z()) z = line.z();
        if (line.has_e()) extrusion = relative_e ? extrusion + line.e() : line.e();
        if (line.cmd_is("G2") || line.cmd_is("G3")) { after_arc = true; return; }
        if (!after_arc || !line.cmd_is("G1") || !line.has_e()) return;
        ++subdivisions;
        CHECK_THAT(y, Catch::Matchers::WithinAbs(10., .0006));
        CHECK_THAT(z, Catch::Matchers::WithinAbs(.4, 1e-6));
        if (line.has_x()) {
            CHECK(line.x() >= 10.);
            CHECK(line.x() <= 10. + lines * 4.);
        }
    });
    CHECK(subdivisions > lines);
    CHECK_THAT(extrusion, Catch::Matchers::WithinAbs(.5 + lines * .4, .001));
}

TEST_CASE("Pressure smoothing preserves private boundaries without changing toolpaths", "[PressureEqualizer]")
{
    GCodeConfig config;
    config.filament_diameter.values = {1.75};
    config.use_relative_e_distances.value = true;
    config.max_volumetric_extrusion_rate_slope.value = .5;
    config.max_volumetric_extrusion_rate_slope_segment_length.value = 1.;
    config.extrusion_rate_smoothing_external_perimeter_only.value = false;
    const std::string prefix = GENERATE(";_ORCA_INTERNAL_SOURCE:1:", ";_ORCA_INTERNAL_SECTION:1:");
    const std::string begin = prefix + "1\n";
    const std::string end = prefix + "0\n";
    std::vector<std::string> layers;
    layers.push_back("G1 X0 Y0 Z0.2 F600\n;_EXTRUSION_ROLE:" + std::to_string(int(erExternalPerimeter)) + "\n");
    for (int i = 1; i <= 180; ++i) {
        layers.back() += "G1 F" + std::to_string(i%3 == 0 ? 600 : 6000) + " ;_EXTRUDE_SET_SPEED\n";
        layers.back() += "G1 X" + std::to_string(i*4) + " Y0 E0.4\n;_EXTRUDE_END\n";
    }
    layers.push_back(""); // A marker-only layer still has to flush its tail.
    layers.push_back("G1 X724 Y0 E0.4 F600\n");
    std::map<unsigned,double> source_endpoints;
    const auto run = [&](bool marked) {
        PressureEqualizer filter(config, false, false);
        std::string output;
        unsigned source = 2;
        for (std::size_t i = 0; i < layers.size(); ++i) {
            std::string input;
            if (marked) input += begin + end;
            std::istringstream stream(layers[i]);
            std::string line;
            while (std::getline(stream,line)) {
                if (marked) {
                    input += prefix + std::to_string(source) + '\n';
                    if (line.find("G1 X") == 0 && line.find('E') != std::string::npos)
                        source_endpoints[source] = std::stod(line.substr(4));
                    ++source;
                }
                input += line + '\n';
                if (marked) input += end;
            }
            if (marked) input += begin + end;
            output += filter.process_layer(LayerResult{input,i}).gcode;
        }
        output += filter.process_layer(LayerResult::make_nop_layer_result()).gcode;
        return output;
    };
    const auto plain = run(false), marked = run(true);
    REQUIRE_FALSE(plain.empty());
    std::istringstream plain_stream(plain);
    std::string plain_line;
    std::size_t extrusion_lines = 0;
    while (std::getline(plain_stream,plain_line))
        if (plain_line.find("G1 X") == 0 && plain_line.find('E') != std::string::npos) ++extrusion_lines;
    // Exercise actual line subdivisions, not only a pass-through filter.
    REQUIRE(extrusion_lines > 181);
    std::istringstream stream(marked);
    std::string stripped, line;
    unsigned active = 0;
    std::size_t scopes = 0;
    while (std::getline(stream,line)) {
        if (line+'\n' == end) { CHECK(active != 0); active = 0; }
        else if (line.find(prefix) == 0) {
            CHECK(active == 0);
            active = unsigned(std::stoul(line.substr(line.rfind(':')+1)));
            ++scopes;
        } else {
            if (line.find("G1 X") == 0 && line.find('E') != std::string::npos) {
                const auto owner = source_endpoints.find(active);
                REQUIRE(owner != source_endpoints.end());
                const double x = std::stod(line.substr(4));
                CHECK(x > owner->second-4.);
                CHECK(x <= owner->second);
            }
            stripped += line+'\n';
        }
    }
    CHECK(active == 0);
    std::size_t expected_scopes = 2*layers.size();
    for (const auto &layer : layers)
        expected_scopes += std::count(layer.begin(),layer.end(),'\n');
    CHECK(scopes == expected_scopes);
    CHECK(stripped == plain);

    // A source scope can cross the filter's delayed layer-output boundary.
    const auto spanning = [&](bool marked) {
        PressureEqualizer filter(config, false, false);
        const auto first = filter.process_layer(LayerResult{
            (marked ? begin : "") + std::string("G1 X0 Y0 Z0.2 F600\nG1 X4 Y0 E0.4\n"),0});
        CHECK(first.nop_layer_result);
        std::string output = filter.process_layer(LayerResult{
            std::string("G1 X8 Y0 E0.4\n") + (marked ? end : ""),1}).gcode;
        output += filter.process_layer(LayerResult::make_nop_layer_result()).gcode;
        return output;
    };
    const auto spanning_plain = spanning(false), spanning_marked = spanning(true);
    REQUIRE(spanning_marked.find(begin) == 0);
    REQUIRE(spanning_marked.size() >= begin.size()+end.size());
    CHECK(spanning_marked.substr(spanning_marked.size()-end.size()) == end);
    CHECK(spanning_marked.substr(begin.size(),spanning_marked.size()-begin.size()-end.size()) == spanning_plain);
}

namespace {

// The helpers below write and read the tags of a printer that is not a Bambu one unless `bbl_tags` says it is.

// A comment line holding `tag` and its value, as the G-code generator writes it.
std::string tag_line(GCodeProcessor::ETags tag, const std::string &value, bool bbl_tags = false)
{
    return ";" + GCodeProcessor::reserved_tag(tag, bbl_tags) + value + "\n";
}

// The output of an equalizer limiting the slope of the volumetric rate to `slope` mm^3/s^2 for `layer`, the last one.
std::string equalize(double slope, bool overhang_metadata, const std::string &layer, bool bbl_tags = false)
{
    GCodeConfig config;
    config.max_volumetric_extrusion_rate_slope.value                = slope;
    config.max_volumetric_extrusion_rate_slope_segment_length.value = 2.;
    config.use_relative_e_distances.value                           = true;
    PressureEqualizer equalizer(config, overhang_metadata, bbl_tags);
    // The equalizer holds a layer back until the next one comes, here the end of the print.
    const std::string output = equalizer.process_layer(LayerResult{layer, 0, false, false, false}).gcode;
    return output + equalizer.process_layer(LayerResult::make_nop_layer_result()).gcode;
}

// The printer commands of equalized G-code, without their comments.
std::vector<std::string> equalized_commands(const std::string &gcode)
{
    std::vector<std::string> commands;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (!line.cmd().empty())
            commands.push_back(line.raw().substr(0, line.raw().find(';')));
    });
    return commands;
}

// How many comment lines of `gcode` mention `text`.
size_t comment_lines_with(const std::string &gcode, std::string_view text)
{
    size_t count = 0;
    GCodeReader reader;
    reader.parse_buffer(gcode, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (line.cmd().empty() && line.comment().find(text) != std::string_view::npos)
            ++count;
    });
    return count;
}

// The split-line layer below runs its fast line from x = 10 to here.
double split_line_end(bool slow_after) { return slow_after ? 70. : 40.; }

// At 1 mm^3/s^2 a 30 mm line cannot reach its flow at all. At 20 mm^3/s^2 the flow ramps over about 24 mm at each end
// of a 60 mm line, leaving a steady part between the ramps.
double split_line_slope(bool slow_after) { return slow_after ? 20. : 1.; }

// Lines of one cross section at 10 mm/s and 100 mm/s, the fast one marked for an overhang profile and `metadata`
// written before it, then with `slow_after` another slow line. The equalizer never adjusts the last extrusion of a
// segment, so a short move without an X word ends it.
std::string split_line_layer(bool slow_after, const std::string &metadata, bool bbl_tags = false)
{
    const std::string marker = ";" + GCodeProcessor::reserved_tag(GCodeProcessor::ETags::Overhang_Line_Apply, bbl_tags);
    std::string layer = ";_EXTRUSION_ROLE:" + std::to_string(int(erPerimeter)) + "\n"
        "G1 X0 Y0 F6000\n"
        "G1 E1 F2400\n"
        "G1 F600;_EXTRUDE_SET_SPEED\n"
        "G1 X10 Y0 E0.4\n"
        ";_EXTRUDE_END\n" + metadata +
        "G1 F6000;_EXTRUDE_SET_SPEED\n" +
        std::string(slow_after ? "G1 X70 Y0 E2.4" : "G1 X40 Y0 E1.2") + " ; inner wall" + marker + "\n"
        ";_EXTRUDE_END\n";
    if (slow_after)
        layer += "G1 F600;_EXTRUDE_SET_SPEED\n"
                 "G1 X80 Y0 E0.4\n"
                 ";_EXTRUDE_END\n";
    layer += "G1 F600;_EXTRUDE_SET_SPEED\n"
             "G1 Y1 E0.04\n"
             ";_EXTRUDE_END\n";
    return layer;
}

// How many pieces the fast line of split_line_layer() was written as, and how many of them carry the marker.
std::pair<size_t, size_t> fast_line_pieces(const std::string &output, bool slow_after)
{
    const double fast_end = split_line_end(slow_after);
    std::pair<size_t, size_t> pieces{0, 0};
    GCodeReader reader;
    reader.parse_buffer(output, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (!line.cmd_is("G1") || !line.has_e() || !line.has_x() || line.x() <= 10. + EPSILON || line.x() > fast_end + EPSILON)
            return;
        ++pieces.first;
        if (GCodeProcessor::has_inline_tag(line.comment(), GCodeProcessor::ETags::Overhang_Line_Apply))
            ++pieces.second;
    });
    return pieces;
}

// The look-back layer below writes its comments this many times between its moves.
constexpr size_t commented_moves = 103;

// Three moves, the middle one slower: with no line between them the equalizer leaves them alone at 1 mm^3/s^2, while a
// comment line between them would bring them into one of its windows. Then a run of short fast moves before a slow
// one: more than half of the look-back window once comments count.
std::string commented_layer(const std::string &comments)
{
    std::string layer = ";_EXTRUSION_ROLE:" + std::to_string(int(erSolidInfill)) + "\n"
        "G1 X0 Y0 F6000\n"
        "G1 E1 F2400\n"
        "G1 F6000;_EXTRUDE_SET_SPEED\n"
        "G1 X10 Y0 E0.4\n" + comments +
        "G1 F600\n"
        "G1 X20 Y0 E0.4\n" + comments +
        "G1 F6000\n"
        "G1 X30 Y0 E0.4\n"
        ";_EXTRUDE_END\n";
    layer += "G1 F6000;_EXTRUDE_SET_SPEED\n";
    for (int i = 1; i <= 100; ++i)
        layer += comments + "G1 X" + std::to_string(30 + i) + " Y0 E0.04\n";
    layer += comments + "G1 F600\nG1 X140 Y0 E0.4\nG1 Y1 E0.04\n;_EXTRUDE_END\n";
    return layer;
}

} // namespace

// The preview spreads an overhang profile over every piece of its G1 that carries the profile's marker. A line the
// equalizer ramps is written as several pieces, so each one must keep the marker: a fast line after a slow one only
// ramps up, and one between two slow lines also has a steady part and ramps down again.
TEST_CASE("Split extrusions keep the overhang profile marker on every piece", "[PressureEqualizer][Overhang][Regression]")
{
    const bool slow_after = GENERATE(false, true);
    CAPTURE(slow_after);
    const std::string output = equalize(split_line_slope(slow_after), true, split_line_layer(slow_after, {}));
    const auto [pieces, marked_pieces] = fast_line_pieces(output, slow_after);
    INFO(output);
    REQUIRE(pieces > 1);
    CHECK(marked_pieces == pieces);
}

// With the option off the marker can only be a comment that looks like it, which the equalizer writes as it writes any
// comment of a line it splits: on the first piece alone.
TEST_CASE("A split extrusion keeps a look-alike marker on its first piece only when the metadata is off",
          "[PressureEqualizer][Overhang][Regression]")
{
    const bool slow_after = GENERATE(false, true);
    CAPTURE(slow_after);
    const std::string output = equalize(split_line_slope(slow_after), false, split_line_layer(slow_after, {}));
    const auto [pieces, marked_pieces] = fast_line_pieces(output, slow_after);
    INFO(output);
    REQUIRE(pieces > 1);
    CHECK(marked_pieces == 1u);
}

// Overhang metadata comments sit between the moves only when the option is on. The equalizer looks back over a
// number of lines, so it must not count them, or turning the metadata on would change the ramps it writes. It tells
// them by the four tags the generator writes, which the two dialects spell differently.
TEST_CASE("Overhang metadata comments leave the equalized commands unchanged", "[PressureEqualizer][Overhang][Regression]")
{
    const bool bbl_printer = GENERATE(false, true);
    CAPTURE(bbl_printer);
    using ETags = GCodeProcessor::ETags;
    const std::string metadata = tag_line(ETags::Overhang_Z_Distance, "0.2", bbl_printer) +
        tag_line(ETags::Overhang, "100", bbl_printer) + tag_line(ETags::Overhang_Line, "4,0,0*3,100", bbl_printer) +
        tag_line(ETags::Overhang_Arc, "3,0,0,50,100", bbl_printer);
    const std::string with    = equalize(1., true, commented_layer(metadata), bbl_printer);
    const std::string without = equalize(1., true, commented_layer({}), bbl_printer);
    // All four lines are kept, each time they were written.
    CHECK(comment_lines_with(with, "OVERHANG") == 4u * commented_moves);
    CHECK(comment_lines_with(without, "OVERHANG") == 0u);
    const std::vector<std::string> commands = equalized_commands(without);
    REQUIRE_FALSE(commands.empty());
    CHECK(equalized_commands(with) == commands);
}

// With the option off the G-code carries no overhang metadata, so a comment that only looks like it, as a custom
// G-code may write, is an ordinary line: the equalizer counts it in its look-back windows like any other comment and
// ramps exactly as it does around the same comment under another name.
TEST_CASE("Comments that look like overhang metadata are ordinary lines when the metadata is off",
          "[PressureEqualizer][Overhang][Regression]")
{
    using ETags = GCodeProcessor::ETags;
    const std::string look_alike = tag_line(ETags::Overhang, "100") + tag_line(ETags::Overhang_Line, "4,0,0*3,100");
    std::string renamed = look_alike;
    const std::string_view tag_word = "OVERHANG";
    for (size_t at = renamed.find(tag_word); at != std::string::npos; at = renamed.find(tag_word, at))
        renamed.replace(at, tag_word.size(), "NOTEHANG");
    CAPTURE(look_alike, renamed);
    const std::vector<std::string> ordinary = equalized_commands(equalize(1., false, commented_layer(renamed)));
    // The comments count: without them the equalizer writes other commands.
    REQUIRE(ordinary != equalized_commands(equalize(1., false, commented_layer({}))));
    CHECK(equalized_commands(equalize(1., false, commented_layer(look_alike))) == ordinary);
}

// The preview binds an overhang profile to the next G1 that carries its marker, so the profile's lines must stay after
// the line before and in front of the first piece of the line the equalizer splits. Read back, the pieces then share
// the one profile: four equal cells, the last unsupported. The equalizer tells the lines by their tags, which the two
// dialects spell differently.
TEST_CASE("Overhang chunks stay in front of the first piece of the line they describe", "[PressureEqualizer][Overhang][Regression]")
{
    const bool slow_after  = GENERATE(false, true);
    const bool bbl_printer = GENERATE(false, true);
    CAPTURE(slow_after, bbl_printer);
    using ETags = GCodeProcessor::ETags;
    // In the order the generator writes them: the slice spacing, the scalar, then the profile it is the maximum of.
    const std::vector<std::string> metadata = {tag_line(ETags::Overhang_Z_Distance, "0.2", bbl_printer),
        tag_line(ETags::Overhang, "100", bbl_printer), tag_line(ETags::Overhang_Line, "4,0,0*3,100", bbl_printer)};
    const std::string output = equalize(split_line_slope(slow_after), true,
        split_line_layer(slow_after, metadata[0] + metadata[1] + metadata[2], bbl_printer), bbl_printer);
    const double fast_end = split_line_end(slow_after);
    INFO(output);

    constexpr size_t none = std::numeric_limits<size_t>::max();
    std::vector<std::vector<size_t>> metadata_at(metadata.size());
    size_t line_idx         = 0;
    size_t last_slow_piece  = none;
    size_t first_fast_piece = none;
    GCodeReader reader;
    reader.parse_buffer(output, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        for (size_t i = 0; i < metadata.size(); ++i)
            if (line.raw() + "\n" == metadata[i])
                metadata_at[i].push_back(line_idx);
        if (line.cmd_is("G1") && line.has_x() && line.has_e() && first_fast_piece == none) {
            if (line.x() <= 10. + EPSILON)
                last_slow_piece = line_idx;
            else
                first_fast_piece = line_idx;
        }
        ++line_idx;
    });
    REQUIRE(last_slow_piece != none);
    REQUIRE(first_fast_piece != none);
    for (size_t i = 0; i < metadata.size(); ++i) {
        CAPTURE(metadata[i]);
        REQUIRE(metadata_at[i].size() == 1);
        CHECK(metadata_at[i].front() > last_slow_piece);
        CHECK(metadata_at[i].front() < first_fast_piece);
        if (i > 0)
            CHECK(metadata_at[i].front() > metadata_at[i - 1].front());
    }

    // Read back after the start of a print in the line's role.
    GCodeProcessor processor;
    processor.set_machine(Machine::from_bambu_flag(bbl_printer));
    processor.apply_config(FullPrintConfig());
    processor.initialize_result_moves();
    processor.process_buffer("G90\nM83\nT0\n" + tag_line(ETags::Role, ExtrusionEntity::role_to_string(erPerimeter), bbl_printer) +
                             "G1 Z0.2 F600\n" + output);
    processor.finalize(false);
    const GCodeProcessorResult &result = processor.get_result();
    REQUIRE(result.overhang_line_profiles.size() == 1);
    CHECK_THAT(result.overhang_line_profiles.front().start.x(), Catch::Matchers::WithinAbs(10., 1e-3));
    CHECK_THAT(result.overhang_line_profiles.front().end.x(), Catch::Matchers::WithinAbs(fast_end, 1e-3));
    // The four cells of the fast line are each (fast_end - 10) / 4 long, so from 10 + 0.75 * (fast_end - 10) on it
    // reads 100. The scalar 100 holds for the moves after it, and nothing before the metadata reads an overhang.
    const double unsupported_from   = 10. + 0.75 * (fast_end - 10.);
    double       unsupported_length = 0.;
    result.for_each_preview_move([&](const auto &previous, const auto &current, bool) {
        if (current.type != EMoveType::Extrude)
            return;
        const double middle   = 0.5 * (previous.position.x() + current.position.x());
        const double expected = middle > unsupported_from ? 100. : 0.;
        CHECK_THAT(current.overhang_percentage, Catch::Matchers::WithinAbs(expected, 1e-3));
        // The pieces of the fast line, which runs along y = 0 up to fast_end.
        if (middle > unsupported_from && current.position.x() < fast_end + EPSILON && current.position.y() < EPSILON)
            unsupported_length += (current.position - previous.position).norm();
    });
    CHECK_THAT(unsupported_length, Catch::Matchers::WithinAbs(0.25 * (fast_end - 10.), 1e-3));
}

// Adaptive pressure advance takes a speed as the one the line starts at only when it comes right after its tag. The
// generator writes the tag, the speed, then the metadata of the line. The equalizer replaces the speed of a line it
// splits, so the new one must take the old one's place: between the tag and the metadata.
TEST_CASE("The speed of a split extrusion stays right after the pressure advance tag", "[PressureEqualizer][Overhang][Regression]")
{
    const bool slow_after  = GENERATE(false, true);
    const bool bbl_printer = GENERATE(false, true);
    CAPTURE(slow_after, bbl_printer);
    using ETags = GCodeProcessor::ETags;
    const std::string pa_change = tag_line(ETags::PA_Change, "T0 MM3MM:0.1 ACCEL:1000 BR:0 RC:0 OV:0", bbl_printer);
    const std::string metadata  = tag_line(ETags::Overhang, "100", bbl_printer) +
        tag_line(ETags::Overhang_Line, "4,0,0*3,100", bbl_printer);
    const std::string set_speed = "G1 F6000;_EXTRUDE_SET_SPEED\n";
    std::string layer = split_line_layer(slow_after, pa_change, bbl_printer);
    REQUIRE(layer.find(pa_change + set_speed) != std::string::npos);
    layer.insert(layer.find(set_speed) + set_speed.size(), metadata);
    const std::string output = equalize(split_line_slope(slow_after), true, layer, bbl_printer);
    INFO(output);
    REQUIRE(fast_line_pieces(output, slow_after).first > 1);

    const size_t tag_at = output.find(pa_change);
    REQUIRE(tag_at != std::string::npos);
    const size_t speed_at = tag_at + pa_change.size();
    REQUIRE(output.compare(speed_at, 4, "G1 F") == 0);
    // The metadata follows the speed as one block, in front of the first piece.
    const size_t metadata_at = output.find('\n', speed_at) + 1;
    CHECK(output.compare(metadata_at, metadata.size(), metadata) == 0);
    CHECK(output.compare(metadata_at + metadata.size(), 4, "G1 X") == 0);
}

// Overhang metadata closing the last layer has no line after it to ride with. The equalizer writes it when the print
// ends, once and after the moves before it, so the G-code keeps every metadata line in its place.
TEST_CASE("Overhang metadata at the end of the last layer is flushed", "[PressureEqualizer][Overhang]")
{
    const std::string metadata = tag_line(GCodeProcessor::ETags::Overhang, "5");
    const std::string output   = equalize(1., true, ";_EXTRUSION_ROLE:" + std::to_string(int(erSolidInfill)) + "\n"
        "G1 X0 Y0 F6000\n"
        "G1 E1 F2400\n"
        "G1 F600;_EXTRUDE_SET_SPEED\n"
        "G1 X10 Y0 E0.4\n"
        ";_EXTRUDE_END\n" + metadata);
    INFO(output);
    std::vector<size_t> metadata_at;
    size_t line_idx  = 0;
    size_t last_move = 0;
    size_t moves     = 0;
    GCodeReader reader;
    reader.parse_buffer(output, [&](GCodeReader &, const GCodeReader::GCodeLine &line) {
        if (line.raw() + "\n" == metadata)
            metadata_at.push_back(line_idx);
        else if (line.cmd_is("G1") && line.has_x()) {
            last_move = line_idx;
            ++moves;
        }
        ++line_idx;
    });
    REQUIRE(moves > 0);
    REQUIRE(metadata_at.size() == 1);
    CHECK(metadata_at.front() > last_move);
}
