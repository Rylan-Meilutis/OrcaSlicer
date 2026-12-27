#pragma once

#include "../PrintConfig.hpp"
#include "../Config.hpp"
#include "../PlaceholderParser.hpp"
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <memory>
#include <optional>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace Slic3r {

enum class ToolMappingFailureReason { Unknown, Configuration, MissingCapture, UnsupportedMode, ScriptReplay, FileIntegrity, UnsupportedCommand, PackageMetadata, ResourceLimit };

// Only reason() is suitable for user-facing diagnostics. what() can contain
// private custom-script details and must not be shown or logged by the GUI.
class ToolMappingFailure : public std::runtime_error {
public:
    ToolMappingFailure(ToolMappingFailureReason reason, const std::string &detail)
        : std::runtime_error(detail), m_reason(reason) {}
    ToolMappingFailureReason reason() const noexcept { return m_reason; }
private:
    ToolMappingFailureReason m_reason;
};

struct GCodeTemplateEnvironment {
    DynamicConfig parser_config, external_config;
};

struct GCodeTemplateParserState {
    std::shared_ptr<const GCodeTemplateParserState> parent;
    DynamicConfig changes;
    std::vector<std::string> removed_keys;
    unsigned depth = 0;
};

// A self-contained expansion snapshot. It owns every parser input; no pointer
// into a Print, GCode writer or preset survives slicing. Only custom sections
// are replayed: the surrounding generated motion is copied verbatim.
struct GCodeTemplateSnapshot {
    std::string name, rendered;
    std::shared_ptr<const std::string> text;
    unsigned current_tool = 0;
    bool preserve_service_motion = false;
    std::shared_ptr<const GCodeTemplateEnvironment> environment;
    std::shared_ptr<const GCodeTemplateParserState> parser_state;
    std::shared_ptr<const DynamicConfig> overrides;
    std::shared_ptr<const DynamicConfig> outputs_before, outputs_after, globals_before, globals_after;
    std::shared_ptr<const std::mt19937> rng_before, rng_after;
    std::size_t owned_state_bytes = 0;
    std::set<std::string> inactive_before, inactive_after;
    std::optional<std::size_t> legacy_machine_mode_index;

    static GCodeTemplateSnapshot capture(const std::string &name, const std::string &text,
        unsigned current_tool, const PlaceholderParser &parser, const DynamicConfig *overrides,
        const DynamicConfig &outputs, const PlaceholderParser::ContextData &context,
        std::shared_ptr<const GCodeTemplateEnvironment> environment = {},
        std::shared_ptr<const std::string> shared_text = {},
        std::shared_ptr<const std::mt19937> shared_rng = {},
        const GCodeTemplateSnapshot *previous = nullptr);
    void finish(const std::string &output, const DynamicConfig &outputs,
                const PlaceholderParser::ContextData &context);
    std::size_t retained_memory_bytes(bool count_environment) const;
};

struct GCodeDispatchData {
    std::vector<GCodeTemplateSnapshot> templates;
    std::size_t memory_bytes = 0;
    bool valid = true;
    bool sealed = false;
    bool uses_bounded_service = false;
    std::uint64_t source_bytes = 0;
    std::uint64_t source_fingerprint = 0;
};

// Seal only the generator-owned, final postprocessed stream. This also protects
// unmarked native motion from edits made before dispatch preflight begins.
void seal_gcode_dispatch(std::istream &source, GCodeDispatchData &data,
                        const std::function<void()> &checkpoint = {});

struct GCodeDispatchEdit {
    std::uint64_t offset = 0;
    std::string expected, replacement;
};
struct GCodeDispatchPlan {
    std::vector<GCodeDispatchEdit> edits;
    std::uint64_t source_bytes = 0;
    std::uint64_t source_fingerprint = 14695981039346656037ULL;
};

// Preflight is read-only and bounded: preserve all motion, replay only captured
// macro spans, relocate explicitly recognised native tool operands, and replace
// metadata. Unknown native commands, modified macro spans or missing captures
// require normal regeneration. No output file is allocated during preflight.
GCodeDispatchPlan prepare_tool_mapped_gcode(std::istream &source, const GCodeDispatchData &data,
    const DynamicPrintConfig &target, const std::vector<int> &tools, const std::string &full_config,
    const std::function<void(std::uint64_t)> &progress = {});
void apply_tool_mapped_gcode(std::istream &source, std::ostream &target, const GCodeDispatchPlan &plan,
    const std::function<void(std::uint64_t)> &progress = {});

// Replays the original first to certify that all dependencies were captured,
// then evaluates with relocated runtime tool IDs and physical-slot arrays.
// Rejects state changes which would require regenerating surrounding motion.
std::string replay_tool_mapped_template(const GCodeTemplateSnapshot &snapshot,
    const DynamicPrintConfig &target, const std::vector<int> &tools, bool uses_bounded_service = false);

// A binding is emitted by the generator, never inferred by searching for "T".
// It can refer to a zero-based firmware tool or a one-based metadata slot.
// Offsets refer to the final source file, after timing/cooling post-processing.
struct GCodeToolBinding {
    std::uint64_t offset;
    std::size_t logical_tool;
    unsigned index_base = 0;
};

// Copies the motion stream and changes only certified numeric bindings.
// Rejects stale, overlapping, unsorted or out-of-range bindings. The caller
// writes a private temporary file and publishes it only after success. Progress
// reports actual source bytes consumed; exceptions from the callback cancel.
void remap_gcode_bindings(std::istream &source, std::ostream &target,
                         const std::vector<GCodeToolBinding> &bindings,
                         const std::vector<int> &tools,
                         const std::function<void(std::uint64_t)> &progress = {});

// Reuse of a sliced job is safe for an unchanged assignment only when the
// complete effective configuration also matches. Comparing nozzle diameters
// alone misses custom scripts, offsets, cooling, flow, purge and feature roles.
// Callers supply configurations applied to the same plate/model snapshot.
bool can_reuse_identity_tool_mapping(const DynamicPrintConfig &source,
                                    const DynamicPrintConfig &target,
                                    const std::vector<int> &tools);

// Compare the used material rows, not padding for unloaded physical slots.
// All unrecognised differences fail closed. A successful comparison establishes
// configuration equivalence only; custom scripts and generated tool references
// still need certified replay before a changed assignment can reuse motion.
// Optional nonempty, unique zero-based material IDs must come from the source
// slice. They permit a derived nozzle-group cache to differ only for unused
// materials; no material settings or physical nozzle checks are skipped.
bool equivalent_tool_mapping_config(const DynamicPrintConfig &source,
                                    const DynamicPrintConfig &target,
                                    const std::vector<int> &tools,
                                    const std::vector<unsigned int> *used_materials = nullptr);

} // namespace Slic3r
