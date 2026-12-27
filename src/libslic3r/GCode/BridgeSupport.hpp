#pragma once

#include <memory>
#include <vector>

namespace Slic3r {
class ExtrusionPath;
class Layer;
class PrintRegionConfig;

// One cache per writer. Support and deck masks live in object coordinates
// and may be shared by translated instances, never by separate objects.
class BridgeSupport {
public:
    BridgeSupport();
    ~BridgeSupport();
    void reset();

    struct Adjustment {
        double speed_factor = 1.;
        bool   ease_cooling = false;
    };
    // Entry i applies to the move from point i to point i+1. A positive
    // cooling_run_mm requests sustained, well-supported runs as well as
    // speed factors. Both use the same pass over the underlying deposits.
    std::vector<Adjustment> adjustments(const Layer &layer, const ExtrusionPath &path, unsigned filament,
                                        const PrintRegionConfig &config, bool emit_arcs, double cooling_run_mm = 0.);
    bool fully_seated(const Layer &layer, const ExtrusionPath &path, unsigned filament, bool emit_arcs);
    bool near_deck(const Layer &layer, const ExtrusionPath &path, int top_layers, bool emit_arcs);

private:
    struct Index;
    std::unique_ptr<Index> m_support;
    const Index *index(const Layer &layer, const ExtrusionPath &path, unsigned filament, bool emit_arcs);
};
} // namespace Slic3r
