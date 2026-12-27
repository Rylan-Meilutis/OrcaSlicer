#pragma once

#include "../Line.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <tuple>
#include <vector>

namespace Slic3r {

class ExtrusionEntity;
class ExtrusionPath;

// One per export, in deposition order. Only adjacent wall visits can carry
// local history forward, even when an island splits or changes print order.
class WallTiming
{
public:
    using Region = std::array<size_t, 4>; // object, instance, tool, print region
    using Entities = std::vector<const ExtrusionEntity *>;
    using Speed = std::function<double(const ExtrusionPath &)>;
    using Seated = std::function<bool(const ExtrusionEntity &)>;

    struct Thermal {
        double nozzle_temperature;  // Active targets in degrees C, not measurements.
        double ambient_temperature;
        double cooling_time;        // Filament cooling horizon in seconds, not a material constant.
    };

    // Returns whole native fill entities to emit immediately before this
    // island's intact wall stack. The caller retains ownership of every path.
    Entities plan(int layer, const Region &region, const Entities &walls, const Entities &fills,
                  const Speed &speed, double travel_speed, double max_bridge_speed_ratio, double minimum_layer_time = 0.,
                  const Seated &seated = {}, Thermal thermal = {}, bool emit_arcs = false);

private:
    using Cell = std::tuple<Region, int, int>;
    struct Visit {
        double start;
        double load; // Relative deposited thermal load per mm of wall, not energy or temperature.
        double cooling_time;
        Linef  centerline;
        double width;
    };
    std::map<Cell, Visit> m_previous, m_current;
    int                   m_layer = -1;
    double                m_clock = 0.;
};

} // namespace Slic3r
