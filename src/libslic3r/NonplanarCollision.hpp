#pragma once

#include "Exception.hpp"
#include "Point.hpp"
#include "Polygon.hpp"

#include <cstddef>
#include <string>
#include <utility>

namespace Slic3r {

struct SequentialGantryGeometry;
struct PrintedToolpathObstacle;

// Inspection data only: the rejected segment is never an extrusion command.
// Endpoints use the coordinate frame of the clearance test. The band is
// relative to the nozzle, and is copied only when retaining a witness.
struct NonplanarCollision {
    Vec3d from, to;
    Polygons head_band;
    double band_height = 0.;
    Polygons obstacle;
    double obstacle_top = 0.;

    NonplanarCollision(const Vec3d &from, const Vec3d &to, const SequentialGantryGeometry &gantry,
                       size_t band, const PrintedToolpathObstacle &hit);
};

class NonplanarCollisionError : public SlicingError {
public:
    NonplanarCollisionError(const std::string &message, size_t object_id, NonplanarCollision location)
        : SlicingError(message, object_id), location(std::move(location)) {}
    NonplanarCollision location;
};

}
