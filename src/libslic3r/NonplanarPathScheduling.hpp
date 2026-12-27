#pragma once

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

#include "ExtrusionEntity.hpp"
#include "SequentialGantryGeometry.hpp"

namespace Slic3r {

struct NonplanarScheduledPath {
    ExtrusionPath path;
    size_t source_index;
};

struct NonplanarBandSchedule {
    std::vector<NonplanarScheduledPath> paths;
    // Zero when intact paths can be reordered without band subdivision.
    double band_height = 0.;
};

// Tests only deposition against earlier paths in this course, not self-contact
// or connecting travels. An exhausted work budget or malformed input returns
// no result; callers must retain their full clearance validation in all cases.
std::optional<bool> nonplanar_course_has_interpath_collision(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, size_t max_segments, size_t max_pairs,
    const std::function<void()> &throw_if_canceled = {});

// A candidate repair for one complete curved course with a proven self-collision
// or interpath collision. Tries a bounded, checked ordering of intact paths
// before height-band subdivision. The caller must use an unrotated Cartesian
// printing frame and retain course dependencies. No source path is mutated. Source indices carry
// ownership through splitting. Ironing and malformed geometry are declined.
// Native material, earlier courses and connecting travels still require full
// clearance validation; this helper checks only same-course deposition.
std::optional<NonplanarBandSchedule> schedule_nonplanar_course_bands(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, double z_quantum, size_t max_fragments,
    const std::function<void()> &throw_if_canceled = {});

// Split a single finishing course at the midpoints and boundaries of
// uniform native layers. Subdivide the individual segments to meter the
// change of gap over a flat foundation. No bearing, placement or clearance
// is inferred here: the caller must check all three for the new hosts.
std::optional<NonplanarBandSchedule> split_nonplanar_foundation_bands(
    const std::vector<const ExtrusionPath *> &paths, double owner_z,
    const SequentialGantryGeometry &gantry, double layer_height, size_t max_fragments,
    const std::function<void()> &throw_if_canceled = {});

} // namespace Slic3r
