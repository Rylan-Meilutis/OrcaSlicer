# Slicing time estimate

The time next to the progress bar forecasts wall time until the active
FFF plate finishes slicing, not printer runtime. The plater captures the
workload after applying object and plate overrides, while the print is
idle. A reused preview, upload, export-only job, canceled job or failed run
cannot supply a training sample. Each plate starts its own clock.

History is local to the application configuration. It contains stage
flags, aggregate geometry and durations, not project names, coordinates
or files. The 48 most recent usable samples survive restarts. Selection
requires matching operations and cache state. A separate distance gate on
triangle count, layers, accumulated bounding-box area, objects and copies
keeps small/simple meshes from training forecasts for large or complex
ones. Only independently sliced geometry counts toward most stages;
copies matter primarily during export.

The estimator uses a monotonic clock. It learns intervals between progress
milestones rather than treating percent complete as a fraction of time.
The first comparable job uses the current pace and relative work weights.
Subsequent runs use the median stage durations of up to five close matches,
rescaled for the work in that stage. The contribution of the current pace
grows as more of the job completes. Repeated ticks count down without
learning a new interval. Out-of-order updates from parallel workers cannot
rewind the estimate. When progress is insufficient or the estimate has
expired the progress panel shows elapsed time until another useful update.
