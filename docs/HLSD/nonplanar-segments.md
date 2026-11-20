# Fixed-nozzle non-planar segments

Non-destructive cut planes partition a model into ordered pieces without changing its
source meshes. The root prints first, with subsequent pieces sliced along their
supporting plane normal. Individual model parts can instead carry an explicit build
inclination and azimuth. These are slicing directions, not rotary machine axes.

The partition algorithm is adapted from Unlayered3D/Unlayered-Slicer commit
`0eb63cfa46c84bd01143cb78c9557384b6a6dff7`, under AGPL-3.0. It orders intersecting
planes using their materialized cut-face contacts and produces half-space descriptors
shared by slicing and geometry inspection. Degenerate, non-intersecting and excessively
thin requested partitions cannot silently become ordinary planar output.

## Coordinates and identity

Authored plane points and normals are object-local. A point transforms from machine
space by the inverse instance transform; a plane normal transforms in that direction
by the transpose of its linear part. This preserves planes under nonuniform instance
scaling. Model recentering translates authored points together with the mesh.

Each derived `PrintObject` retains its original model placement and an immutable
segment descriptor. Segment identity includes its clips and build direction, so
`Print::apply` cannot mistake two pieces sharing a placement for the same print object.
The original model and material-volume identities remain intact.
Derived segment objects never share another object's layer pointers. Legacy sliced
cache replay rebuilds their layers from the model and configuration because that
cache does not preserve segment frames or layer ownership.

For instance transform `M`, a rotation `R` aligning the build normal with positive Z,
and build-axis base `b`, the slice frame is `Tz(-b) * R * M`. Its inverse output frame
is `R^-1 * Tz(b)`. Their composition recovers `M` exactly. Segmented objects do not
use the ordinary XY recentering offset; physical instance XY translation is added
once, after the output frame. A sunk root keeps its negative bed coordinates rather
than rebasing below-bed material onto the bed.

Volume slices are intersected with the descriptor's half-spaces in slice coordinates.
Directed parts are excluded from the root, while negative and modifier volumes may
affect each segment. Bed clips include the projected half-layer thickness so a tilted
bead does not cross the bed. Region bounding-box optimizations that assume ordinary
world Z are bypassed for segmented objects.

## Output and safety boundaries

Segment layer Z is local to its frame. Consequently, segments print in root-first
sequence instead of participating in the usual global layer-Z merge. Output transforms
emit Cartesian XYZ motion only. Frame changes preserve the physical nozzle position;
travel and deposited-path clearance checks operate in physical machine coordinates.
Child courses use normal layer height and extrusion width rather than bed-first-layer
settings, and do not receive elephant-foot compensation.
The toolhead and gantry model and configured non-planar limits are required inputs,
not a guarantee that an arbitrary authored build direction is printable.

The supported configuration is one physical model instance with one filament. Supports,
rafts, variable layer heights, height-range settings, skirts, brims, incompatible
coordinate remapping and combinations with curved-top generation are rejected.
Support cascading across segment boundaries is not implemented. Per-part directions
must therefore describe material that is physically supported by the preceding print.
An object or process-level build direction is rejected; directions belong to individual
parts. Collision detection does not establish interlayer adhesion or unsupported-path
printability.

## Toolhead envelopes

Non-planar checks use a separate loader from ordinary sequential-print collision
planning. Each STL triangle is clipped to a horizontal slab before XY projection,
then combined with the slab's interior cross-section. This encloses geometry
between sampling planes without projecting a high toolhead corner down into the
nozzle tip. Slabs are fine near the tip and coarser higher up; their footprints
are checked at the slab's lower height. The first slab begins at zero.

Explicit JSON collision envelopes remain authoritative. Custom STLs preserve
their shape; as in the existing import convention, lowest mesh Z is interpreted
as the nozzle tip and its XY axis must be at the origin. This convention cannot
recognize an incorrectly truncated user-supplied model. Bundled models additionally
retain every positive-height curated envelope, including gantry rods or lids that
may not appear in the STL; only the registry's coarse height-zero tip is replaced.
Mesh-derived envelopes are cached by path, modification time and file size, with
a bounded cache. The ordinary sequential-print loader is unchanged.

## Project persistence

The `CutPlaneStack` participates in model copy and undo state. Native 3MF projects
store it in object metadata named `orca:cut_planes`, with an explicit JSON version.
Disabled planes and optional build-normal overrides are retained. Import validates
finite coordinates, nonzero normals and the plane-count bound before replacing any
existing stack. Projects without this metadata retain the conventional slicing path.
