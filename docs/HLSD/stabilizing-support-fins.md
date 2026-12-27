# Breakaway stabilizing fins (experimental)

Stabilizing fins are optional, thin, bed-anchored walls intended to steady an object
without filling the space around it with overhang support. With support enabled,
the **Fin (auto, experimental)** support type generates only fins, without overhang columns or
trees. The type can be inherited from the process or overridden for the project
or object. A Fin brush mark explicitly requests a fin even with support disabled
or with another support type selected. Older projects that enabled the separate
automatic-fin setting still combine their fins with the original support type.

## Geometry and attachment

Connected underside paint projects to a ribbon on the bed. The longest usable
centerline defines a bed-anchored wall. Each layer clips its original rail or
pair of rails to two clearances: the normal wall separation and the closer
**Fin bridge contact gap**. Each step where the second range recedes is a
potential contact. A positive gap rounds up to printable layers; at zero gap
the tip must support an actual roof extrusion, not just a slice outline.
A single rail beneath a flat bridge may shift slightly within the painted
strip to align with a bridge road. The placement checks apply to the entire
shifted wall.

**Fin spacing** sets the pitch of the detachable patches. **Fin contact length**
sets their extent along the wall (3 mm by default, capped at 60% of the pitch).
Zero requests one narrow seat per patch. Each patch follows consecutive
printable steps of one rail. Its footprint is carried down to the wall, then
merged with that rail before extrusion. A width change adjusts the flow on
the same path, without a travel or restart at the shoulder. Under a flat
roof, where the main wall ends below the contacts, only the spaced patches
continue upward. The part and the support always have separate toolpaths.

**Fin contact height** reserves space below each underside contact for a
narrow stem and its contact bead. The wall stops at least that far below
the contact plane, in whole layers. The default of zero uses the separation
gap alone. **Fin bridge contact gap** sets
the remaining distance to the model independently. **Fin tab height** controls
side-wall tabs, not these stems.

Only beads deposited below their nominal layer reserve extra vertical
clearance in their local footprint. Brick interior walls do not change the
gap at a planar exterior. The fin never regrows over a region blocked by the
part or existing support on an earlier layer.

Side-fin candidates extend outward from the sides of the object's combined slice bounds.
Spacing limits the number of candidates. A fin remains outside the model, separated
by the configured gap. Narrow tabs connect it to the actual sliced boundary only
in periodic height bands. A complete layer must fit inside a tab band; the fin ends
at its highest eligible tab. The fin body is continuous down to the build plate.

The support-painting tool can mark fin attachment areas independently of normal
and tree support paint. When any fin paint exists, candidates come only from
painted exterior faces, including their volume transforms. Paint must cover the
full tab width across the central contact band at the slice boundary. The
deposited tab still has to reach the model without excessive overlap. Narrow marks
and gaps cannot be bridged by an attachment. Painted bands choose their own
first eligible layer, rather than requiring alignment with the automatic tab
interval. Subsequent bands respect the configured spacing. The model-facing edge
tracks the actual sliced boundary on shallow slopes, with bounded inward growth
per layer and a common bed-anchored outside edge. The automatic reach setting
does not affect painted fins. The painting tool supports strokes, two-point
lines, three-point curves and regularly spaced dots. Line and curve guides follow
the pointer in screen space, then project onto the visible mesh on the final click.
The fin thickness setting is the total body width. At two or more nozzle
diameters, the body is printed as two adjacent lines; thinner saved settings
retain a single line.

**Fin base width per side** adds whole lines around the deposited first-layer
footprint, up to 2 mm per side by default. Each line must connect back to
the preceding footprint. The bed boundary, other objects, existing support,
other instances and exclusion regions can limit the result. A value of zero
leaves the first layer at the body width. The extra base uses the fin's base
filament and does not widen the rest of the fin.

Fin paint explicitly requests fins independently of the automatic placement setting.
Erasing the last fin mark restores automatic placement only if enabled. Invalid painted areas do
not fall back to unpainted locations. Fin paint is saved in the versioned support
paint extension in 3MF projects; its legacy representation is unpainted so older
readers do not mistake it for an ordinary support enforcer.

If another fin was placed, a disconnected, unseated paint triangle whose three
edges are shorter than a quarter of the fin nozzle diameter does not trigger
a partial-placement warning. This only filters subdivision specks from the
notice. The paint is retained, and a request with no printable fin still warns.

Tab paths have a small, bounded overlap with the model boundary. They are not beam
interlocks or modifications to the model mesh. The tab dimensions and material
determine breakaway strength and possible surface marks; geometric validation does
not predict mechanical strength or guarantee a successful print.

Placement checks every instance against the printable bed, exclusion regions,
other objects and existing support. A neighbouring object's rectangular bounds
can include empty space after nesting. Where the model bounds the printed
material, a projected convex hull in the compensated slice frame distinguishes
that space from an obstruction. The hull includes the gap, XY corrections,
closing and resolution allowances and a nozzle margin. Unsupported transforms
and unbounded changes to the printed outline retain the rectangular fallback.
Obstructed candidates are omitted rather than
clipped into disconnected fragments. If no candidate can be placed, slicing reports
a warning. Candidate counts and the unsupported distance across a tab are bounded.

## Pipeline and ownership

Fins are generated after ordinary support paths and before tool ordering.
**Fin filament** in the Support tab selects one physical material for the foot,
wall and contacts. The per-print setting uses the project's Filament Bindings
row, falling back to its primary filament. This role is appended to the binding
vector, so older projects retain every ordinary support and feature assignment.
Choosing **Use support base filament** (slot zero) follows the support/raft
base only. Neither side tabs nor underside contacts use an interface tool.

Bound fins are scheduled separately from ordinary support, even when the
selected filament coincides with one of those tools. They cannot absorb purge.
Every fin path has the ordinary support role for preview, speed and temperature.
A geometric contact tag keeps the foot expansion away from the tabs without
setting the shared layer's top-interface flag. Tagged collections distinguish
derived fin paths from ordinary support so regeneration and disabling can remove
only the fins. Model geometry and normal support settings are left unchanged.

The supported configuration is an object on a flat bed, using
layer-by-layer printing, without a raft, spiral vase or
prime tower.
Body and contact widths must both fit the fin nozzle. Combining fins
with overhang support requires their layer heights to be synchronized. Shared sliced
objects are not supported. Fin placement checks generated paths, not just the
selected surface or infill mode. An actual legacy, independently scheduled path
or tilted frame omits the fins with a plate warning because its transitions do
not account for later-added fin obstacles. This does not relax separate print
validation of experimental slicing modes. Curved top layers can coexist with fins: side fins attach
to native walls and stop below the shell where their footprints overlap; painted
underside fins account for the actual lowered beads. The final G-code clearance checks still
apply to the combined print. With Brick walls, Z contouring or curved top layers,
each side tab must overlap a deposited outer bead in both XY and Z. Side fin
rails and tabs are checked against the full widths and physical height ranges
of displaced paths, including those owned by a different nominal layer.
