# Painted support types

Support painting can assign Normal or Tree to different contact regions of one object.
Mixed assignments use the shared column/branch planner: normal regions become fixed polygonal
columns, while tree regions produce branching circular nodes. They share collision
volumes, support layer heights, interfaces, area unioning, and toolpath generation.
Two independent support generators are not combined, because their layer grids and
collision decisions would not agree.

Painting never changes the object's support type or style. Unpainted contacts use the
configured default: Normal produces columns, Slim/Strong produces branches, and
Hybrid retains its area-based heuristic. Automatic/manual detection remains unchanged.
The painter's enable action only enables supports, without replacing their configuration.
Tree paint under an Organic default is an explicit local enforcer for that same Organic
planner. Mixing Normal paint with Organic remains unsupported and produces a specific
validation error rather than silently replacing Organic. Disabling support preserves
the annotation without generating it.

## Contact partition

Paint is projected onto the object's sliced contact surfaces. Normal and Tree regions
are also support enforcers, in both automatic and manual support modes, so the ordinary
small-overhang filter cannot remove explicitly painted demand. The final contact area
is partitioned geometrically, not classified by its centroid. Blockers take precedence.
If projections from different facets overlap, Normal takes precedence over Tree.
The existing enforcement margin carries the selected type so its fringe does not
create a different support type. Small Normal contacts bypass
the automatic large-area threshold; large Tree contacts bypass automatic conversion
to normal columns.

Typed paint applies to positive-area downward-facing support contacts. It does not
create a new contact footprint on a purely vertical face. Generic Enforce remains
available for the existing vertical-point support behavior. This feature does not
combine Organic branches with normal columns. Mixed normal/tree jobs share a layer grid
and collision planner; a Normal default retains normal columns and its material/pattern
settings, but does not promise identical classic Grid/Snug support geometry.

## Automatic painting

Automatic painting samples downward-facing facets at the selected angle and skips
contacts already supported by nearby material or the build plate. It assigns Tree
to laterally enclosed cavity contacts and Normal to exposed contacts, independently
of the manual brush selection. Eight horizontal ray probes just below each contact
test the selected object's transformed model parts, including their translations,
rotations, scaling and mirroring. At least six blocked directions and two opposing
pairs identify an interior contact; open-bottom cavities and tunnels can qualify.
This bounded occlusion test is not a proof of enclosure or support reachability.
The support planner still checks branch routes and collisions.
Sample spacing is bounded by the brush radius in world coordinates, including
nonuniform scaling. Overlapping brush footprints cover eligible facets rather than
leaving sparse, untyped gaps that would fall back to the configured support type.

With **Fin (auto, experimental)** selected, automatic painting marks only fin
attachment regions. With Normal or Tree, **Include fins (experimental)** adds
the fin pass to automatic painting for this painter session. The checkbox is
off by default except for legacy projects with additive automatic fins. It does
not change presets, replace existing paint or enable automatic fins at slice
time. Normal and Tree contacts take precedence. The fin pass looks for slender
vertical exterior walls with a clear sampled route toward the bed. The fin generator checks
entire tabs, obstacles and the printable bed before emitting any paths.

Existing painted source facets retain their complete subdivision trees, including
blockers and unpainted portions. Automatic brushes do not overwrite those facets.
Previous automatic paint is also preserved: paint annotations do not encode how
they were created. Erase existing paint first to reclassify those source facets.
Analysis runs on a copied mesh in the cancellable painter worker; canceled results
are not applied. Before applying results, the painter compares volume identities,
mesh identities, transforms, annotation timestamps and current selector paint with
the input snapshot. Edits made during analysis discard the result instead of being
overwritten. Sampling streams one point at a time with cancellation checks,
without allocating a quadratic array for large triangles. Organic styles cannot mix these support types, so Automatic painting
explains the required project/object type or style change without modifying paint
or presets.

## Project compatibility

The support facet annotation retains its existing subdivision encoding and adds two
leaf states. Both 3MF readers and writers preserve the typed data in a versioned
extension. The legacy support-paint attribute contains the same subdivisions with
both typed states mapped to generic Enforce. Older readers therefore retain support
demand rather than misinterpreting a typed leaf. Unknown or malformed extended data
falls back to the legacy annotation. No typed annotation means the existing support
generation path is unchanged.

The separate Fin brush requests stabilizing fins even when automatic fin placement
is off. On an outside wall, each attachment tab must fit inside the painted
region. Connected underside paint instead defines a bed-anchored fin whose upper
edge follows the model, with separate body and contact gaps. A mark that cannot
produce a grounded fin warns rather than placing one elsewhere. Fin marks are
not normal/tree enforcers and do not change support presets. Removing the last
mark restores the configured automatic placement behavior. See
[Breakaway stabilizing fins](stabilizing-support-fins.md) for the clearance and
contact rules. Normal paint is blue, Tree paint amber, and Fin paint purple. The
swatches beside the paint choices use the same palette. Overhang highlighting
affects only unpainted facets so it cannot obscure these assignments. Fin paint
participates in the painter's existing undo, erase and subdivision paths.
Its extended facet state is preserved by both 3MF formats. Legacy support annotations
map Fin to unpainted, not Enforce, so older readers do not manufacture ordinary support
columns in place of unsupported stabilizing fins.
