# Curved top layers (experimental)

Curved top layers replace eligible shallow planar stair steps with ordered surface-following extrusion courses on fixed-nozzle, three-axis printers. The implementation is adapted from Unlayered3D/Unlayered-Slicer's `NonplanarTop` engine at commit `0eb63cfa46c84bd01143cb78c9557384b6a6dff7`, under AGPL-3.0. It is separate from the quarantined legacy `NonplanarSurface` planner; enabling `nonplanar_layers` does not enable that planner.

## Geometry and ownership

Process settings are grouped in the Non-planar tab, including curved top layers, Z contouring and part-level tilted-segment directions. The curved-top switch is visible in Simple mode; detailed tuning uses Advanced mode. Tilted-segment machine capability remains in Printer settings under Basic information → Non-planar printing; toolhead and gantry geometry remains part of the printer configuration.

The curved-angle setting defaults to Automatic (`nonplanar_max_angle = 0`). It considers candidates within the planner's 30-degree slope ceiling; a saved positive process angle or printer angle limit can only reduce this ceiling. Existing numeric settings remain stored unchanged. Toolhead bands, gantry rails and the finite nozzle tip are evaluated against the actual finite geometry during path clearance, rather than rejecting candidates against an infinite plane. Automatic slope eligibility is not a collision certificate or a material-quality guarantee.

The angle field pairs an Auto checkbox with numeric entry. Auto displays the effective candidate limit and is unavailable without usable toolhead/gantry geometry. Disabling Auto permits any positive angle within the existing range, including fractional values. This is one serialized setting, so preset rollback and object overrides retain the same semantics as other fields; changing its presentation does not migrate or overwrite saved angles.

After mesh slicing, a ray-cast height field identifies connected shallow top patches. Slope, available supporting material, maximum descent, and a conservative tool-envelope prefilter bound each patch. The engine prepares complete curved courses before removing their covered replacement footprints from planar slices. Perimeters and infill are subsequently generated from those retained slices, with surface retyping preserving the shell's ownership of its band.

Automatic curved-layer count reserves depth for surface rise and host-layer rounding instead of consuming the entire maximum curved depth as shell thickness. Top-shell layers not assigned to curved courses remain planar solid layers beneath them. An explicit count that exceeds the available depth retains planar output with a setting-specific warning.

For an upright, fixed-axis printer with automatic angle, a long swept
crest or one-sided shoulder can use sloped interior layers. The top
terrace must be at least four times as long as it is wide. The height
field must independently confirm a single continuous slope or crest
with an almost level span. The planner tries two or three courses,
preserving an explicit count in that range. This requires one printing
region, uniform layer height, room for a solid foundation and a printer
layer range covering half to one and a half nominal layers. It does not
use tilted segments, change the tool frame or modify the project.

The last slice plane bounds a common interior footprint. The buried
courses start at their respective planar heights and take up 20% and
40% of the rise above that plane (only 40% for a two-course skin).
The final pass follows the model, including the shallower shoulders
outside the interior footprint. Only that pass counts against the solid
layer requirement over the entire skin. Along steeper flanks automatic
fill uses additional contour lines to avoid repeated short stops, then
crosses the crest. Each course must have backing and bead coverage
before its corresponding planar material is removed.

The graded trial limits rise across the measured tip radius to half a
layer. The full toolhead sweep, not that prefilter, decides clearance.
Course ordering can advance a stroke only after checking all changed
deposition dependencies. After ordering, lines are split at steps in
the foundation and flow integrates bead area over the changing gap.
The final geometry and its connecting travels are checked again. If
this trial fails, the unchanged planar slices go to the ordinary curved
planner.

A Cartesian job with automatic angle can compare a second patch layout if the normal plan loses coverage. This alternative caps slope at `atan(half layer height / (measured tip radius + half nozzle diameter))`: across the tip face and the near half of a nominal adjacent road, the modeled surface rises by at most the half-layer rounding of the planar foundation. This is a candidate-generation heuristic, not extra contact tolerance. Explicit angle and layer-count choices are preserved. The normal plan wins ties, and a partially printable plan is compared against at most one alternative.

At a curved-to-planar boundary, the tip-limited alternative also accounts for the highest native layer that remains inside the modeled surface. It looks up actual deposition heights rather than rounding to a multiple of the nominal layer height. A native terrace can constrain the tip or the first raised toolhead slab more tightly than the raster's shell-to-shell allowance. The stricter bound shapes the candidate only; it does not trim native geometry or change the subsequent swept clearance tests.

When the normal automatic count fails clearance or geometry validation, or succeeds only after excluding obstructed patches, the planner can try one finishing course as a second bounded strategy. When the complete initial plan fails and both angle and depth are automatic, a collision below one nominal layer of head clearance first triggers a tip-limited trial midway between one course and full depth. This keeps the surrounding foundation lower than a single finishing course. If it also fails, the single course remains available. An explicit count is never replaced on a successful plan. For an obstructed single-region roof with automatic angle and an explicitly mixed planar/curved skin, a final clearance-only retry can move the inaccessible lower courses into that existing solid foundation. Fully curved stacks and manually specified angles retain the explicit count.

The original slices are restored and rejection masks are discarded between strategies; each has at most eight attempts. Valid candidates are compared by the union area of their replacement footprints, with the deeper candidate retained on ties. For the last retry on an obstructed mixed skin, the comparison first looks at area inside the wall-and-fill inset. This favors a continuous finish over disconnected wall remnants; a narrow ridge can still win on total area if neither plan has a solid core. The selected slice state and shell cache are kept together; an unsuccessful trial cannot discard the earlier valid candidate. The accepted course count is stored with the cached geometry and is used by both foundation-surface retyping and solid-fill normalization. Thus five requested top layers with one accepted curved course retain four native solid layers without modifying the saved process settings. All native, travel and final export checks still apply.

The highest intersecting planar layer owns each patch's curved courses. Courses are stored in nested `no_sort` extrusion collections, preserving their dependency order. `ExtrusionPath::nonplanar_shell` distinguishes them from legacy contouring. XY coordinates remain in the ordinary object slicing frame; each path's Z coordinates are offsets from its owner layer's print Z. The G-code writer emits the shell after that layer's ordinary material, preserving course boundaries and validating transitions.

The imported planner uses nominal flow over the stepped foundation; the gap under the first curved course varies around one layer height. The path representation also supports `np_flow`, one multiplier per XY segment, or an empty vector for unit flow. Volume is XY segment length times `mm3_per_mm` times this multiplier, not spatial segment length. Copying and reversing paths preserves multiplier alignment. Shell paths must not be resampled without also reconstructing their volume metadata.

For a single upright finishing course, the planner interpolates crossings
along stepped raster boundaries. On elongated patches with much smaller
height variation along the span than across it, the surface gradients
identify the near-level direction independently of bed rotation. One-way
ramps favour that direction. Where the slopes change sign across a convex
crest, automatic line fill follows the short cross-section instead. On a
long, hole-free crest, two smoothed rails may trim the stepped boundary
inward. The result must stay connected, wholly inside the original domain,
and retain at least 90% of its area. Multi-course handoffs retain their
original boundaries, and an explicit fill direction takes precedence.

Where a long crest is surrounded by native planar slopes, the curved
outline is a seam, not a physical side wall. The full wall count is
preserved at real side walls and both ends. Within the interior span the
automatic strategy can use a single outline and wider crosswise fill on a
shallow crest. A steeper, asymmetric crest instead shifts one inner rail
from the gentle side to the steep flank, centering the crosswise strokes
nearer the summit. The gap pass accounts for the rounded ends of the
crosswise strokes. The angle, flow and clearance
checks still apply to every resulting move.

After clearance exclusions, a single upright course with automatic angle
can have a serrated boundary even though it is connected. A closing at
the wall-and-fill inset measures the extra perimeter caused by notches.
It never supplies material. The planner also tests the outer wall at its
actual centerline inset: gap fill can connect two areas that cannot hold
a continuous wall. Where the wall splits, or where notches on a hole-free
patch add more than 10% to its perimeter, the planner smooths the inset
before extending it back toward the boundary, reserving the simplification
tolerance. The result is clipped to the eligible surface. If the core
splits, contains holes, retains less than 60% of the area or still cannot
fit a continuous wall, the original planar paths are used. This trim skips
stacked courses and explicit angle settings.

Automatic angle selection also checks the footprints of the actual lifted
beads before cutting the native layers. A patch that has lost its useful
rise, or fragmented into tiny islands, can stay planar. On a single course
without shared handoffs, a small detached island can be left planar while
keeping the larger skin. The decision uses connected bead coverage, not
individual path length: short fragments can belong to a continuous finish.

If a height band splits long paths, nearby fragment starts can be visited
together with bounded lookahead within one extrusion role. Across bands,
a fragment can pass another only when their footprints are separated by
more than the entire toolhead reach at the course's maximum height difference,
including writer rounding. The search checks nearer candidates first and
keeps only proven moves when its work budget runs out. This preserves local band dependencies, entry and exit,
bead direction and deposited volume unchanged. Reordering
must reduce travel and the resulting connections still undergo clearance
checks.

On a single automatic-angle finishing course, adjacent pieces of the
same fill stroke can rejoin across height bands. The lower piece may
move later only if it clears every intervening bead. Alternatively the
higher piece can move earlier if the intervening moves all clear it. Both
checks reserve extra room for coordinate rounding. This can keep the gentle
portion of a crest continuous without relaxing the contact limit on either flank. The
pieces retain their original directions, coordinates and flow. A bounded
search leaves the remaining splits intact; all self-contact, native
geometry and travel checks still apply.

A transition tries the higher endpoint, a local clearance lift
and, if needed, clearance above the highest printed feature. Every leg is
checked. Short, validated links between curved strokes can avoid retraction
only within both the configured travel threshold and two line widths,
including vertical motion.

### Finishing a ramp before adjacent walls rise

A nozzle may fit over the low end of a ramp before nearby walls reach their full height. When a late pass fails clearance, the planner can split one finishing course across uniform native layers. This retry is limited to one roof, region, tool and instance on a Cartesian plate, with standard walls, no supports or additional Z treatments, and at least one solid layer retained beneath the roof. It never changes a successful late pass or moves a course across a tool change.

For native pitch `h`, a fragment between `Z` and `Z+h` prints after layer `Z`. The staircase below it tops out at `Z-h` for the lower half of the interval and `Z` for the upper half. The retained slice at that height and the replacement cut immediately above must both contain the fragment centreline; a later native slice may not cross it. This is a geometric foundation requirement, not a prediction of physical bonding.

The splitter preserves XY volume through coordinate rounding and integrates the rounded-rectangle bead area over the changing gap. The gap must stay inside the printer's layer-height limits. A very narrow, exactly parallel return bend can become one centred bead spanning the two strokes. The planner rechecks these paths against the actual nozzle and gantry bands, native walls, earlier courses and connecting moves. If the bounded trial fails, the original rejection masks and diagnostics still govern planar fallback.

## Clearance and fallback

Curved printing requires detailed nozzle-centred toolhead/gantry geometry, including the physical tip at zero height. Built-in and explicitly selected STL models are converted to fine, conservative Z slabs by clipping their triangles at the slab boundaries. Explicit JSON envelopes remain unchanged. Curated upper gantry envelopes remain additional constraints; the coarse sequential-print tip envelope is replaced only by geometry derived from the actual STL.

The raster candidate selector uses the physical tip and a cone whose slope is bounded by each non-box slab’s height divided by its reach beyond the tip. A Cartesian host considers only slabs low enough to reach its deposited material. At an abrupt increase in reach, the first strategy splits off the wide upper body: a sliding maximum over its directional rectangle tests the shoulder separately, instead of turning a one-sided duct into an almost horizontal cone in every direction. A sufficiently high shoulder can also set an earlier finishing band. The tip-limited retry retains a single enclosing cone and the requested depth as an alternative layout. Tilted frames use the full directional cone. The cone is capped at 45 degrees, never rounded up. Box constraints and every detailed physical band apply in the final sweeps.

A slope eligibility limit is not a collision certificate. The planner checks generated XYZ paths and shell-to-shell travel against retained planar material and previously deposited shell paths using `SequentialGantryGeometry`. During extrusion, the zero-height nozzle-tip band permits bead contact up to the smaller of 0.04 mm and the path's layer height. Elevated toolhead/gantry bands retain strict checks. This same contact bound applies to a pure vertical lift starting exactly at a previously validated extrusion endpoint, or a vertical settle ending exactly at the start of an upcoming extrusion whose complete path has already passed clearance. Horizontal, oblique, and unvalidated travel retain strict clearance checks; the endpoint policy is not a general travel tolerance.

Each path is also checked against its own already deposited prefix. Descending portions of a closed perimeter or fill can encounter their earlier high beads even when no preceding complete path intersects them. The planner and writer share this prefix check; a flat or rising segment may bypass prefix geometry only when the previous maximum Z proves separation from every nonnegative toolhead band.

Open curved strokes whose quantized Z coordinates are monotonically descending may be oriented uphill before clearance when their original direction fails the exact prefix check. Already-safe strokes retain their seam and travel direction. Reversal preserves all points, segment flow multipliers, and deposited volume. Closed-XY, non-monotone, and malformed-flow paths are unchanged; curved-course and feature ordering remain unchanged. Native material, previous paths, and connecting travel still have to pass their ordinary clearance checks.

A Cartesian course with a proven self-colliding path or an obstruction between separate paths can instead be rebuilt into ascending height bands. All paths in that course participate, retaining their source patch and feature role. Each fragment derives its flow from its original segment, correcting for the split's integer-coordinate rounding to conserve that segment's deposited volume. A per-length correction greater than 0.01% declines repair. The band height reserves the writer's coordinate-rounding margin below the existing contact allowances. Repair is limited to 16,384 source segments and subdivisions per course and 65,536 output fragments per candidate object. Ironing and malformed paths are not repaired. Courses without a proven collision retain their original order, and courses never cross their dependency boundaries. Band repair may change wall/infill ordering and add seams and travel; it is not a strength or surface-quality guarantee. Every repaired candidate still passes the complete native-material, previous-course, self-prefix and connecting-travel checks before replacement, followed by independent export validation.

Before fragmentation, a colliding course can try a stable ordering of intact paths by minimum and then maximum Z. This candidate preserves the original vertices, per-segment flow and source ownership exactly. It is accepted only after self-prefix and interpath deposition checks within a shared 262,144-pair work budget; self-prefix checks are charged their worst-case segment-pair count. An unchanged order, collision or exhausted budget falls back to height bands. The native-material, previous-course and connecting-travel checks remain authoritative, so this ordering is not itself a complete clearance certificate.

The separate-path trigger follows the access-dependency principle in PancakeSlicer's `CurvedTopsOrder` at revision `88767c052368de3bffbffc8251623f2ae6862aa7`. Each path is tested against preceding paths with the existing exact deposited-bead predicate and broadphase. A budget of 262,144 segment pairs per course includes broadphase rejections; exhausting it declines this repair opportunity, not the final safety check. The implementation does not import Pancake's approximate dependency graph, relaxed contact allowances, duct exclusions or dependency removal. All configured physical toolhead and gantry bands remain active.

Before committing replacement, the planner generates native perimeters and thin fills on temporary layer copies using the same clearance-cut boundaries. Their full bead widths supplement the slice-outline obstacles without modifying live perimeter state. Paths with stored Z contours, including brick entrance ramps, retain their segment-by-segment XYZ heights in the obstacle model. Ordinary and scarf paths retain conservative full-width envelopes at each path's maximum height; a raised path does not raise the entire layer's obstacle envelope. The original slice outline remains an additional conservative obstacle because infill has not yet been generated. The planner also enforces the printer and optional non-planar height limits. The writer independently checks the actual emitted order, including ordinary material, transitions, and other objects; it rejects an unsafe export rather than flattening or dropping paths.

When ordinary Z-contoured extrusion precedes the first curved shell, the writer retains its final quantized deposition segment as an unvalidated departure candidate. Before using bounded tip contact for a vertical lift, it verifies that segment against both current and previous obstacle histories and requires its endpoint to match the writer's actual pose. A stale pose, failed segment proof or intervening non-extrusion path cannot establish departure permission.

Layer-change, timelapse and between-object hooks are validated after placeholder expansion on each execution. Conditionals and material-dependent expressions are permitted when they produce stationary acceleration, fan or progress controls, comments, or `G92 E0`. Motion, opaque macros and template changes to XYZ position remain rejected. Validation precedes emission and does not depend on whether a curved course has already been printed.

After curved deposition begins, tool-change and filament scripts are traced in Cartesian XYZ and their explicit moves are checked against deposited geometry. For non-depositing XY-only scripts that set their own feedrate, Orca can emit a checked vertical lift to a clearance plane above the deposited part. It keeps that height throughout the script; the next print path uses a separately checked descent. The Cartesian interpreter preserves explicit Z moves. Raised travel is not enabled for remapped axes, tilted slice frames or tower deposition. Relative moves must return to absolute positioning; coordinate resets, homing, arcs and opaque motion macros are rejected. Both prime-tower backends contribute their generated extrusion footprints, with their actual widths, to the obstacle history, including tower courses printed before curved deposition begins.

Stock Klipper `ACTIVATE_EXTRUDER EXTRUDER=extruder[n]` can select a configured extruder with relative E on this path. A matching literal selector replaces the generated bare tool-selection command, and the logical filament is still recorded for preview. Custom tool macros and commands that offset or move the axes are not accepted on the strength of their names. RME `G27` can move Z, and INDX tool selection can apply a physical Z shift for nozzle offsets even when the optional lift is disabled. The cleaner can load routines from the printer. Orca does not treat those commands as XY-only. These checks do not change planar slicing or reject additional materials used only before curved deposition begins.

Slice replacement is transactional. Failure of the planner's clearance checks restores the original region surfaces, raw-slice backups, island outlines and their associated bounds. The first two attempts refine deposition failures locally: each colliding extrusion segment excludes a corridor within its owning patch, buffered by half the bead width plus the clipping grid's diagonal. On the tip-limited retry the padding is half a diagonal, the distance from a cell centre to its furthest corner. The temporary rounded exclusion caps use a 0.0001 mm chord tolerance with the same allowance added outwards. These changes affect candidate generation, not the safety margin of any swept check. Exclusions retain the patch's height range and cannot grow back during outline smoothing. Multiple failures are collected together, and every candidate bead remains in the obstacle history even if its patch is rejected. The entire candidate, including handoffs, is rebuilt and rechecked against the restored planar material before it can be committed.

Restoring native material can create a new perimeter along the edge of a curved patch. After the first two attempts, local refinement can continue if the last exclusion covered less than half of at least one failing patch and adds a previously unexcluded area. Otherwise the planner excludes complete failing patches. The overall limit is eight attempts; the last two use whole-patch fallback. Travel failures use whole-patch exclusion rather than local corridors; an unidentified failure or an exhausted retry budget retains the object's planar layers. If local corridor cuts produce invalid native perimeter topology, their complete original curved owners may be excluded once, provided that expands the exclusion. The next attempt starts from restored planar surfaces and revalidates every remaining path. A first-attempt topology failure, lack of exclusion progress, or a repeated failure retains the complete planar object. Only the explicit geometry exception is handled this way; cancellation and unexpected errors are not hidden. Successful replacement refreshes the raw-slice backups so perimeter generation cannot restore the removed planar roof. No partially clipped failed candidate is committed. The last planning diagnostic is cached separately, allowing warnings and tests to distinguish configuration, surface eligibility, clearance and perimeter-geometry failures without rerunning the planner.

Each generated path retains an explicit owning-domain and course index while its owning collection moves or merges. A lifted endpoint need not remain inside the raster domain footprint. If its local exclusion corridor misses that footprint, the complete known domain is restored instead of discarding unrelated patches. For an automatic-angle Cartesian roof, a model-only collision confined to deeper courses can raise the local starting course instead of removing the whole roof. The thickness taper, native roads and motion checks are then rebuilt. Missing ownership and other global failures remain fail-closed.

Dense individual shell hosts and broad plans spanning many host layers first test their depositions against material that remains inside the true model sections. A collision there rejects the candidate before constructing temporary native walls. Wide plans return to full native evaluation as their host count falls; plans with a densely tessellated host keep the preflight throughout. Passing this preflight cannot certify a path: all native beads, the repaired shell and intervening travels are checked before committing. A failed transaction can skip further connecting travels while gathering independent deposition exclusions. For staircase correction only, a lower convex sweep enclosed by a higher one is redundant at depths where both are present. Large collections of overlapping corridor outlines are united in batches only if there are no holes to separate from their parent contours. Actual motion clearance always uses the original bands, including nonconvex cross-sections.

Retries reuse the immutable mesh height samples within a bounded memory budget; they rebuild the mutable ownership and clearance fields against the current exclusions. A conservative row and column index bounds the highest possible deposition by the sampled surface plus half a layer. It trims low margins outside the target rectangle while preserving the path between each obstacle and its target. Independent course-order repairs are prepared in bounded parallel batches and committed in original order. The progress display distinguishes candidate generation, clearance preparation, and swept clearance over the native layer range.

A rejected or skipped path cannot establish a validated departure for the next path. During an already-failed candidate pass, that dependent connecting travel is deferred rather than rejecting an unrelated destination patch for the invalid starting pose. All deposited obstacles remain present, the complete candidate is rolled back, and every remaining connection is checked again after regeneration. A successful pass never omits a required connection on this basis.

Replacement ownership is derived from retained lifted top-course beads, including rounded joins and ends, rather than from fill lines that may subsequently be trimmed. Layer-aligned flat caps outside that ownership remain planar. Foundation clipping preserves uncovered small features. Near curved paths, planar staircase protrusions are intersected with model sections at deposited layer height, using the toolhead bands that can reach that height. The correction corridor follows each band's actual swept XY polygon: a wide Y gantry does not authorize trimming a distant X neighbor through a radial approximation. Collision diagnostics distinguish modeled neighboring material from staircase protrusions; neither classification relaxes the final clearance test. The path simplifier's 0.005 mm spatial approximation applies to generated geometry, not to toolhead contact allowances.

Committed per-layer clearance cuts also identify nearby perimeter islands. Those islands preserve their boundary through classic and Arachne perimeter preparation rather than simplifying across the cut. Arachne retains self-intersection and degenerate-vertex repair but bypasses outline smoothing, angular pruning and toolpath simplification there. The final path optimizer also preserves paths near these cuts instead of applying Douglas–Peucker simplification or arc fitting again. Unaffected islands and distant paths use the normal pipeline. Actual emitted bead envelopes remain the final collision authority; a slice-outline proof alone does not certify later generated perimeters.

Outward dimensional compensation is also constrained before perimeter generation: native geometry is retained everywhere, and added expansion is retained only outside the buffered clearance cuts. Classic and Arachne use their own native input domains, including Arachne's physical-width/spacing inset and precise-wall policy. This prevents compensation from growing material back into a validated clearance corridor without deleting original material, clipping emitted walls or changing saved settings.

## Arrangement

For by-layer placement, Auto Arrange and Fill Bed sample transformed upper faces of enabled volumes, respecting volume, object and process settings. The sample estimates a roof footprint, depth and lowest possible printing height. It is bounded independently of mesh tessellation and is not a second slice.

After ordinary nesting, each roof is tested against its neighbours using the cumulative nozzle-centred XY extents of the head bands low enough to reach that neighbour. The part rotates with the placement, the head does not. The refinement tries short separations along machine axes and long-edge normals. It keeps the assigned bed, rotation, packing margins, fixed items and keep-outs, and avoids creating new roof conflicts. This bounded preference can leave a dense bed unchanged. Belt and by-object arrangements retain their own constraints. Only the actual slice and export can establish clearance.

## Lifecycle and scope

Derived shell collections and replacement footprints are cached per `PrintObject`; the cache is cleared before its layers are destroyed or regenerated. It is checked against the current layer pointers before installation. Configuration changes on a curved object invalidate slicing because its shell paths include flow, wall, fill and pattern choices ordinarily computed later in the pipeline. Disabled objects retain their ordinary planar pipeline.

Translated instances share their object's curved plan. Their finishing paths are emitted in instance order, with all courses for one copy preceding the next copy. Preview groups a multi-instance finishing pass into one logical layer so the same slider position includes every copy's curved finish. Single-instance passes retain individual course layers. This grouping changes only preview markers, not extrusion order, toolpaths or deposited-material clearance history.

Multiple material regions are supported when each curved patch and its supporting column belong to one enabled region. Ownership includes a conservative XY margin for the nozzle reach and clipping grid, so neighboring material cannot be removed by a replacement shell of another material. Separate patches retain their own region's flow, patterns and filament assignment. Enabled regions must share curved-course and top-shell depths; the shared analysis uses the most restrictive slope and descent limits and the largest nozzle guard. A patch crossing a material or modifier boundary rejects curved replacement for the entire object, retaining all planar regions transactionally. This ownership rejection is distinct from the bounded rebuild used for individual deposition-clearance failures.

For by-layer jobs with a single body tool, a fixed support-base tool matching it, and a different manually enforced top-interface tool, the upper extent of the selected support subfacets bounds where that interface is needed. Blockers do not request a tool. If a tool change includes unverified firmware motion, the planner defers reachable roofs until after the interface and the following native layer. Delaying a roof changes its host and clearance checks, not the native layers it may replace. Roofs that cannot be deferred within the object's available layers and maximum descent stay planar. The writer still checks expanded scripts at their actual positions.

A separate short object can finish before a distant interface on a taller object. Its actual tool schedule must show the model tool already active, all proposed host layers present in order, and uninterrupted deposition with that tool through a higher ordinary object layer. The handoff is above the highest physical shell point, nominal final layer and object height by at least the full requested curved descent and two maximum layer heights. Missing hosts, insufficient room, an intervening change or an ambiguous tool override cause conservative replanning. A nominal Z command or hop never proves completion: the writer must also observe a checked ordinary deposition and a known nozzle position above the handoff. Later curved courses still see the complete deposited geometry.

The printer setting `nonplanar_service_z_drop` declares a verified bound on additional Z excursion in **both** directions; its default of -1 declares no bound. [Tool-change and parking behavior](nonplanar-service-motion.md) describes the supported service sequences, printer prerequisites and limitations. When the adapter accepts the expanded sequence, Orca checks and emits a vertical departure to at least the highest deposited point plus the bound and 0.2 mm. The upper height check includes the programmed park lift and the upward excursion bound. Orca replaces the sequence's final nominal Z restore with an explicit move back to this clearance height, then commands both X and Y to return to a known point before separately checking the descent. Hidden XY positions are never used as known waypoints. Tool remapping preserves the checked station commands in both the handoff and bounded cases. Only jobs that actually use the bounded route also require a matching set of calibrated physical tools.

Fin-only support has independent material bindings even with ordinary overhang support off. When a fin uses another tool, its painted facets bound the last possible fin contact. Automatic fin placement has no painted limit and uses the object's height. The same native-layer margin and final motion checks apply.

On a single-body-tool plate a long underside mark may extend well above the last printable contact. A zero-gap fin on the only tall object can refine the service bound in the second strategy. The fin planner traces the same grounded spine against the uncut layers without installing supports. It projects the native return course above each candidate cap; unseated or upright paint retains its full height. Ordinary enforcers remain in the bound. The trial repeats the native, deposition and handoff checks, and keeps an existing valid result unless the new footprint is larger.

This projection never authorizes a park. Real fins are generated from deposited roads and enter ordinary tool ordering. If the ordered tools change on or after the first newly admitted curved layer, or that layer is missing from the schedule, the object is rebuilt once with the full painted envelope. This happens before the tool-order step finishes, which prevents a recursive retry. Neither the fin contacts nor the printer scripts are trimmed to preserve a curved result. The writer still verifies the final motion sequence independently.

When some curved regions are accepted and others stay planar, Preview presents a temporary information notice, not an export warning. **Inspect rejected non-planar moves** in the Preview legend shows a representative rejected trial for each affected object instance. The red segment and end outlines show the attempted nozzle move and the colliding toolhead band at its two endpoints; the orange outline is the occupied footprint at its checked upper height. A final deposition collision selects its own sample even if no printable G-code exists. Inspection does not change path acceptance or enable export of rejected moves.

**Line Type** separates scheduled **Non-planar top surface** paths from **Z-contoured top surface** infill on ordinary layers. When present, these rows and the remaining planar top surface are grouped at the start of the list with independent visibility controls. The expanded path summary reports extruded centerline lengths from the processed G-code, not candidate patch area or a count of layers. For an in-project slice the same spatial lookup that assigns deposited mass to instances assigns these lengths, including paths outside the ordinary object markers. Where no native layer remains under the shell, its projected footprint identifies the instance. Imported G-code without instance information has only plate totals. Bricks, scarf ramps and bare changes of Z are not evidence of either top treatment.

Standard and brick perimeter layering remain available on the retained material. A native brick transition too short to accommodate a 1:2 rise/run is replanned locally after all perimeter layers exist. The same repair applies where a closing course at an Arachne junction or a ramp on a separate wall would hit a raised bead. The latter can occur even without a shared vertex.

After infill generation, ordinary and internal bridges are checked against raised brick beads on the same layer, including walls in other material regions. Arc-overhang layers also check the arcs and the nominal fill that must follow their anchors; those paths cannot simply move ahead of the wall. Layers at or below the plate's support tool-change limit cannot host a curved shell and need no additional fill repair. Clearance uses both the tip and the higher toolhead bands; a small residual rise beside a bridge can clear the tip but touch a wider shoulder.

A shared XY distance field fades both the stagger and its entry/exit thickness back to nominal on every affected layer of that material region. For offsets up to half a layer, each repair is confined to neighboring layers and the adjoining thickness transitions. Larger offsets retain the full-height fallback. A second repair limits the top and bottom of each bead to the tighter of its existing ramp and the fill clearance envelope. Multiplying the two ramps could steepen a previously printable transition. The fade width considers the first non-tip shoulder height, toolhead reach and neighboring bead width. Without that allowance a local repair can introduce a new shoulder collision on another layer where both walls were originally flat. The field is bounded so distant walls keep their original brick geometry. This is a path-generation heuristic; the final writer still checks each segment against the actual toolhead.

Buried brick ramps on a clearance-checked layer may print uphill so the nozzle does not descend into its own plateau. If the modeled toolhead can reach a neighboring ramp during the climb, the two advance in shared height bands without changing their bead paths. A band boundary within one output micron of a sampled vertex uses the vertex itself. This keeps the two ramps in step without introducing a Z-only move. Within bounded groups a shorter travel order is allowed only if it preserves the entry and exit and every pairwise order within toolhead reach. Travel between sections and deposition still undergo the normal collision checks.

Within a single island, region and tool, a raised brick wall can block a nominal fill or inner wall that would otherwise follow it. The writer indexes elevated segments by XY, then checks nearby segments against the actual toolhead bands. A blocked fill or eligible inner wall moves intact to just before the earliest obstructing wall. Inner walls do not cross outer walls, overhangs, curved shells or walls deferred until after infill. Distant paths retain their order; the writer still checks the resulting travel and deposition.

Scarf seams remain enabled on eligible planar walls; generated curved courses own their XYZ seam and are not scarfed again. Export checks and records scarf geometry at its emitted distance-interpolated Z, including its varying deposition height. If a starting lap would collide, the writer checks a complete conventional seam for that loop before emitting any part of the scarf. A conventional seam is not permission to pass an obstacle: if it also fails, the job is rejected.

L-seam tail reservations are restricted to Standard wall layering and paths without generated Z contours. Brick and curved courses keep their own uninterrupted paths. Reservations belong to the specific ordinary inner loop qualified during seam planning, not another wall with a nearby XY projection. Unclaimed tails are restored before leaving the perimeter pass.

Legacy Z contouring may process retained surfaces outside the curved-shell footprint. Paths touching the shell footprint (expanded by their bead width), its supporting column, and already variable-Z paths are excluded from that pass. The planar staircase foundation beneath a curved shell is unchanged by Z-contouring settings; the two surface generators do not independently reshape the same foundation. For an object with retained curved shells, ordinary contour generation is a sequential layer transaction. Candidate contours are checked against native paths, other candidates and the preceding layer; native paths are also checked against the new contours. A conflict restores the walls and other non-skin paths together. For ordinary top infill, up to three retries clamp positive offsets to zero and halve the remaining downward offsets in unison. Each retry checks the entire layer, including the possible native fallbacks for nearby lines. An unsuccessful layer reverts to native heights. A fill group containing only native lines and lowered top projections may precede an obstructing raised brick wall; the ordering check uses the actual quantized projection. This conservative preflight does not replace the writer's check of actual emitted order and coordinates.

During curved-job export, ordinary generated Z contours must pass strict deposition clearance, including paths printed earlier on the first layer that hosts a curved shell. An unsafe contour can return to its nominal planar height only if the complete restored path also passes clearance; this restores its original planar bead dimensions and flow calculation. This fallback does not apply to curved shells, scarf seams, brick walls or specialized variable-Z paths, and never discards extrusion. Neither fallback changes saved settings.

The supported slicing frame is horizontal. Rafts, held-back islands and simultaneous cut-plane segmentation are rejected. Tilted segments retain their separate restrictions. Detailed geometry and supported machine limits remain necessary even when a model passes the geometric patch selection. These checks describe planned motion against the configured geometry, not a certification of unknown physical toolhead dimensions.
