# Voron Stealthburner CW2.5 / Revo Voron reference envelope

This explicitly selected, conservative reference model represents the official
CW2.5/Revo Voron CAD assembly with its MGN12 carriage and 330 mm reference beam.
It is **not a complete Voron printer model**, a certification of a stock printer,
or an automatic match for every Stealthburner. Other hotends, different ducts,
probes, wiring, longer rails, gantry supports and user modifications require
their own verified collision geometry. The catalog entry never matches printer
notes automatically.

## Source and license

The source assembly is by Voron Design, distributed under GNU GPL version 3:

- Repository: <https://github.com/VoronDesign/Voron-Stealthburner>
- Revision: `1572a42e6df5d2f0ddf04a2145be4dc9c3693723`
- CAD: [Stealthburner_CW2.5_Assembly.step](https://github.com/VoronDesign/Voron-Stealthburner/blob/1572a42e6df5d2f0ddf04a2145be4dc9c3693723/CAD/Stealthburner_CW2.5_Assembly.step)
- Source SHA-256: `afced4dad35ddf30f4a67d28e2ee8d9bef81b9459e6edcd806acb602ad2688fb`
- [Original license](https://github.com/VoronDesign/Voron-Stealthburner/blob/1572a42e6df5d2f0ddf04a2145be4dc9c3693723/LICENSE), also supplied as `voron_stealthburner_LICENSE.txt`.

The derived STL and catalog bounds are modified representations of that source,
not original Voron CAD exports. They retain GPL-3.0 licensing. There is no
warranty of printability or collision safety for hardware differing from the
reference assembly.

## Coordinates and conservative simplification

The assembled Revo nozzle axis is X≈0, Y=0.1999976377898638 mm. Its lowest solid
surface is Z=-0.08438566553247985 mm. This includes the parent assembly transform,
not merely the nozzle feature's local placement. The generator translates that
assembled XYZ origin to (0,0,0) and preserves its orientation; the front shroud
is toward negative Y. It verifies the pinned source hash and expected assembled
nozzle position before generating geometry.

The model uses exact CAD-solid bounds, not spline control-point bounds or an
arbitrarily decimated mesh. Below 20 mm, horizontal CAD intersections preserve
the nozzle taper and lower duct height changes with finer bands near the tip.
Each occupied section is enclosed in a rectangular projection. XY coordinates
round outward and lower Z coordinates round downward to a 0.001 mm grid.
These boxes can reject feasible paths but must not remove occupied CAD space.
The STL visualizes the same conservative boxes used by the catalog.

The two long reference rail/beam components remain fixed in X as the nozzle
travels. Their X bounds therefore extend by the complete reference assembly
span in either direction relative to the nozzle, rather than incorrectly moving
only a centered finite rail with it. This does not describe longer machines or
unmodeled rail supports. Components above 20 mm use their complete bounds from
their lowest occupied height, conservatively retaining upper projections.

## Reproduction

Download the pinned STEP linked above and run with FreeCAD's Python environment:

```sh
python scripts/generate_voron_collision_model.py Stealthburner_CW2.5_Assembly.step output-directory
```

The script generates the bounded-size binary STL and corresponding catalog entry.
It performs no network access and changes no printer presets. Exact source CAD
and the generation script are the preferred form for modifying this envelope;
do not edit the generated STL to loosen a collision constraint.
