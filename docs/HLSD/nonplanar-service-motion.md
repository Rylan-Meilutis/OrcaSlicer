# Non-planar tool changes and parking

Once a curved course stands above the nominal layer, the nozzle can hit it
*on the way to* a dock, even when the dock itself is outside the bed. A park
endpoint or a nominal hop is not a clearance guarantee. A higher commanded Z
means more nozzle-to-bed separation, including on machines that move the bed.

[Curved-top planning](nonplanar-curved-tops.md) can defer a roof past a
support-material change or keep it planar. The final check is on **expanded**
commands in [GCode.cpp](../../src/libslic3r/GCode.cpp), not the printer name
or a match against the unexpanded template. An unverified move across an
already printed curved shell stops generation.

## Returning to ordinary layers

A by-layer job may contain an isolated short object whose roof is complete
well before another object's support interface. A higher ordinary layer can
close that local clearance window only after Orca checks the actual tool
order, all planned hosts, and the final ordinary deposition. It must clear
the entire physical roof by at least the configured curved descent and two
maximum layer heights. This applies only to a single model tool and never
releases a different curved path whose clearance is still required.

At that point the same machine contract required for planar slicing applies:
ordinary service must not plunge through already printed layers. A checked
handoff does **not** certify the internal movement of a firmware macro. A
literal park/selection or the recognized station sequence may run in this
ordinary interval only with its visible Z positions above the handoff.
For a remapped print, the captured tool-change and filament scripts in this
interval must preserve the checked command sequence, including the options
on each remapped tool selection. The handoff alone does not require a
startup calibration command.
Unknown macros and homing remain unsupported. Lower explicit travel or
contouring reactivates clearance checks against the full deposition history,
as does a subsequent curved shell. The bounded station contract below remains
mandatory for that sequence while a curved window is active.

## What can be checked

- **Explicit Cartesian motion.** Orca traces linear moves and their coordinate
  and extrusion modes. A non-depositing XY script with its own feedrate and
  no Z commands can receive a checked vertical lift above deposited geometry.
  Explicit Z moves are checked as written. A macro's final XYZ is insufficient
  to reconstruct its intervening moves.
- **Bounded station service.** [NonplanarService.cpp](../../src/libslic3r/GCode/NonplanarService.cpp)
  recognizes one specific park, select, clean, purge and return sequence. A
  verified upper and lower Z bound lets the head cross the whole print at
  clearance without assuming the station's XY exit. It does not identify
  firmware, query the printer or validate arbitrary station macros.

## Firmware and profile comparison

These are command contracts, not hardware test results. The Bambu references
are the manufacturer's slicer templates, not the firmware implementation.
The [Orca Prusa](../../resources/profiles/Prusa/machine) and
[Orca Bambu](../../resources/profiles/BBL/machine) machine profiles can
override or branch around these sequences.

| Machine or interpreter | Motion relevant to a curved shell | Orca treatment |
| --- | --- | --- |
| Prusa CORE One INDX, RME v8.0.2-RME | `G27 W3 … P2` can ramp Z during XY. `P0` and `Tn` can shift Z even with `S1 L0 D0`. The original cleaner uses station coordinates. | Only the bounded sequence below, with a verified excursion. |
| [Stock Prusa INDX, Buddy v8.0.3][indx] | Tool exchange disables leveling temporarily and applies Z offset differences around parking and pickup. Orca's `fdm_machine_common_coreone_indx.json` uses `G427 R2 P3` without a physical tool list, a mid-service Z move and a different purge. | Not the bounded sequence. The similarity of the tool-selection line is insufficient. |
| [Prusa XL, Buddy v8.0.3][xl] | Orca's XL 5T script can issue `P0 S1 L2 D0` before `Tn S1 L0 D0`. Full lift, mesh compensation and tool offsets can change Z. | Not the INDX service contract. |
| [Bambu X1 Carbon][x1], [P1P][p1p], [P1S][p1s], [A1][a1] (0.4 mm templates, 20251031) | The scripts include a move to `max_layer_z + 3` and an XYZ return. The AMS sequence also uses `M620`, `T` and `M621`. | The templates do not bound internal moves. No automatic lift around those commands. |
| [H2S][h2s], [H2D][h2d], [H2C][h2c] (0.4 mm templates) | Similar visible lift and return. H2D/H2C also select a hotend with `H`; H2C includes station or tower coordinates in `M620.14`. | No inferred trajectory for selection, wipe or nozzle exchange. |
| [Klipper built-in activation][klipper] | Selecting an extruder changes E state without an XYZ move. A [macro][macro] can do much more, including moving XYZ on [state restoration or offset changes][state]. | One literal, matching `ACTIVATE_EXTRUDER EXTRUDER=extruder` or numbered selector, relative E, Klipper flavor. No assumption that a custom `Tn` macro is equivalent. |
| [Marlin 2.1.2.5][marlin] | Tool movement depends on compiled mechanisms, [swap settings][m217], offsets and event G-code. [Nozzle parking][g27] has distinct Z modes. | Neither Marlin flavor nor a bare `Tn` or `G27` proves safe travel. |
| [RepRapFirmware / Duet][rrf] | `tfree`, `tpre` and `tpost` run with different active tool offsets. In the [Duet INDX example][duet-indx] drop-off lifts Z; `T-1` leaves it raised. | Installed macros and their active offsets matter. INDX hardware does not imply Buddy behavior. |

## Bounds for the recognized station sequence

**Maximum tool-change Z excursion** (`nonplanar_service_z_drop`) defaults to
`-1` (unknown). A nonnegative value is an operator assertion in millimetres,
not a requested hop. The adapter requires by-layer Cartesian output with
toolhead geometry, Marlin firmware flavor and relative E. It excludes belt
printers, rotated slice frames, axis remapping, manual changes, single-extruder
multimaterial mode and prime towers.

1. Startup contains one [`G427 T… R2 P3`][cal] listing both tools. The
   list uses physical tool IDs 0–7; [`Tn`][select] can apply firmware mapping.
   Orca checks the request, **not** calibration success, physical mapping or
   spool-join substitutions. In particular, the [CORE One 0.4 mm limit][zbound]
   on calibrated tool Z spread is **not** a bound on total station motion.
2. [`G27 W3 … P2`][park] specifies a relative lift, potentially while
   traversing XY. Optional `P0 S1 L0 D0` and then `Tn S1 L0 D0` suppress
   nominal lift and return, not [physical offset corrections][offsets].
   The bound covers **both directions** throughout the service, including
   the empty head between tools, all possible mapped tools and changes in
   leveling compensation. It assumes homed axes and normal operation.
3. The [`G12` cleaner routines][clean] enter, wipe and eject before a
   station-confined purge, then wipe, optionally eject and exit. [`G750`][coord]
   uses calibrated machine-space XY. [USB replacements][loader] can change
   these routines without changing a single line of the print file. Use
   `-1` with overrides or when any motion bound is unknown.
4. After the explicit Z restore, a filament-start script may set the
   selected tool's [heatbreak target][heatbreak] once with `M142 S…`
   (0–100 °C). A tool override, additional axes, repeated command or
   heatbreak command inside the park/clean sequence is not accepted.

Orca first targets the higher of the current Z and the highest deposited Z
plus the bound and 0.2 mm, checking the vertical move and upward headroom for
both the programmed park lift and the bound. It replaces the final nominal
Z restore with a return to this clearance height, commands both XY axes
explicitly and checks descent separately. [Tool remapping](../../src/libslic3r/GCode/ToolMapping.cpp)
must preserve the calibrated set under the mapping and the verified service
motion; passing a different command sequence through an unchanged height
calculation would invalidate the check.

[indx]: https://github.com/prusa3d/Prusa-Firmware-Buddy/blob/v8.0.3/lib/Marlin/Marlin/src/module/prusa/toolchanger_indx.cpp#L139-L202
[heatbreak]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/lib/Marlin/Marlin/src/gcode/temperature/M142.cpp
[xl]: https://github.com/prusa3d/Prusa-Firmware-Buddy/blob/v8.0.3/lib/Marlin/Marlin/src/module/prusa/toolchanger_xl.cpp#L277-L395
[x1]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20X1%20Carbon%200.4%20nozzle%20template%20change_filament_gcode.json
[p1p]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20P1P%200.4%20nozzle%20template%20change_filament_gcode.json
[p1s]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20P1S%200.4%20nozzle%20template%20change_filament_gcode.json
[a1]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20A1%200.4%20nozzle%20template%20change_filament_gcode.json
[h2d]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20H2D%200.4%20nozzle%20template%20change_filament_gcode.json
[h2s]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20H2S%200.4%20nozzle%20template%20change_filament_gcode.json
[h2c]: https://github.com/bambulab/BambuStudio/blob/master/resources/profiles/BBL/machine/Bambu%20Lab%20H2C%200.4%20nozzle%20template%20change_filament_gcode.json
[klipper]: https://github.com/Klipper3d/klipper/blob/master/klippy/kinematics/extruder.py#L279-L287
[macro]: https://www.klipper3d.org/Command_Templates.html
[state]: https://github.com/Klipper3d/klipper/blob/master/klippy/extras/gcode_move.py#L206-L260
[marlin]: https://github.com/MarlinFirmware/Marlin/blob/2.1.2.5/Marlin/src/module/tool_change.cpp#L1110-L1318
[m217]: https://marlinfw.org/docs/gcode/M217.html
[g27]: https://github.com/MarlinFirmware/Marlin/blob/2.1.2.5/Marlin/src/libs/nozzle.cpp#L214-L247
[rrf]: https://docs.duet3d.com/User_manual/Tuning/Tool_changing
[duet-indx]: https://docs.duet3d.com/Duet3D_hardware/Duet_3_family/INDX_Toolboard
[cal]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/marlin_stubs/G427.cpp#L20-L73
[zbound]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/feature/tool_offset_calibration/tool_offset_calibration.cpp#L74-L95
[park]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/marlin_stubs/pause/G27.cpp#L48-L131
[select]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/lib/Marlin/Marlin/src/gcode/control/T.cpp#L65-L116
[offsets]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/lib/Marlin/Marlin/src/module/prusa/toolchanger_indx.cpp#L140-L203
[clean]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/feature/nozzle_cleaner/nozzle_cleaner.cpp#L25-L156
[loader]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/common/gcode/gcode_loader.cpp#L100-L118
[coord]: https://github.com/Rylan-Meilutis/Prusa-Firmware-Buddy/blob/v8.0.2-RME/src/marlin_stubs/G750.cpp#L42-L82
