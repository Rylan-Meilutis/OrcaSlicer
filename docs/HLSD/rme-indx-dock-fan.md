# RME INDX dock-fan cooldown protocol

This Orca-to-firmware contract requires a matching firmware implementation. The reference is RME Prusa-Firmware-Buddy commit `16846cd7a`, in `src/marlin_stubs/M979.cpp` and `src/feature/dock_cooldown/`. An older firmware may report or ignore the unknown command and will not provide automatic cooldown.

## Commands

`M979 S1 C180` enables a 180-second timer. Orca offers 30–1800 seconds. The firmware accepts integer durations of 1–86400 seconds and defaults to 180 when C is omitted. Orca emits the command once before machine start G-code, not repeatedly at layer changes. `M979 S0` returns to the stored manual duty. A bare `M979` queries the controller; invalid mode and time combinations do not change its state.

M979 is a dedicated RME command. A manual P6 request changes the stored manual duty, not the active automatic duty. The S and C operands contain no tool identifiers, so physical-tool remapping leaves the command unchanged.

## Timer and preview

The firmware starts the fan before a physical park and restarts its deadline at completed release. Automatic duty is full while the timer is outstanding, otherwise off. It is timed cooling, independent of print state. A parked nozzle has no live temperature reading: the timer is not a thermal safety measurement.

[Thermal preview](warp-mitigation.md) uses only explicit P0 parks in timed mode on a declared dock. Each restarts the interval on the processed motion timeline. An interval overlapping another interval does not count twice; a final pending interval carries into the cooldown estimate. The commanded PWM remains unknown during automation. The modeled duty assumes successful parks at the indicated times, not implicit parks, recovery, stalls or hidden firmware moves. The preview cannot change fan commands or shorten a physical cooldown.

## Orca settings

The printer capability `support_rme_indx_dock_fan_cooldown` defaults to false globally. When false, Orca emits no M979 commands. With the capability enabled, `rme_indx_dock_fan_cooldown` selects S1 or S0, and `rme_indx_dock_fan_cooldown_time` supplies the minimum duration (default 180 seconds). These controls are in Printer Settings → Basic information → Accessory.

The RME INDX system preset enables the capability and automatic mode by default; stock and other printer presets remain unchanged. Existing customized presets and saved projects can override inherited values and must be checked explicitly. Changing these options regenerates G-code, not slicing geometry. No slicer thermal estimate is used to turn the fan off, and no printer commands are sent directly by editing the settings.
