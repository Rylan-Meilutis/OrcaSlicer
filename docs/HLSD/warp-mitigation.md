# Thermal deformation and bed adhesion

## Optional deposition slowdown

The Speed page's `shrinkage_slowdown` controls are opt-in, including per-object
overrides. Supported walls and solid infill receive a bounded speed reduction
within the selected distance of heading changes of at least 60 degrees, and on
straight runs exceeding the configured length. Collinear subdivisions count as
one run; direction is compared against the run's initial heading with a 5-degree
tolerance. Run detection is local to each extrusion path, not across travels or
separate extrusion entities. Closed-path corner zones wrap around the seam.

The initial controls are 70% speed, a 20 mm/s floor, 40 mm long-run threshold and
3 mm corner zones. These are tuning starting points, not material-derived stress
limits. Existing lower speed limits remain lower. Paths are split at zone
boundaries without changing extrusion width, flow or deposited geometry;
overlap samples remain available to fan and temperature controls. Treated paths
use segmented linear output rather than fitted arcs. Bridges, arc overhangs,
support, ironing, scarf joints and nonplanar paths retain their own controls.
Neither automatic risk screening nor material selection enables this setting.

Slower deposition may improve bonding, but does not remove thermal contraction;
additional time and local heating may also worsen a particular print. No change
in predicted bow or guaranteed bed adhesion is inferred from the speed setting.
Firmware still owns acceleration and junction deceleration. Changing these
controls invalidates G-code export, not the geometric slicing steps.

## Screening model

The reduced-order model evaluates connected cross sections through the first
layer of each printable, transformed model instance. Disconnected feet are not
joined across their empty bounding box. Each contact is represented by a strip
whose length is twice its greatest contour distance from its centroid. The solid
base thickness is the lesser of object height and configured bottom-shell
thickness (including the bottom-layer count). Holes remain holes in the section;
their stress concentrations and spatially varying plate stiffness are not solved.
The model is a screening calculation, not finite-element analysis.

For applicable amorphous polymers, solid thermal strain is alpha * delta_T.
The stress-free reference is bounded by glass transition and deposition
temperature, rather than treating the entire nozzle-to-room drop as elastic
shrinkage. For a linear bed-to-chamber gradient through thickness h, free strip
curvature is alpha * delta_T / h; centre-to-edge bow is curvature * length^2 / 8.
Uniform cooling separately produces free dimensional contraction strain * length.
Fully restrained uniaxial elastic energy per area is E * strain^2 * h / 2,
with thickness converted to metres for J/m².

For semicrystalline resins, the stress-free reference is bounded by the published
melting endpoint instead of Tg: crystals can transmit stress above Tg. Extending
solid CTE and room-temperature modulus to this reference is a no-relaxation
screening scenario, not a measured cooling curve. Separately, mass conservation
gives a full amorphous-to-crystalline isotropic contraction bound of
`1 - cbrt(rho_amorphous / rho_crystalline)`. The displayed interval runs from zero
to that bound times contact span; it does not assume the printed part becomes
fully crystalline. This term is not added to thermal contraction or curvature:
phase fractions and through-thickness crystallization kinetics are not known.
Uniform phase shrinkage cannot establish curl. The interval therefore does not
alone trigger automatic mitigation. These calculations cover thermal screening
and phase-volume uncertainty, not a solved crystallization-induced warp field.

These are limiting scenarios, not confidence intervals or observed deformation.
Relaxation and restraint can reduce deformation to zero. Chamber and bed targets
are not measured polymer temperatures. With no chamber target the ambient
scenario uses the configured room temperature (default 20 °C). Drafts, transient reheating,
anisotropy, infill compliance and temperature-dependent modulus are not resolved.
The small-deflection approximation becomes qualitative at large bow.
Multi-material objects use the envelope of assigned model materials across their
contact sections, not an invented homogenized composite modulus. Modifiers and
feature assignments are included conservatively; spatial material interfaces are
not mechanically simulated. Supports are not treated as model material.
Unknown data never implies safe geometry.

## Layer and cooldown analysis

**Preview → Thermal stress** uses the processed G-code. Automatic mitigation
runs this on the slice worker. Otherwise selecting the view requests a
cancellable analysis of the current slice or an imported file with settings.
The worker owns a compact move and thermal-command snapshot. Stale results
cannot replace another plate's field. It does not reslice, modify the file
or send printer commands. The optional **Static 3D stress** field is a
separate calculation with its own material and convergence requirements.

The layer model is a comparative estimate for unfilled ABS, ASA, HIPS, PLA,
PETG and PC. It does not gate the toolpath strategies below.

* Integrate deposited beads into a grid centred on the printed footprint (3 mm
  pitch). Resolve the active growth surface in bands at most 0.2 mm high.
  Retain four fresh bands, then combine connected, buried material in
  1 mm intervals, preserving heat and the deposition moments. This avoids
  mixing each new hot ply directly into a whole cold interval. For a
  variable-height course with verified start and end dimensions, traverse
  the sloped bead centre and account separately for its upper and lower
  faces. Without that metadata, use the nominal G-code cross section.
  Each crossed cell receives its fraction of commanded volume in 3D and
  a directional thermal moment. Model and
  support/brim stacks at the same XY are mechanically independent. Service
  paths, skirt, purge, ironing and unrecognized polymers do not add stiffness;
  their move times still count. Unsupported material and unresolved
  connections give partial coverage. Separate vertical runs within a band
  keep their own heat and only the bed-connected stack carries a reaction.
  Bottom bead projections must overlap to connect a strip. These are
  bounding extents, not full within-cell topology: closely spaced roads
  or cavities below the grid resolution can still be unresolved. Large jobs
  have explicit memory and work limits.
* Each column solves implicit vertical heat diffusion with bed conduction,
  convection on exposed surfaces, and capacity-weighted reheating. Where a
  model road lands on an overlapping support face (within 0.02 mm in Z),
  couple the two stacks through the shared area in the same implicit step.
  Estimate coverage at five positions across the model road and at
  sub-bead intervals along its in-cell length, testing the union of the
  finite-width support segments. Only moves contributing to that contact
  appear in the contact view, even after older bands are combined. The
  model can miss very narrow contacts and roads whose centerlines fall
  on opposite sides of a grid boundary.
  The two half-thickness resistances add in series with no additional
  interfacial resistance. Remove convection on the joined area. That is an
  ideal thermal contact, **not** a mechanical bond. A gap or a brim below a
  model is not treated as a support interface. Deposit
  at the midpoint between the start and end of material deposition on each
  time interval; a pre-print wait is not cooling time for a later road.
  The six-interval budget per layer prioritizes long waits, tool changes
  and transitions between models and auxiliary material. A broad solid or
  internal bridge course (at least 16 grid cells of projected bead area)
  can use the remaining subdivisions.
  Subdivide by deposition time relative to h²/(2α), where h is the active
  band thickness and α the reference diffusivity. The intervals follow
  the actual move order, including tool-change waits. The output still
  samples every path at the end of its layer. Additional subdivision stops
  near one eighth of the work budget; all steps count toward the hard limit.
  Use commanded bed and chamber temperatures where available. An explicit
  bed shutdown during deposition makes the heated-bed estimate unavailable.
  A wait threshold
  (M191) is not the operating setpoint (M141). Targets and calculated move
  times are not sensor or stopwatch measurements. Only deposited material
  at bed level contributes sheet contact. A narrow rib leaves shoulder
  area exposed to chamber air. Neighboring columns mask overlapping
  wall heights but do not exchange heat laterally.
* Local part cooling integrates the time each exposed column top spends
  within reach of the moving nozzle during extrusion, weighted by fan duty.
  Travel does not contribute. Extruding supports or an unmodeled polymer
  such as TPU can still cool nearby modeled material. The 6 mm radius is a
  configurable sensitivity assumption (zero disables the effect), not a
  measured duct pattern. A spherical reach omits the
  [directionality of the local jet](https://link.springer.com/article/10.1007/s40964-022-00271-0).
  Enclosure circulation takes the largest declared auxiliary, exhaust or
  dock channel duty at each instant, weighted by time, not the sum of PWM
  fractions. [Timed dock cooling](rme-indx-dock-fan.md) is estimated from
  explicit parks; other unknown duty is excluded. The nominal
  10 W/(m² K) background and 100 W/(m² K) local forced-air endpoints are
  [sensitivity scenarios](https://www.mdpi.com/2079-3197/12/2/27).
  The configurable 20 W/(m² K) enclosure-fan scenario is illustrative,
  within the [KU Leuven forced-convection range](https://iiw.kuleuven.be/onderzoek/aml/technologyoffer/FFFthermalsimulation/t4f3-_manual_v1.pdf#page=9).
  This is not CFD or a fan calibration. Exhaust control, leaks and the
  location of each fan are not recoverable from the commands alone.
* Below the locking temperature, estimate restrained tensile stress as
  E α max(0, Tlock − T). Integrate the thermal moment using bead height
  above the bed and distribute it over four in-plane directions. Solve
  [shear-flexible strips](https://interactivetextbooks.citg.tudelft.nl/computational-modelling/structural_linear/timoshenko_md.html)
  for rotation, with free end moments and a rigidly bonded base. Vertical
  nodal reactions come from virtual work; interior nodes share their load
  between cells. A gap breaks the vertical load path. Strips shorter than
  three cells have insufficient resolution. The isotropic shear estimate
  uses a Poisson ratio of 0.35, not measured interlayer properties.
* **Upward curl** is a separate local free-curvature calculation for each
  vertically contiguous section, including roofs above voids. Assume the
  growing section stays flat but can contract axially. A new bead takes
  the section's pre-deposition mean axial contraction as its reference.
  For volume elements with effective axial modulus E and height z, integrate
  E, Ez and Ez² to obtain A, B and D. Include the through-bead second
  moment, not just the height of the bead centre. With positive contraction
  strain equal to the reference plus α max(0, Tlock − T), integrate E times
  this strain and its first moment to obtain N and M. The section's mean
  strain is N/A. Releasing bending restraint gives an upward curvature of
  max(0, (M − BN/A)/(D − B²/A)), converted from inverse mm to inverse m.
  It is zero for uniform contraction. A later pass that cools on a shorter
  substrate can bend the section even after temperatures have equalized.
  Neither the free span nor the interface toughness is known; curvature
  is **not** a prediction of lift, detachment or a nozzle strike.
* Layer colours show the maximum sampled along each move at that layer's
  end. The readout is the plate peak for the selected source move. Load
  (N) is the upward demand per grid cell, not pressure or peel strength;
  compare the same part at the same resolution. Gray is missing coverage,
  not zero. The cooldown field is the maximum per cell over the selected
  window, not necessarily a simultaneous distribution. The printing peak
  also samples the structure just before the next deposition: an extended
  pause can cause a peak that disappears once the material reheats.
  **Peak stress** uses the maximum for that material in the occupied band;
  curl fields use the peak for the section containing that band. They
  describe locations over time, not a simultaneous state or the lifetime
  of an individual bead. Interpolated speed-preview vertices use the real
  move's sample and contribute neither time nor mass a second time.
  **Upward curl above supports** colors only contact-side model bands.
  The 90th percentile uses the estimated touching area, not the number of
  G-code segments. A single peak and its location can be grid-sensitive.
* **Footprint map** looks down on the whole plate at the selected layer,
  including areas where no new bead was deposited. Its scale runs from
  zero to that observation's peak, independently of the path legend.
  Hover for printer coordinates and local values. A coarse map pixel
  retains the maximum in its block of cells, not a sum of their loads.
  For peak fields the map spans the full selected interval. **Support
  contact map** projects model-side contact peaks even under an opaque roof.

The layer scenario uses the [ABS P400 values in Table 3](https://www.mdpi.com/2073-4360/14/5/879)
including its 94 °C glass transition. ASA combines Stratasys transport
at 0–90 °C and Luran S 778 T stiffness at −10 to 65 °C
(see [reference data](thermal-material-data.md))
and midpoints of the generic ASA expansion and transition ranges below.
Interpolate within each table, holding its nearest endpoint outside the
test range. These endpoint values are assumptions, not melt measurements.
For the other layer scenarios:

* HIPS combines [3DXTECH HIPS](https://irp.cdn-website.com/8ecbc4ef/files/uploaded/HIPS_TDS_v03.pdf)
  (1040 kg/m³, tensile modulus 1.35 GPa, Tg 100 °C) and midpoints of
  [generic HIPS ranges](https://www.modulusmetal.com/ps-polystyrene/ps-hi-polystyrene-high-impact-hips-material-data-sheet/)
  for conductivity (0.16 W/(m K)), heat capacity (1400 J/(kg K)) and
  thermal expansion (79.55 µm/(m K)). These do not characterize the
  strength of a particular HIPS/ASA joint.
* PLA uses [Table 1 of the PLA/ABS thermal study](https://www.mdpi.com/2073-4360/14/9/1714):
  0.13 W/(m K), 1240 kg/m³, 1800 J/(kg K), 41 µm/(m K) and the 57 °C DSC
  transition. The modulus is the 2.8 GPa reference below. This is the
  amorphous contribution only, not a prediction of crystallization.
* PETG combines the unfilled reference in [Table 5 of the PETG transport
  study](https://doi.org/10.1038/s41598-026-70068-6) at room temperature
  (0.196 W/(m K), 0.091 mm²/s) with the Eastar expansion, modulus and
  transition below.
* PC uses [Stratasys PC, Tables 3–4](https://www.stratasys.com/-/media/files/material-spec-sheets/mss_fdm_pc_1117a.pdf):
  0.2902 W/(m K) and 0.159 mm²/s at 60 °C, 49.19 µm/(m K), 142.53 °C
  and 2.13 GPa. For PC and PETG, volumetric heat capacity is k/α.

These scenarios do not characterize the selected spool. Each material
retains its own directional moments and stress law in a mixed cell.
Other than ASA, stiffness is constant even in hot regions that develop no thermal stress.
The model omits creep and interfacial release. Results are not upper
bounds on deformation or force.

Post-print cooling begins at the last printing temperatures. For bed and
air separately, T(t) = Troom + (Tstart − Troom) × 2^(−t / half-time).
A zero half-time holds that temperature; a zero time window skips cooldown.
The default 10-minute window, 10-minute bed half-time and 20-minute chamber
half-time are user-editable scenarios, **not** cooling measurements. Use
logged temperatures for the actual enclosure and fan state if available.
The comparison doubles the chamber half-time under the same bed curve,
deposition history and time horizon when the resource budget allows. A lower
peak over that window may simply delay the same load until the part is
colder. It does not establish less distortion at room temperature.

**Compare cooling** replays the same moves and deposition times with an
optional constant chamber air temperature during printing and/or the local
part fan and enclosure circulation contributions excluded independently.
Zero uses the original temperature history, including the chamber target
when supplied. The trial starts cooldown from its own final temperatures.
The trial can override the bed and chamber half-times independently. In
the comparison controls, zero inherits the corresponding baseline curve;
**Hold chamber air temperature after printing** instead keeps the air at
the trial's final printing temperature for the entire cooldown. The bed
still follows its own curve. Compare the final bed and air temperatures as
well as the loads: a warmer trial may simply be cooling more slowly.

**Match final bed and chamber temperatures** isolates cooldown duration.
It scales both half-times and the observation window together, so each
boundary reaches the same temperature as the baseline at the end. A held
boundary stays held. The deposition history and any remaining dock fan
timer retain their real durations. The plastic may still be warmer or
colder at the end: the comparison does not assume thermal equilibrium.

The selected layer, printing peak and cooldown peak are compared on the
same grid. Peaks can lie in different cells. The trial stores only layer
summaries: the map and path colors remain the original estimate. No G-code,
printer controls or presets are changed.

### Build surface reference

The selected reference does not identify the installed plate or change
temperatures. The guide uses the following manufacturer information.

| Surface | ABS / ASA guidance | Added smooth film |
| --- | --- | --- |
| Prusa [smooth](https://www.prusa3d.com/product/smooth-pei-print-sheet/), satin, textured | [ABS](https://help.prusa3d.com/article/abs_2058) 80–110 °C; [ASA](https://help.prusa3d.com/article/asa_1809) 105 °C first, 110 °C later | [0.175 mm](https://www.prusa3d.com/product/pei-ultem-sheet/) on smooth only |
| Bambu [smooth](https://bambu-lab-global.myshopify.com/products/bambu-smooth-pei-plate) and [textured](https://bambu-lab-global.myshopify.com/products/bambu-textured-pei-plate) PEI | 90–100 °C; glue specified on smooth | 0.125 mm on smooth only |
| [Fabreeko GoldGrip smooth](https://www.fabreeko.com/collections/ldo-v0/products/fabreeko-v2-4-trident-dual-sided-pei), including Voron sizes | 90–110 °C | 0.25 mm |
| [BIQU CryoGrip Pro](https://neo.bttwiki.com/en/docs/accessories-docs/build-plate/cyrogrippro/) | Glacier lists both; Frostbite lists ABS, not ASA. Do not transfer the PLA/PETG low-temperature claims. | unknown |
| Bambu SuperTack | No verified ABS/ASA recommendation used | unknown |

The film term is thickness / conductivity in series with the lowest
polymer band. [ULTEM 1000](https://www.alltemated.com/wp-content/uploads/2025/02/Ultem-1000-datasheet.pdf)
at 0.22 W/(m K) is a **proxy** for these smooth films. Unknown coatings
get no added film term, not a claim of infinite conductivity. Steel, glue,
roughness, contact resistance and failure energy are not inferred from the
surface name. Temperature recommendations are not adhesion measurements.

### Per-plate surfaces and material corrections

**Project Settings → Manage build surfaces** edits a local library. Selecting a
named surface for a plate stores its own versioned snapshot in that plate's
3MF metadata. A project does not need the originating library and changes to
one plate never update its siblings. Compatibility is by printer model (all
nozzle variants), falling back to preset identity for printers without a model.
An empty list means all printers. An incompatible project copy is retained for
inspection and must be changed before printing.

A named surface inherits the project bed type unless an explicit temperature
profile is chosen. This keeps the printer's plate identifier and scripts intact.
On a private slicing configuration, the signed offset for the exact filament
type is added once to each supported first- and later-layer target, before bed
selection and placeholder expansion. Zero (unsupported) stays zero. Negative
or zero results and values outside the temperature field's range are errors,
not a request to clamp. Absolute values hard-coded in custom scripts are
unchanged. Native Satin PEI entries inherit the smooth high-temperature entry
per slot and per stage when set to −1.

Optional measured separation work is per surface and material, in J/m².
The thermal preview compares it with the sum of fully restrained strain
energy in the connected column divided by its bed contact area. It reports
the cell with the largest ratio among measured contacts. A missing measurement
or conflicting measurements in a contact cell give no comparison. This stored
energy scale is not a crack energy release rate, a detachment prediction, or
a reason to change the toolpath. The reference by itself never sets an offset.

## Published data

Published references below supply solid CTE ranges (1/K), glass transition
ranges (C) and bulk room-temperature Young's modulus (Pa):

| Material | CTE | Glass transition | Maximum modulus |
| --- | --- | --- | --- |
| ABS | 80–100e-6 | 95–105 | 3.0e9 |
| ASA | 85–105e-6 | 95–105 | 2.9e9 |
| PC | 75–80e-6 | 140–150 | 2.4e9 |
| HIPS | 80–90e-6 | 101.1 | 2.0e9 |
| PETG | 51e-6 | 80 | 2.1e9 |
| PMMA | 90–110e-6 | 45–115 | 3.3e9 |
| PLA | 80–85e-6 | 45–65 | 2.8e9 |
| PP | 130–180e-6 | -20–20 | 1.8e9 |
| PA6 | 80–90e-6 | 45–80 | 2.8e9 |
| PA11 | 85–120e-6 | 40–55 | 1.4e9 |
| PA12 | 120–140e-6 | 40–50 | 1.4e9 |
| POM | 160–180e-6 | -85–-75 | 3.2e9 |
| PPS | 50–70e-6 | 85–100 | 3.7e9 |
| PEEK | 50–70e-6 | 145–155 | 3.7e9 |

- [ABS](https://analyzing-testing.netzsch.com/en-US/polymers-netzsch-com/commodity-thermoplastics/abs-acrylonitrile-butadiene-styrene-copolymer)
- [ASA](https://analyzing-testing.netzsch.com/en-AU/polymers-netzsch-com/commodity-thermoplastics/asa-acrylonitrile-styrene-acrylate-copolymer)
- [PC](https://analyzing-testing.netzsch.com/en-US/polymers-netzsch-com/engineering-thermoplastics/pc-polycarbonate)
- [PMMA](https://analyzing-testing.netzsch.com/en-US/polymers-netzsch-com/engineering-thermoplastics/pmma-polymethylmethacrylate/): Tg depends on tacticity; the upper endpoint is the screening scenario.
- HIPS: [Versalis E05](https://versalis.eni.com/assets/documents/versalis/en/portfolio/polimeri-e-intermedi/stirenici/schede-tecniche/gpps-hips/TDS_ENG_HIPS_E05.pdf) supplies 90e-6/K CTE and 1.9 GPa modulus; [INEOS 495N](https://www.ineos-styrolution.com/Product/HIPS_Styrolution-PS-495N_SKU200400070622_lang_es_ES.html) supplies 80e-6/K and 2 GPa. The 101.1 C transition comes from the unfilled HIPS filament in [Sieradzka et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8623337/), not Vicat or HDT. Combining different grades is an explicit representative approximation.
- PETG: [Eastman Eastar 6763](https://productcatalog.eastman.com/tds/ProdDatasheet.aspx?pn=Eastar+6763+copolyester&product=71040786) supplies 51e-6/K CTE, 80 C Tg and 2.1 GPa injection-molded tensile modulus. CTE is measured over -30 to 40 C; carrying it to Tg is a constant-CTE screening extrapolation, not a measured high-temperature curve. These are representative grade values, not universal PETG bounds.

- PLA: [ORNL thermal-property measurements](https://www.osti.gov/servlets/purl/1463519) for solid CTE; [NETZSCH PLA](https://analyzing-testing.netzsch.com/es/polimeros-netzsch-com/commodity-thermoplastics/pla-polylactide-polylactic-acid/) for Tg, modulus and melting endpoint. Its cooling example also illustrates why full crystallization must not be assumed.
- [PP](https://analyzing-testing.netzsch.com/id/polimer-netzsch-com/commodity-thermoplastics/pp-isotactic-polypropylene), [PA6](https://analyzing-testing.netzsch.com/en-US/polymers-netzsch-com/engineering-thermoplastics/pa6-polyamide-6), [PA11](https://analyzing-testing.netzsch.com/es/polimeros-netzsch-com/engineering-thermoplastics/pa11-polyamide-11), [PA12](https://analyzing-testing.netzsch.com/nl/polymeren-netzsch-com/engineering-thermoplastics/pa12-polyamide-12/) reference solid properties and transitions.
- [POM homopolymer](https://analyzing-testing.netzsch.com/en-US/polymers-netzsch-com/engineering-thermoplastics/pom-homo-polyoxymethylene-homopolymer), [PPS](https://analyzing-testing.netzsch.com/da/polymerer-netzsch-com/high-temperature-resistant-thermoplastics/pps-polyphenylenesulfide/), [PEEK](https://analyzing-testing.netzsch.com/ja/polymers-netzsch-com/high-temperature-resistant-thermoplastics/peek-polyetheretherketone) reference solid properties and transitions.

| Resin | Melting endpoint C | Amorphous / crystalline density g/cm³ | Phase-density reference |
| --- | --- | --- | --- |
| PLA | 160 | 1.248 / 1.290 | [PLA morphology study](https://www.sciencedirect.com/science/article/abs/pii/S0032386116305948) |
| PP | 165 | 0.855 / 0.936 | [Isotactic PP study](https://research.chalmers.se/publication/549830/file/549830_Fulltext.pdf) |
| PA6 | 235 | 1.08 / 1.23 | [Verdu, polymer properties](https://sam.ensam.eu/bitstream/handle/10985/18689/PIMM_OMSC_2011_VERDU.pdf?isAllowed=y&sequence=3) |
| PA11 | 190 | 1.01 / 1.18 | Same reference; polymorph-dependent endpoint |
| PA12 | 180 | 0.99 / 1.085 | [In-situ PA12 deformation study](https://www.mdpi.com/2073-4360/11/6/1001) |
| POM | 190 | 1.215 / 1.492 | [POM feedstock study](https://www.mdpi.com/1996-1944/13/7/1535) |
| PPS | 290 | 1.32 / 1.43 | [Toray resin properties](https://www.plastics.toray/de/technical/torelina/tec_029.html) |
| PEEK | 345 | 1.265 / 1.400 | [PEEK morphology reference](https://pmc.ncbi.nlm.nih.gov/articles/PMC2040108/) |

Upper endpoints are used for the displayed scenario. These representative bulk
ranges are not guaranteed bounds for every spool. `PA`/`Nylon` uses the independent
envelope of PA6/11/12 properties, flagged as a family scenario, not identified
nylon chemistry. Named nylon grades use their own references. Aromatic nylons,
copolymers, foamed grades, unknown materials and proprietary blends without a
matching reference remain unassessed rather than silently treated as ABS.

CF/GF variants of the listed resins receive a separately labelled **resin-only
screening scenario**. It takes no credit for reinforcement reducing contraction,
does not assign a fictitious fiber fraction, and does not report the matrix stored
energy as composite energy. Fiber alignment, loading, moisture and stiffness can
change actual deformation; the resin scenario is not a guaranteed directional
bound or a composite constitutive model. See [NETZSCH's anisotropic-filler
measurements](https://analyzing-testing.netzsch.com/en-AU/blog/2021/why-the-effect-of-anisotropic-fillers-on-thermal-expansion-is-process-dependent/).
Case, spaces and CF/GF separator spelling are normalized, but arbitrary additive
suffixes are not dropped. No spool-density inference of crystallinity is used.
Published molding shrinkage is not added to CTE strain as isolated crystallization
strain. Arc-cooling heat capacity is not a substitute for these mechanical data.

## Decisions and mitigation

A contact whose estimated free bow exceeds its configured layer height prompts
an adhesion precaution. This resolution-based decision is distinct from bed
failure prediction. Small ABS parts do not trigger merely because they are ABS.
Dimensional contraction is reported separately; uniform contraction is not curl.
Unsupported-edge curl remains the existing toolpath-stage analysis, not an
inference from material name or the base-bow model.

Bed detachment remains **unknown**: configuration does not specify a measured
peel/fracture law for the actual polymer, plate, adhesive and surface condition.
Stored elastic energy is not compared to fabricated adhesion energy or to
published shear strength (different units and failure mode).

Automatic mitigation defaults off. During slicing, elevated base-bow potential
can select a continuous outer brim only for the affected object; it does not
propagate across the plate. PETG estimates alone can trigger a warning but do
not justify adding an automatic warp brim. Overhang and curled-perimeter
slowdowns remain a separate mitigation. Suggested brim width is a bounded policy of twice estimated
bow, limited to 3–10 mm; it is not a solved adhesive width. Larger existing brims
and inner coverage remain. Painted ears are unioned into automatic continuous
coverage, and automatic mouse-ear mode is retained. By default the configured
gap is retained. **Anchor automatic ABS and ASA brims** can instead close
the outer gap on elevated-risk objects when the brim and the first-layer
walls are the same polymer. It follows the compensated footprint, including
when first-layer compensation would otherwise have left a gap. Hole gaps,
neighbor clearances and explicit object brim overrides are not closed.
Touching extrusion footprints do not prove fusion or sufficient bond
strength, and the brim can be harder to remove. Brim width remains editable in Auto and painted-plus-mitigation
modes; automatic brim generation treats it as a minimum. Rafts, belt-printer
adhesion and explicit object overrides are preserved. Temperatures
and structural geometry are not changed. Auto does not override the filament
cooling profile. The material-aware cooling assistant in Filament → Cooling is an explicit
profile edit, not an effective slicing override. It selects a compatible system
preset of the exact material type, preferring the inherited preset, then the same
filament product, then a generic material preset. Printer-specific presets win
over all-printer references at equal priority. No arbitrary other brand is used.
Cooling fan limits, feature fans, first-layer ramps and layer-time controls come
from that resolved reference. Variant fan values match by nozzle-variant name,
not array position. Only the selected variant's fan values and shared cooling
settings are edited; unused variants are untouched and do not disqualify a
reference. A missing selected-variant match leaves the entire edit unapplied.

ABS, ASA and PC use a conservative no-ordinary-part-cooling policy while retaining
the reference's bridge/overhang/interface settings. Filled materials and blends
retain their own exact material reference's policy. First-layer part cooling is
zero; auxiliary cooling is zero for those three materials or when the printer
does not declare an auxiliary fan. Temperatures, exhaust/filtration, flow and all
other presets are untouched. Users review the visible edits and save through the
normal preset workflow; clicking the assistant does not enable a persistent
override. Missing material/printer references require manual configuration.

The low-cooling policy follows the [Prusa cooling guidance](https://help.prusa3d.com/article/cooling_127569)
and large-print guidance in the [Prusament ASA datasheet](https://prusament.com/wp-content/uploads/2022/10/ASA_Prusament_TDS_2022_16_EN.pdf).
It is not a calibrated airflow model or a simulated stress reduction. PWM is
hardware-dependent, which is why other material recommendations reuse compatible
presets rather than a universal percentage table. Cooling edits may affect
surface quality and require validation for the actual filament.

During G-code generation, Auto mode also limits first-layer ABS and ASA model walls and
solid fill on elevated objects to 75% of the applicable configured first-layer
speed. Lower speed limits still apply. The screen is cached once per export;
small objects below the geometry-based threshold, other materials, later layers,
raft-supported objects, belt printers, supports, skirts and prime structures are
excluded. No path, extrusion amount, temperature or saved speed is changed.
This is a separate first-layer adhesion precaution based on
[Prusa first-layer troubleshooting](https://help.prusa3d.com/article/first-layer-issues_1804),
not a force-model result or a measured adhesion margin. It addresses deposition
of exposed first-layer features, including lettering, independently of later
cap-contraction loads.

An unmitigated elevated estimate produces a warning. Adequate continuous brim or
raft produces an informational note, not a warning or certification of safety.
The note only confirms mitigation and asks the user to validate changes before
printing. The Others page opens the detailed assessment in a modal dialog, with
an explicit action to apply process recommendations; opening or closing it changes no settings.
The one-click process action does not edit filament presets or enable the
automatic option. The modal directs users with elevated ABS or ASA contacts to the
filament editor for explicit cooling edits and saving.
Revalidation clears stale messages. Tests cover dimensional consistency, thermal
and geometric scaling, disconnected contacts, small parts, unknown materials and
warning/note behavior. They do not establish real-world failure probabilities.

### Shorten buried solid infill runs

This optional Auto setting compares both crossing directions of ordinary
45° rectilinear or monotonic internal solid fill against a 0°/90° pair in
model coordinates. It scores the length-weighted mean of squared free line
shortening and requires a reduction in the longest run too. It rejects
extra starts or passes on the busier layer, any uncovered interior or a
volume difference above 1% on either parity. For characterized amorphous
materials, the original long run must have at least a quarter bead of
estimated free shortening. For semicrystalline, filled or unknown grades
the threshold is geometric (48 line widths), without guessing a thermal
expansion coefficient. First layers, skins, bridges,
sparse infill, explicitly oriented regions, modifiers and non-planar
perimeters are excluded. The feature is off by default: reducing free
line shortening is not equivalent to reducing the peak bed reaction, and
raster orientation affects mechanical properties.

## Long-layer cooling and deck transitions

These process controls are independent of Auto and default to no change.

* **ABS and ASA long-layer fan limit** caps ordinary part cooling and configured
  auxiliary cooling for the active ABS or ASA filament. The cap takes full
  effect at the filament's long-layer threshold and fades out toward the
  slowdown threshold. Explicit feature requests, including bridge and support
  interface cooling, retain priority. The control does not adjust the chamber
  exhaust, dock fans or the printer's temperature targets.
* When the cap is below 100%, **ABS and ASA feature fan lead time** can shorten
  the part fan's look-ahead on fully long layers. Starting the fan several
  seconds ahead of an overhang can cool a preceding wall even when its normal
  fan target is zero. The limit never increases look-ahead or truncates a
  kick-start. Use the fan's measured spin-up time: too short a lead can leave
  the first bridge strands undercooled. A value of −1 retains normal timing.
  See [Prusa's guidance on cooling and warping](https://help.prusa3d.com/article/warping_2011).
* **Taper infill overlap below decks** reduces the coupling of a buried
  solid island to the walls where a broad deck narrows into walls. On the
  three solid courses approaching the deck it trims at most one sixth, one
  third and one half of positive infill overlap respectively. It preserves
  the no-overlap core, skips islands it would split, and never projects
  through sparse infill, bridges or air. It does not cut the outside wall,
  bottom shell or visible deck. This is a treatment for one contributor to
  [the Benchy hull line](https://help.prusa3d.com/article/the-benchy-hull-line_124745),
  not a prediction of surface finish. Reduced overlap may weaken a joint.

## Strength-preserving deck transitions

**Process → Quality → Localized shrinkage mitigation → Localized shrinkage
strategy → Strength-preserving** is opt-in for any filament, independently
of Auto and the availability of reference material data. It targets the long interval
between exterior wall passes at a deck without cutting the wall-to-fill
joint. It suppresses the overlap taper, cosmetic and buried relief, even
when those settings remain in the project. It is a toolpath constraint,
not a prediction of mechanical strength. Verify bridge sag, interlayer
bonding and dimensional accuracy on the intended material and printer.

* **Adapt solid infill direction below decks** compares pairs of crossing
  rectilinear or monotonic rasters on up to three buried courses below an
  exposed deck. It considers the longest runs, the component pulling
  perpendicular to continuing walls, and RMS free shortening. Changing
  direction requires continuous support, a score improvement of at least
  5%, covered interiors and a volume difference no greater than 1% on both
  parities. Custom directions, templates and non-planar schedules are
  excluded. Disable for parts with a specified structural orientation.
* **Stagger solid infill below decks** schedules existing turns in six
  bands, preserving entry, exit, the directed segments and all extrusion
  amounts. This distributes deposition without slots or a wall clearance.
  The order must lower the time- and distance-weighted interaction between
  bands by at least 20% without a higher estimated peak at band centers or
  halfway between them. This score compares deposition patterns, not
  stress or temperature. Direct extra travel is limited to 10% of run
  length and five new starts per island. On tapered edges, at least 90%
  of the island must have solid bearing, and all new stops and starts must
  lie inside that bearing by at least a quarter bead.
* **Short internal bridge span** checks the actual paths printed immediately
  below each internal bridge. A continuous raster may contain both long and
  short gaps. Only runs bounded by supported vertices can accelerate;
  curved bearings follow the emitted arcs, not their chords. Speed tapers
  from the selected limit (default 135%) at three quarters of the span to
  normal at the span (default 8 mm). The solid-infill and volumetric limits
  still apply. External bridges and extrusion per unit length are unchanged.
  A span of zero disables both bridge adjustments.
* **Balance wall cooling intervals** matches exterior paths by location,
  object, copy, region and filament between consecutive layers. It estimates
  the retained thermal load from the nozzle-to-air temperature difference,
  volume per unit wall length and elapsed time. The filament's slowdown
  time sets a comparison scale, not a measured cooling constant. Without
  usable thermal inputs it compares nominal travel and extrusion time. A supported,
  independent fill group can print before the intact wall stack when doing
  so reduces the longer wait. Bridges keep their anchors. Uncertain timing,
  tool changes and dependent path orders retain the ordinary sequence.
* **Gradually support solid decks** follows the roof through its solid
  courses. It adds lines between existing sparse paths on up to three
  printed courses, with material budgets of 4%, 8% and 12% of a solid
  layer approaching the deck. These are ceilings, not density targets.
  Both ends need support on existing same-filament infill or a solid floor,
  and each line must support a path on the next printed course. Unavailable
  space, purge routing or missing support can leave the original pattern
  unchanged. Optional extra walls ramp up toward the transition without
  removing configured walls.
* **Adapt deck and internal bridge cooling** works on long layers, after
  startup. On sustained wall and solid paths near a deck it trims the
  ordinary always-on part fan by up to one fifth, bounded by the difference
  between the profile minimum and maximum. A fixed ordinary fan is unchanged
  except for ABS and ASA, where this setting can turn the baseline off.
  The printer's nonzero fan floor still applies.
  For internal bridges inheriting overhang cooling it retains the normal
  baseline and at least half the boost on supported runs. The longest gap
  must be at most three quarters of the span limit. A run must last at least
  one second plus fan lead and kick-start at the fastest permitted speed.
  This also works when the speed limit is 100%. Long spans, explicit
  internal bridge requests, short-layer cooling, startup ramps and other
  feature cooling take priority. Bed and chamber commands are unchanged.

### Checking the deck transition on a printer

The [open tray](../../tests/data/hull_line_tray.obj) is 64 × 28 × 10 mm
with a 4 mm floor and 2.4 mm walls. Its outside walls are straight, so
there is no modeled step at the floor. Slice it flat, long side along X,
with a 0.4 mm nozzle, 0.2 mm layers, three walls, five top and three
bottom layers, 18% sparse infill and ordinary rectilinear or monotonic
internal solid infill at the default 45°. Keep the usual filament settings.
In Preview, step through the buried fill at Z 3.6 and 3.8 mm to see whether
the order changes. A short or poorly supported island may remain unchanged.

Compare **Disabled** and **Strength-preserving** in separate prints at the
same bed position. Printing both together changes the time between wall
passes. Keep seam position, airflow and chamber conditions alike. After
cooldown, compare the ridge on each long wall near Z 4 mm with the wall
above and below, away from corners and the seam. Repeat with just the
staggering option switched off to isolate its effect. Neither a lower
whole-part bed load nor a lower scheduling score proves a smoother wall.

## Cosmetic top relief

`cosmetic_top_relief` is an independent, experimental, opt-in process/region
setting in Localized shrinkage mitigation. It is never enabled by the thermal
screening model. Its 0.2 mm gap and 10 mm section defaults describe toolpath
geometry, not calibrated mechanical performance. It does not alter chamber,
bed, nozzle or fan targets.

After infill grouping, exposed top infill is inset and divided by X/Y grooves.
Walls, buried solid infill and bottom surfaces are not cut. Treatment requires
at least two configured top shell layers and actual non-bridge solid fill or
wall coverage of the same region immediately underneath. Small surfaces and unsupported skins
are left unchanged. Region identity is part of top-fill grouping when enabled,
so a neighboring region cannot inherit the option. Classified lower-layer fill
and completed perimeters are read without touching concurrently generated infill.
Ironing is skipped for opted-in regions so it cannot reconnect grooves.

The sections remain vertically bonded to the structural layer below: this is
not a detached skin and does not eliminate stress transfer. Visible grooves,
surface-strength and sealing tradeoffs require user validation. Preserving the
underlying toolpaths does not establish identical part strength or demonstrate
that a particular lid will stop warping. The disabled default preserves existing
projects and toolpaths; changing these options invalidates infill and downstream
operations without regenerating walls.

## Buried zigzag relief

`buried_top_relief` is a separate opt-in mode using the same gap and section-size
controls. It overrides cosmetic top relief when both are enabled. Only internal
solid infill connected through solid layers to an exposed top within the selected
depth is cut. At least four configured top shell layers are required. Bridges,
bottom surfaces, sparse infill and perimeters are unchanged. A protective rim is
retained around walls and holes. Small areas that cannot fit sections are skipped.

The channels form an object-aligned zigzag grid, with adjustable tooth depth and
pitch. The grid stays aligned across buried layers. Channel geometry accounts for
extrusion width, and is also removed from gap-fill coverage. The exposed top and
the two solid layers immediately beneath it remain uncut; ironing remains
available. This continuous three-layer cap limits surface imprinting from the
slots below. Relief does not add solid layers or cut thin roofs that cannot
accommodate the cap. Near stepped roofs, the protected nearer top takes priority
over a higher eligible top.

The default 0.8 mm relief depth, 1 mm tooth depth, 4 mm tooth pitch and 1 mm rim
are geometric test values, not calibrated shrinkage compensation. Zigzags do not
establish preserved strength, and the continuous rim and cap still transfer
stress. The cap may show depressions over channels. Neither relief mode is
automatically enabled by risk screening; print validation is required.
