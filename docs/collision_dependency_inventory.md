# Collision Dependency Inventory (Issue #38)

## Version correction: current upstream SAM differs

Verified on 2026-12-02 after comparing with the user's upstream GitHub view:
this inventory describes the **older local SAM/standalone LCM baseline**,
not the current `faho-clouds/SAM6.10.10.LCM` `master`. The local SAM checkout
was at `8aaed127cea12b59dece8333e7b15befb108942e`; its last commit touching
`micro_coll.f90` was `d49527d9fc266904ef451026adb9c99d476f8f05`.

The upstream `master` file fetched for comparison has Git blob SHA
`35bda54bb2a46c071e556c0cf296a5301f4b88d8` and 3808 lines, versus 3162 in
the reviewed local file. Upstream `micro_collision` ends at **line 193**,
and `E_H80` starts at **line 195**. The baseline routine boundaries are
184 and 186 respectively; the line references below remain baseline-only.
The upstream file's latest modifying commit is
[`d19664a` (2026-09-28)](https://github.com/faho-clouds/SAM6.10.10.LCM/blob/d19664a04378bd35552f529326369fc45b297495/SRC/MICRO_LAGRANGE/micro_coll.f90),
which provides a stable source link for this comparison.

This is also a behavior/dependency difference. The current upstream file
contains `check_d2`/`nfrag_liq` and `update_d2`, mode-2 shattering selection,
`iFF` cold-fraction state, `flag_escapein` handling, rime-splintering code,
and changes to existing updates/diagnostics. The helper count and the
conclusion that all required non-chemistry particle fields already exist
apply only to the baseline reviewed here. They are **not established for
the current upstream version**; in particular, `iFF` has no member in the
reviewed `lcm_particle_t`.

The user has agreed to use upstream commit
`d19664a04378bd35552f529326369fc45b297495` as the pinned reference for the
line-by-line port, starting with lines 1-193. Reconcile additional dependencies
as their source blocks are reached, and ask before making new design or
numerical/physics decisions. Do not mix the two versions' line numbers or
infer current upstream physics from this baseline inventory. No legacy source
file or local SAM checkout was replaced by this comparison. See
[the port progress note](collision_port_progress.md) for subsequent code work.

## Scope and reference

Inventory of SAM-LCM `micro_collision(i,j,k)` and the routines it reaches,
before porting collision/collection to standalone LCM. This is a source review,
not an implementation or a scientific validation. Proposed mappings below do
not change the reference algorithms or settle the open decisions.

Reviewed on 2026-12-02 against standalone LCM commit
`fb88996257b9efd1facb16327517162533c652a0`, the fetched tip of
`feat/field-variable-metadata` (PR #92), which includes PR #91. Work branch:
`feat/issue-38-collision`. Preserve this base when later moving only the #38
commits onto `main`, including after squash merges of the parent PRs.

The reference is `SRC/MICRO_LAGRANGE/micro_coll.f90` in the local
`SAM6.10.10.LCM` checkout. It is byte-for-byte identical to standalone
[`src/micro_coll.f90`](../src/micro_coll.f90) at the reviewed commit. SHA-256:
`e9aabc27c31b551364f4754fef9f8a2cb84fec6c90f50ef4f7c2ffd7920fad0d`.
Consequently, all `micro_coll.f90` line numbers below refer to both copies.
The helper review also covers `micro_ds.f90`, the radius functions in
`micro_vars.f90`, `t_frz` and `ERFI` in `micro_init_particles.f90`, and SAM's
`SRC/sat.f90`. Companion files are identified separately where needed.

## Findings that determine the port

- Every particle property used by the non-`SAMCHEM` collision paths already
  has a named counterpart in `lcm_particle_t`. No additional particle member
  is established as necessary by this inventory.
- The SAM storage dependencies are not confined to pair selection. Liquid
  breakup, both ice-breakup schemes, and shattering search the entire cell
  for fragment recipients and may modify a third computational particle.
- Existing standalone configuration already contains the collision switches
  and scheme selectors. Collision diagnostics and mutable cell thermodynamics
  do not yet have equivalent collision-facing interfaces.
- `diss_LCM` and `tke_LCM` occur in imports and commented alternatives, but
  are not read by the active collision path. The current liquid kernel is
  gravitational Hall-efficiency collection. Adding turbulence inputs would
  enable different physics and is not required for this port.
- The normal standalone build does not compile `micro_coll.f90` or
  `micro_ds.f90`. Both are in `LCM_SAM_SOURCES`, enabled only through
  `LCM_BUILD_ALL_SAM_SOURCES`; the future port belongs in the standalone core.
- The existing standalone advance calls liquid diffusional growth only.
  Ice condensation/phase changes are explicitly unported and rejected there.
  Porting ice collision routines alone will not make the complete advance
  support ice.

## Entry point and process order

SAM `microphysics.f90:1708-1723` calls collision after condensation and before
`micro_uvw_prep`, subject to `switch_collection` and
`nstep >= start_collection`. Empty cells are skipped by the caller.

Standalone [`lcm_advance.f90`](../src/lcm_advance.f90) already performs particle
movement, boundaries, migration/exchange, sources, SGS mixing, and then
`apply_lcm_microphysics(time_step)`. That last routine currently calls only
`lcm_apply_diffusional_growth(time_step, current_lcm_step)`.

The proposed insertion is collision after diffusional growth, using the same
`current_lcm_step` for `start_collection`. Use the explicit `time_step` for
all three pair-probability calculations, not a copied `dtn_LCM` global.
This proposal does not add a collision call yet.

## Direct `micro_vars` dependencies of `micro_collision`

Read/write here describes the entry routine itself; its callees are covered
in the next sections. Particle mutation occurs in the update callees.

| Imported dependency | Access in the entry routine | Purpose and standalone mapping |
| --- | --- | --- |
| `n_start`, `n_end` | Read | Define a cell's flat-array slice, count, extrema and loops. Replace with `cell_particles(i,j,k)%count` and indices `1:count`. Never iterate to `capacity`. |
| `particle`, `iM`, `iA` | Read | Skip a cell if maximum water mass per represented droplet is below the water-equivalent 5 micrometre threshold; find the smallest mass/weight for odd sampling. Map to `%mass_water` and `%weight`. |
| `rho_liq` | Read | Convert the 5 micrometre threshold to per-droplet mass. Already in `lcm_parameters`. |
| `iTYPE` | Read | Select liquid/liquid, ice/ice, or mixed pairs by phase sign. Map to `%particle_type`; preserve the magnitude that encodes IN membership. |
| `switch_linear_sampling_collection` | Read | Select sampled disjoint pairs versus all unordered pairs. Already in `config_state`. |
| `switch_breakup`, `switch_icebreak` | Read | Gate the corresponding update after pair-event determination. Already in `config_state`; liquid breakup also affects event selection downstream. |
| `icebreak_param` | Read | Dispatch `Phillips` or `Sullivan`; other values abort if that update is reached. Already in `config_state`. |
| `dV`, `diss_LCM`, `lcmp`, `dtn_LCM`, `aut_prof`, `acc_prof`, `tke_LCM`, `r_separate_micro`, `iN`, `iWsedi`, `tabs_LCM`, `ds_param` | Unused imports here | Some are used downstream, as distinguished below. Do not retain imports merely because the SAM entry lists them. |

Other direct imports are `pi` (read; map to `lcm_parameters`) and
`micro_task_abort` (called for invalid ice-breakup selection; use a standalone
error contract). `randomu`, `rank`, `irmf`, and `irim` are imported but unused
in this entry. `t_startf`/`t_stopf` are external timing calls; standalone
`lcm_timer_tic`/`lcm_timer_toc` already provide callbacks with no-op defaults.

## Dependencies reached through collision helpers

R = read, RW = read and modified. Particle members are expanded below.

| Dependency | Access and consumers | Standalone equivalent or missing decision |
| --- | --- | --- |
| `particle` and member indices | RW across updates; read by pair determination, permutation, and radius calculation | Use a cell's typed particles. Pass the whole cell where fragment-recipient searches are needed. |
| `n_start`, `n_end` | R in permutation, `update_breakup`, both `update_icebreak_*`, `update_shattering` | Cell-local index bounds. No global sort or flat particle-array dependency. |
| `dV(k)` | R in `determine_collision`, `determine_icecoll`, `determine_riming`, and freezing feedback | Existing `grid_state%dV(k)`; represents volume, not density-normalized mass. |
| `dtn_LCM` | R in the three `determine_*` probability calculations | Pass `time_step` explicitly through the call chain. Several update routines import it without using it. |
| `rho_liq` | R in mass/radius conversions, breakup energetics, shattering, riming | Existing `rho_liq` symbol in `lcm_parameters`. |
| `rho_ice` | R in ice projected area, shape/density updates, fragment mass and riming | SAM constant is `916.7 kg m-3` (`micro_vars.f90:121`). No shared standalone symbol currently exports it; add a common constant if these branches are ported. |
| `sigma` | R in `determine_collision` coalescence efficiency | Existing `surface_tension_water = 0.0728 J m-2`. `coll_energy` also uses a local `0.0728`; `ecoal_seifert` has a distinct formula/unit convention that must not be blindly replaced. |
| `lcmp` | R as a conversion kind in updates | Named particle reals already use `real64`; review local default-real intermediates and integer conversions separately. |
| `get_r_particle` | R/function in `determine_collision` | Existing `lcm_particle_radius(particle, aerosol_density)` preserves the conditional aerosol-volume approximation. Its transitive inputs are `%mass_aero`, `%aerosol_portions`, `%weight`, `rho_aero`, and the active aerosol modes. |
| `rho_aero`, `n_aerosol_modes` | R indirectly through `get_r_particle -> get_V_aero` | Aerosol density is configured in `config_state%rho_aero`. The standalone radius helper accepts the density array and skips nonpositive densities; verify the configured modes when comparing reference cases. |
| `t_frz` | Stochastic function in coalescence, breakup, aggregation, riming | Existing public `ice_freezing_temperature(type, surface_area_per_droplet, seed_id)` in `lcm_particle_state`. Preserve when it is called and the reference `max(old,new)` rule, including calls during liquid collisions involving IN. |
| `r_separate_micro` | R in `update_coalescence` | Existing `config_state%r_separate_micro`; distinguishes autoconversion/accretion diagnostics, not the 5 micrometre entry cutoff. |
| `switch_linear_sampling_collection` | R in each `determine_*` | Existing config member; controls probability rescaling as well as pair enumeration. |
| `switch_breakup`, `breakup_conserve_mode` | R in liquid event determination and fragment redistribution | Existing config members. Preserve both redistribution modes and the possible third-particle update in mode 1. |
| `switch_icebreak`, `icebreak_param` | R in ice event determination/dispatch | Existing config members; separate event classification from update implementation. |
| `switch_ds`, `ds_param` | R in `determine_riming` | Existing config members. Shattering choices are `Phillips`, `Lachapelle`, `Lauber`, active in the reference temperature window `248.16 <= T <= 270.16 K`. |
| `tabs_LCM(i,j,k)` | R in ice breakup, shattering selection and riming; RW in `update_riming` and `update_shattering` | `cell_tabs_lcm` provides a derived input temperature, but is not mutable process state. Define LCM-owned working temperature/freezing feedback before porting these writes. |
| `pres_LCM(k)` | R in surface temperature and supersaturation feedback | Existing `host_fields%pressure%values(1,1,k)` is Pa on #92. SAM pressure/saturation conventions require explicit conversion or equivalent standalone helpers. |
| `rho_air(k)` | R in riming Reynolds/Stokes terms and freezing heat conversion | Existing `host_fields%density%values(1,1,k)`; decide density used for mixing-ratio normalization consistently with the existing optional dry-air-density contract. |
| `aut_prof`, `acc_prof`, `coal_prof`, `brk_prof`, `agg_prof`, `icebrk_prof`, `rim_prof`, `frz_prof`, `ds_prof` | RW diagnostic accumulation in the respective update routines | No collision equivalents in `lcm_microphysics_state`; define LCM-owned accumulators/reset/readout. Preserve raw mass versus number semantics; table below. |
| `diss_LCM`, `tke_LCM`, `iX`, `iY`, `iZ` | Unused in active collision code | Turbulence kernel alternatives are commented out; particle positions are not read by these collision routines. Do not require new atmospheric or motion inputs for them. |
| `naqspc`, `iaqspc` under `SAMCHEM` | Chemical species array size/indices; aqueous payloads are RW in liquid breakup/coalescence | No named chemistry payload/configuration exists in the standalone particle type. Keep this explicit as unsupported scope requiring a separate contract; do not claim chemistry preservation. |

`micro_vars` indices for ice/aerosol/IN state (`iAXS`, `iCXS`, `iDNS`,
`iMrime`, `iTFZ`, `iNmono`, `in_startind`, `iAero_portions`) are all used;
their exact named replacements are listed next. `iN` is aerosol mass, not
number weighting; `iA` is the integer weighting factor.

## Required particle members

SAM water mass, aerosol mass, rime mass and IN surface areas are stored as
totals for the represented population; dividing by `weight` obtains a
per-droplet/per-crystal quantity. Axes, effective density, freezing
temperature and aerosol composition fractions are intensive properties.
Do not multiply the stored total masses by `weight` again in diagnostics.

| SAM member | Named member already present | Access in the active non-chemistry collision chain |
| --- | --- | --- |
| `ivar(iA)` | `weight` (`integer(int64)`) | RW: pairing/probability and population redistribution. |
| `var(iM)` | `mass_water` | RW: total liquid/ice water mass. |
| `var(iN)` | `mass_aero` | RW: aerosol redistribution and physical-radius input. |
| `ivar(iTYPE)` | `particle_type` | RW: phase and IN membership; signs `+` liquid, `-` ice; magnitudes 1/2 without/with IN. |
| `var(iWsedi)` | `w_sedi` | R: relative settling speeds, kinetic energy, riming terms. Collision routines do not recompute it. |
| `var(iAXS)`, `var(iCXS)` | `axis_a`, `axis_c` | RW: per-crystal dimensions and fragment-recipient shape updates. |
| `var(iDNS)` | `density` | RW: particle effective density, distinct from atmospheric air density. |
| `var(iMrime)` | `rimed_mass` | RW: rime fraction and ice mass partition. |
| `var(iTFZ)` | `freezing_temperature` | RW: preserve/update freezing thresholds during IN transfer. |
| `var(in_startind+1:in_startind+4)` | `in_surface_area(4)` | RW: total represented IN surface areas, in the existing soot/dust/Snomax/pollen order. |
| `var(iAero_portions)` | `aerosol_portions(4)` | RW: aerosol composition fractions. |
| `ivar(iNmono)` | `n_monomer` (`integer(int64)`) | RW in aggregation and riming; keep distinct from weighting. |

`id`, positions, resolved/SGS velocities, `temperature`, `qv`, `eta`,
`cloudy_age`, tracking and ownership metadata are not directly mutated by
these collision routines. In particular, the reference freezing feedback
updates **cell thermodynamic arrays**, not particle `iT`/`iq`; choosing to
apply it to standalone particle thermodynamics would require an explicit
LEM/non-LEM design decision.

No non-chemistry particle field needs to be added merely to replace an
index in this inventory. If that conclusion changes during implementation,
also review MPI particle messages/datatype and initialization defaults.

## Helper routine inventory

The file contains 27 routine definitions: the entry point, 22 other routines
reachable in active branches, and four routines used only by the inactive
turbulent-kernel alternative. External helpers are listed separately.

| Routine(s) and reference lines | Role and dependencies |
| --- | --- |
| `micro_collision`, 1-184 | Cell cutoff, sampling/all-pairs enumeration, phase dispatch; calls the update routines below. |
| `permutation`, 621-667 | Cell index shuffling and odd-count treatment; reads mass/weight and draws random values. Imported `micro_field`, `iN`, `iWsedi` are unused. |
| `determine_collision`, 669-823 | Liquid event counts; calls `get_r_particle`, `E_H80`, `ecoal_seifert`, `coll_energy`; reads volume, timestep, weights, settling speeds, surface tension and sampling/breakup config. |
| `E_H80`, 186-313 | Hall collision-efficiency table/interpolation; arguments and internal tables only. |
| `coll_energy`, 2924-2955 | Collision/surface energies and Weber numbers; explicit diameters/speeds, `pi`, `rho_liq`, local surface tension. |
| `ecoal_seifert`, 2957-2971 | Coalescence efficiency; explicit diameters/speeds and its own converted-unit constants. |
| `update_coalescence`, 1122-1351 | Mass, weighting, composition and IN transfer; freezing-temperature draws and autoconversion/accretion/coalescence diagnostics. Optional `SAMCHEM` payload transfer. |
| `update_breakup`, 825-1120 | Liquid fragmentation/redistribution, possibly to another cell member; uses `coll_energy`, `breakup_fractions`, `breakup_mcfarquhar`, `t_frz`; optional chemistry. |
| `breakup_fractions`, 2974-3021 | Fragment-type fractions and counts from explicit physical inputs. |
| `breakup_mcfarquhar`, 3023-3150 | Stochastic fragment sizes, mass and multiplicity outputs; `randomu`, external `ERFI`, `rho_liq`, `pi`. Imported `particle` is unused. |
| `determine_icecoll`, 1353-1418 | Ice projected-area kernel; weight, axes, density, rime fraction, settling speed, volume/timestep, sampling and ice-breakup switch; stochastic event classification. |
| `update_aggregation`, 1805-2076 | Ice shape/density, water/aerosol/IN/rime/monomer transfer; `t_frz` and aggregation diagnostics. |
| `update_icebreak_phillips`, 1420-1688 | Temperature/kinetic-energy dependent fragments, random draws and `ERFI`, cell-wide recipient search, ice shape/mass/rime and fragment-number diagnostics. |
| `update_icebreak_sullivan`, 1690-1803 | Temperature-dependent fragmentation, cell-wide recipient search and composition transfer; no active random draw in this routine. |
| `determine_riming`, 2078-2227 | Mixed-pair kernel and event choice; `E_BG74`, `E_EM17_plates`, `E_EM17_columns`; calls one of the three `micro_ds` parameterizations before choosing riming or shattering. |
| `E_BG74`, 2810-2833 | Efficiency from dimensionless inputs and `pi`. |
| `E_EM17_plates`, 2835-2873; `E_EM17_columns`, 2875-2922 | Shape-specific efficiency functions of explicit dimensionless inputs. |
| `update_riming`, 2397-2685 | Mass/composition/shape updates; `T_surface`, `f_v_impact`, `rho_rime_HP85`, `t_frz`; freezing heat and supersaturation feedback, riming/freezing diagnostics. |
| `T_surface`, 2687-2715 | Surface temperature; explicit cell temperature, vapor, pressure and transport coefficients; `esati`, `lsub`, `rv`, `rgas`. |
| `f_v_impact`, 2717-2783 | Impact-velocity factor from Reynolds/Stokes inputs; no global dependency. |
| `rho_rime_HP85`, 2785-2808 | Rime density from surface temperature, impact speed and radius; no global dependency. |
| `update_shattering`, 2228-2395 | Cell-wide fragment-recipient searches, phase/shape/mass/weight updates; freezing heat and supersaturation feedback, shattering number diagnostics. Its `USE micro_ds` is unused; event parameterization already happened upstream. |
| `gck`, 315-434; `phi_w`, 436-448; `zhi`, 450-471; `E_turb`, 473-619 | Not reachable from the active entry. `gck` calls `phi_w`/`zhi`; the commented turbulent alternative would use `gck`, `E_turb`, dissipation and TKE. Inventory retained; no activation proposed. |

### Helpers outside `micro_coll.f90`

| Source/helper | Required behavior and standalone status |
| --- | --- |
| `micro_vars.f90:547`, `get_r_particle -> get_V_aero` | Conditional aerosol-volume addition when aerosol/water mass exceeds 0.1. Already represented by `lcm_particle_radius`; pass configured aerosol density explicitly. |
| `micro_init_particles.f90:1169`, `t_frz` | IN freezing threshold from surface area and one random draw. Already public as `ice_freezing_temperature(..., seed_id)`. |
| `micro_init_particles.f90:1254`, `ERFI` | Inverse-error-function approximation used in stochastic breakup sizes. Already public as `inverse_error_function_approx` in `lcm_particle_state`; no need to compile legacy initialization to obtain it. |
| `micro_ds.f90:4`, `ds_phillips` | Reads liquid water mass/weight and temperature; draws two uniform variates for stochastic rounding of total/large fragment numbers. Other imported microphysics arrays, indices, geometry and constants are unused by its executable body. |
| `micro_ds.f90:66`, `ds_lachapelle`; `:93`, `ds_lauber` | Liquid diameter and temperature to integer fragment count; no active random draw. Only mass, weight, `rho_liq`, `pi` and arguments are needed. These are legacy-only routines at this base, not standalone core helpers. |
| SAM `SRC/sat.f90`, `qsatw`, `esati` | Required by freezing feedback/surface temperature. SAM uses mb/hPa saturation and pressure conventions. Standalone `qsatw_liquid` and compatibility-stub `esati` use Pa and different approximations; establish the intended numerical/unit equivalence before reuse. No standalone scientific ice-saturation helper is established here. |
| `micro_random:randomu`, `grid:rank` | Replace direct SAM rank coupling with the existing `lcm_random` API and explicit seed selection (`particle_random_seed_id` exists). The generator uses saved state; a positive seed identifier does not provide an independently stored stream for each caller. Preserve/record draw order; repeatable tests need an explicit reset/seed strategy. |
| `params` physical/transport values | `pi`, `muelq`, `ggr`, `fac_fus`, `lsub`, `rv` have named counterparts in `lcm_parameters`. `rgas` has no shared standalone symbol. `therco`/`diffelq` and `variable_*` map conceptually to configured conductivity/diffusivity formulas; existing growth coefficient calculation is private to `lcm_diffusional_growth`. Reuse/extraction and unit equivalence need a decision. |
| SAM timers and `micro_task_abort` | Instrumentation/error handling only. Use existing standalone timer callbacks and a consistent standalone validation/error policy. No SAM grid/module import is necessary. |

## Diagnostics and thermodynamic writes

`micro_field` mixes diagnostic counters with mutable thermodynamic state.
Replacing the entire array with a diagnostic accumulator would lose physics.

| SAM output | Access / raw quantity accumulated by collision | Standalone status |
| --- | --- | --- |
| `aut_prof`, `acc_prof` | RW: converted/accreted water mass in kg, summed over local horizontal cells at each level | Missing collision diagnostic accumulators. Preserve the threshold tests and weighting in `update_coalescence`. |
| `coal_prof` and `micro_field(:,:,:,icoal)` | RW: processed coalescence water mass | Missing. Cell and level totals must not be double-counted. |
| `brk_prof` and `micro_field(:,:,:,ibreak)` | RW: processed liquid-breakup water mass | Missing. |
| `agg_prof` and `micro_field(:,:,:,iagg)` | RW: processed aggregation water mass, with reference monomer-category conditions | Missing; do not replace with an unqualified event counter. |
| `icebrk_prof` and `micro_field(:,:,:,iicebreak)` | RW: `collnum * Nfrag` represented ice-fragment number | Missing; number, not water mass. |
| `rim_prof`, `frz_prof`, `micro_field(:,:,:,irim)` | RW: frozen water mass `dqf` in `update_riming` | Missing; `frz_prof` also has contributors outside collision. |
| `ds_prof`, `micro_field(:,:,:,ids)` | RW: `(nfrag_tot + 1) * collnum` in `update_shattering` | Missing; retain reference inclusion of the remnant, not just emitted fragments. |
| `tabs_LCM`, `micro_field(:,:,:,ilastT)` | RW working temperature; write last-temperature state after freezing | No equivalent mutable cell process interface. `transported_temperature` is host-supplied advected history and is not automatically interchangeable. |
| `micro_field(:,:,:,imv)` | R: vapor input for surface temperature and supersaturation | `host_fields%qv%values` is an available input; define working-state ownership and feedback consistency. Collision does not directly consume vapor in these updates. |
| `micro_field(:,:,:,iss)`, `micro_field(:,:,:,isLES)` | W: absolute and relative supersaturation recomputed using the heated temperature | No equivalent collision cell-state fields/API. Derive or store consistently for subsequent pair processing and future feedback. |

SAM resets level process profiles in `micro_proc` before its per-cell work,
and later normalizes cell mass/number increments by
`dV(k) * rho_air(k) * dtn_LCM` in `micro_diagnose` (around lines 2500-2521).
LCM should define raw increments and reset/readout independently from future
host/output conversion, as its condensation diagnostic code already does.
The new collision reset must not erase condensation increments.

The entry imports `irmf` but never writes it. SAM diagnoses rime mass
fraction later from particle state; it is not an extra direct collision
accumulator. Shattering updates `ids` and heat/supersaturation, whereas the
explicit `frz_prof` addition in this file occurs in `update_riming`; do not
invent additional reference diagnostic writes during a mechanical port.

## Behavior and open decisions before implementation

| Topic | Observed reference behavior / decision needed |
| --- | --- |
| Small/empty cells | Caller skips empty cells. Preserve that caller responsibility; no additional `count < 2` early-return block is added to the collision driver. Retain the mass-based 5 micrometre cutoff and review singleton behavior when porting permutation. |
| Odd sampling | The reference excludes the minimum mass/weight using equality and replacement with the last index. Equal minima can yield duplicate indices; define a single excluded particle and characterize ties before altering this behavior. |
| Shuffle | The reference draws `m = 1 + floor((n_ptcl-1)*u)` for every loop index `i=2:n_ptcl`; it is not the usual Fisher-Yates range. A different shuffle changes pair statistics and draw order and requires an explicit decision. |
| All-or-nothing vs linear sampling | All unordered pairs are visited in the former; the latter also multiplies probability by `N*(N-1)/(2*floor(N/2))`. Liquid events can count multiple collisions, with a weight-derived limiter. Ice aggregation and mixed-phase event logic differ; do not unify them into the liquid rule. |
| Cell-wide writes | Fragment searches may select an already paired particle or a third cell member. A two-particle-only update API cannot preserve every branch. Keep stable local indices while processing the selected pairs. |
| Freezing feedback | Define working temperature/vapor/supersaturation, last-state meaning, heat increments and density normalization for LEM/non-LEM. Host inputs alone and existing transported history are not the complete contract. |
| Existing ice blockers | `lcm_apply_diffusional_growth` rejects `switch_ice`; cell growth rejects ice particles too. `lcm_advance` separately rejects LEM+ice. Standalone collision unit tests can exercise ported ice helpers, but full ice advancement requires coordinated work on those existing limitations. |
| Settling speed | Collision reads stored `w_sedi`. Preserve the source of terminal speeds and determine when they are refreshed after mass/shape changes; issue #38 does not implement a new sedimentation-velocity solver. |
| Chemistry | Decide explicit unsupported-feature handling before claiming a complete SAM port. The current particle schema cannot carry the optional `SAMCHEM` aqueous-species transfers. |
| Precision and RNG | Existing members use real64/int64 while legacy helpers often use default real/integer. Specify tolerance-based conservation/reference checks and explicit random inputs or reproducible seeding; do not promise bitwise equality after kind/interface changes. |

There are additional concrete reference-code concerns to characterize rather
than silently repair as part of storage replacement:

- `update_icebreak_sullivan:1731-1744`: `frag_ind` is only assigned for two
  rime-fraction cases, yet used afterwards; `Nfrag` can be zero at/below
  `Tmin=252` before `1/Nfrag` is evaluated. Both need defined behavior for
  a standalone implementation. The unused `xm` assignment at line 1716 also
  divides the second mass by the first particle's weight.
- `update_icebreak_phillips:1433` initializes `counter=0` in its declaration,
  which gives it implicit saved state. It is incremented in the fragment
  mass-reduction loop (around line 1620), with no per-call reset. Determine
  whether persistence across collision calls is intended before changing it
  to an ordinary local counter.
- `T_surface:2698-2704` uses an external `esati` and an explicit factor 100
  in its transport coefficient. The standalone stub returns Pa whereas
  SAM's `sat.f90` returns hPa. Specify units at the helper boundary instead
  of copying the expression into a Pa-based helper unchanged.
- `breakup_mcfarquhar:3100` uses a fresh draw for the sheet branch after a
  failed filament test; its disk branch uses `Fs` in fragment counts (lines
  3131/3136) despite a separate `Fd` argument. These are reference behavior
  observations, not approved physics corrections.

These observations do not make the inventory incomplete. They separate
known source behavior from changes needing a numerical/scientific decision.

## Proposed first tests (not implemented)

1. Two liquid particles with unequal weights, breakup disabled, and controlled
   random decisions: check total water/aerosol/IN area conservation, positive
   weights, expected transfer and raw diagnostics for both pair-selection
   modes. Preserve particle IDs and unrelated motion state.
2. Equal weights, multiple liquid collision counts, and threshold crossings:
   check population splitting, multiplicity limiting and autoconversion versus
   accretion classification against explicit expected reference outcomes.
3. Empty, one-particle, subthreshold and equal-speed cells: check no invalid
   reductions/divisions and no event or particle changes. Separately test
   collection disabled and before `start_collection` at the advance boundary.
4. Three/four-particle sampling cases, including tied minima: check the agreed
   omission/shuffle behavior and index stability. For breakup, include a
   third fragment recipient, no-recipient fallback and both conservation modes.
5. After resolving the ice-state/helper decisions: direct single-cell tests
   for aggregation, both ice-breakup schemes, riming and all shattering choices;
   check mass/number semantics and freezing energy feedback. These do not
   substitute for a later ice-capable integrated timestep test.

## Port workflow and change scope

Follow the pinned upstream source in order, preserving SAM names, comments,
statement order and expressions wherever standalone storage and explicit
timestep input permit. Put actual helper implementations after the driver
inside the module. Address diagnostics, random sampling and freezing-feedback
decisions when their source blocks are reached, before changing their behavior.
See [the port progress note](collision_port_progress.md) for the current
driver translation, remaining helpers and validation limits.

Build integration and insertion into `lcm_advance.f90` follow when the helper
dependencies can be resolved and tested. Keep the complete ice, breakup and
shattering requirements visible; the issue is not complete with a driver-only
or liquid-only implementation. In particular, the baseline particle-field
mapping above does not cover the newer upstream cold-fraction field.

DALES remains a host adapter; collision internals belong in standalone LCM.
The reviewed local DALES adapter still uses the older `lcm_attach_fields`
interface, so it is context rather than a validated integration target for
PR #92's field API.
