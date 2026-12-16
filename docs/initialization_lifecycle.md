# Standalone LCM Initialization Lifecycle

This note tracks how the old SAM-LCM `micro_set` responsibilities map onto
the standalone LCM host-facing lifecycle.

The simplest host call order is:

```fortran
call lcm_set_config(...)
call lcm_set_grid(...)
call lcm_set_field(fields%static_energy_host, static_energy)
! Supply each remaining input through its own lcm_set_field call.
call lcm_set_thermodynamic_history(previous_temperature, previous_pressure, previous_qv)
call lcm_initialize()
! Before every advance, copy the current host fields again.
call lcm_set_field(fields%static_energy_host, static_energy)
! Supply each remaining input through its own lcm_set_field call.
call lcm_set_thermodynamic_history(advected_temperature, advected_pressure, advected_qv)
call lcm_advance(dt)
call lcm_couple_to_host(updated_static_energy, updated_qv)
! The host adapter applies these returned values.
```

Hosts that have an early microphysics setup phase before atmospheric fields are
valid can split this into a prepare phase and a field-dependent initialization
phase:

```fortran
call lcm_set_config(...)
call lcm_set_grid(...)
call lcm_configure_runtime()

! later, after the host has computed/provided atmospheric fields
call lcm_set_field(fields%static_energy_host, static_energy)
! Supply each remaining input through its own lcm_set_field call.
call lcm_set_thermodynamic_history(previous_temperature, previous_pressure, previous_qv)
call lcm_initialize()
! Before every advance, copy the current host fields again.
call lcm_set_field(fields%static_energy_host, static_energy)
! Supply each remaining input through its own lcm_set_field call.
call lcm_set_thermodynamic_history(advected_temperature, advected_pressure, advected_qv)
call lcm_advance(dt)
call lcm_couple_to_host(updated_static_energy, updated_qv)
! The host adapter applies these returned values.
```

The `lcm_set_field(variable, values)` call copies one field at a time; LCM does not retain
host pointers. Host arrays need no `TARGET` attribute and may be temporary or
noncontiguous sections. Updating one field leaves all other fields unchanged.
Non-LEM growth requires `lcm_set_thermodynamic_history` before initialization and
each advance, with the transported previous temperature (K), pressure (Pa), and
vapor mixing ratio. There is no local-history fallback. Current temperature is
derived from dry static energy, so it is not a separate atmospheric input.
For LEM, supply `lcm_set_lem_environment` with the current SGS inputs.
These setters replace the former `lcm_attach_*` APIs; existing host adapters
must replace attachment at initialization and explicitly send updates each step.
Units, velocity staggering and physical local-domain shapes are unchanged.

The shared working fields `fields%tabs_LCM` and `fields%qv_LCM` are
`lcm_var_t` members of the owner in `lcm_fields`. Their `%values` components hold absolute temperature
(K) and vapor mixing ratio (kg vapor/kg dry air), respectively, with physical
dimensions `["x","y","z"]` and local shape `(nx,ny,nz)`. Initialization allocates
these components; coupling refreshes their values once before processes, which
then retain each other's changes. Their output names are `temperature` and
`qv`; names, descriptions, units and dimensions remain unchanged during coupling.
The owning `fields` object has `TARGET`, so output code can reference complete members,
including metadata, without copying their arrays. Read the updated values after
microphysics and before the next host refresh. Host input snapshots remain
separate; `lcm_couple_to_host` returns the updated thermodynamic state explicitly.

Within each advance, one cell loop applies SGS mixing when enabled, liquid
condensation/evaporation, and then collision/coalescence. Empty cells are
skipped. Collection requires `switch_collection` and the internal LCM step
to reach `start_collection`. Diagnostics are prepared once at the start of
the advance, before particle transport. The standalone whole-grid growth and SGS entry points
remain available for direct process callers.

Cell process diagnostics default to one-step totals. Enable averaging with
the SAM-named configuration fields:

```fortran
config%avg_micro_flag = .true.
config%nsave3D_mod = 10 ! Number of LCM timesteps in one diagnostic interval.
```

An interval starts with the first advance and contains the configured number
of LCM steps. Cell totals accumulate in their existing arrays; vertical
profiles still reset every step, as in SAM. After a successful `lcm_advance`,
`diagnostics_ready` is true at a complete interval. The completed totals stay
available until the next advance starts a new interval. Changing the averaging
flag or interval starts a fresh interval on the next step. An interval of one
step is equivalent to instantaneous diagnostics. The whole-grid growth-only
entry point also treats each call as one diagnostic timestep.

Accumulated diagnostics are `lcm_var_t` members of `fields`; `%values` holds
the arrays. `lcm_microphysics_state` manages their lifecycle and exports
`diagnostic_step_count` and `diagnostic_elapsed_time`, which report the number of steps and actual elapsed time in the current interval,
including when timesteps vary. Read completed totals after the physics call
and before the next advance. Unit conversion and file writing belong in the
future output code; this state module retains raw totals.

Before particle motion, `micro_terminal_velocity` calculates `w_sedi` when
`switch_sedimentation` is enabled and `start_sedimentation` has been reached.
It follows SAM's liquid Beard size regimes and active ice drag formula in
`micro_sedi.f90`, at the same pinned revision as the collision port. The old
commented `micro_sedimentation` procedure stays inactive: particle transport
already subtracts `w_sedi*time_step` from the vertical position. Collision and
growth routines use the stored speed from this calculation, following SAM's
process order.

The host must supply `fields%reference_temperature` before terminal
velocity is called. It is the host reference absolute-temperature profile
(SAM's `tabs0`, a horizontal-mean profile), in K with shape `(1,1,nz)`:

```fortran
call lcm_set_field(fields%reference_temperature, reshape(reference_temperature, [1,1,nz]))
```

This explicit input preserves the distinction from the evolving cell field
`tabs_LCM`. LCM does not infer a reference profile from a rank-local mean or
fall back to cell temperature. The host can refresh it through the same setter.
Pressure remains in Pa; the routine's reference pressure is converted from
SAM's 1013.25 hPa to 101325 Pa. When settling-speed calculation is disabled or
has not started, no reference-temperature input is required and stored speeds
are left unchanged, as in SAM.

Sedimentation diagnostics are `lcm_var_t` members of `fields`; their current
arrays are accessed through `%values`.
`liquid_sedimentation_flux`, `ice_sedimentation_flux`,
`cold_sedimentation_flux`, and `warm_sedimentation_flux` correspond to SAM's
`ipl`, `ipi`, `ipcold`, and `ipwarm` slots. They sum total particle water mass
times speed (with the cold-fraction split) and follow the configured diagnostic
interval. Their units, like the profile, are kg m s-1. These are sums of flux
samples, not time-integrated water masses.
`fields%sfx_prof%values(1,1,:)` is the rank-local profile and resets each step.
The surface fields `precsfc` and `prec_xy` use `(nx,ny,1)` storage with
physical dimensions `["x","y",""]`; they also reset each step and
retain SAM's bottom-layer expression `mass*speed/(dz*dV*rho_air)` in
kg kg-1 s-1. These
estimated bottom-layer rates differ from the actual particle-removal masses
recorded by `lcm_boundary_diagnostics`. No new output conversion or automatic
host precipitation feedback is added here.

Ice terminal speeds can be calculated directly, but ice growth/freezing in
`lcm_advance` remains unsupported and explicitly rejected. Host adapters
retrieve the accumulated temperature/vapor changes through `lcm_couple_to_host`
and apply them to their own model fields. The new reference-temperature input
uses the existing field setter; the feedback calls remain unchanged.

LCM owns its saturation calculations in `lcm_saturation`, shared by initialization,
condensation, collisions, LEM/SGS and supersaturation feedback. Hosts supply
atmospheric fields; no saturation callbacks or DALES module imports are required.
These functions follow `SRC/sat.f90` at SAM commit
`d19664a04378bd35552f529326369fc45b297495`, using its liquid/ice polynomials,
low-temperature branches, fitted temperature derivatives and mixing-ratio limiter.

Temperature is K and pressure is Pa at every standalone call site. The pressure
functions and their derivatives convert SAM's hPa outputs to Pa. Saturation
mixing ratios use SAM's `0.622*es/max(es,p-es)` relation, in kg vapor/kg dry air.
Their derivatives preserve SAM's fitted `0.622*dtesat/p` expression; they are not
finite differences of the mixing-ratio function. Above 273.15 K, the ice pressure
and its derivative call the same liquid functions, following SAM.

`T_surface` also uses Pa, so the former Pa-to-hPa conversion and factor 100
are removed together. Its vapor-pressure calculation retains SAM's `rgas/rv`
constant ratio. LCM's droplet-growth/evaporation solver owns phase changes;
DALES bulk saturation adjustment must be handled separately by the host coupling.
The previous exponential liquid approximation has been removed. This change
makes the saturation functions match the pinned SAM reference; it does not
establish full numerical equivalence of the entire diffusional-growth solver.

All atmospheric input arrays in LCM use rank-3 storage. Volume fields use
`(nx,ny,nz)`, with the extra face retained on each staggered velocity axis.
Vertical profiles (`pressure`, `density`) use `(1,1,nz)`: the third index is
height and the first two indices are singleton storage dimensions. LCM reads
these as `fields%pressure%values(1,1,k)` and `fields%density%values(1,1,k)`.
The public setter accepts only 3D arrays. The host explicitly reshapes any
1D profile before supplying it:

```fortran
! Host pressure has shape (nz).
call lcm_set_field(fields%pressure, reshape(pressure, [1,1,nz]))
```

A zero-sized storage dimension would contain no values; unused storage axes
use a singleton extent of one.
Output dimensions must describe the physical field, rather than its storage
rank: pressure and density remain vertical profiles, with only `z` (and `time`
when recorded over time). A writer should use `variable%values(1,1,:)` for that profile;
it must not interpret the singleton storage axes as horizontal coordinates.
The `lcm_var_t` structure stores `values`, `var_name`, `long_name`, `units`,
`dimensions`, `expected_shape` and `coupling_way`. `lcm_fields_t` groups inputs,
working fields, transported history and diagnostics in one `fields` instance.
For example:

```fortran
fields%static_energy_host%values
fields%static_energy_host%units
fields%pressure%values(1,1,:)
fields%pressure%dimensions ! ["", "", "z"] (padded character strings)
```

Descriptive metadata is initialized with the container; grid setup supplies the
expected sizes. `lcm_set_field` copies only the values.
Hosts import `fields` and `lcm_set_field` from `lcm_host_interface` and pass
members directly, for example `call lcm_set_field(fields%u, host_u)`.
There is no field-name lookup or case selection. The container is writable so
these members can be passed as destinations; hosts should use the setter to
preserve shape checks and keep metadata unchanged. Values are independently
allocated copies, not aliases of host memory.

`lcm_set_grid` configures each variable's `expected_shape` once,
including face staggering and `(1,1,nz)` profiles. It does not allocate values,
so optional inputs remain absent until supplied. `lcm_allocate_field` allocates
from this caller-configured shape. It
validates existing storage and preserves its data instead of resizing it.
An optional `initial_value` fills newly allocated values only; later allocation
requests never reset the variable.

`lcm_set_field` checks the supplied shape and uses the same allocation/storage
validation before copying values in place. It works with any `lcm_var_t` and
preserves metadata, including coupling direction. Neither helper interprets
dimension names or coupling direction to select allocation/reset behavior.

For an additional variable outside the atmospheric container, define its
expected shape during setup, then allocate for internal calculations or copy
an independently supplied array:

```fortran
surface%expected_shape = [nx,ny,1]
call lcm_allocate_field(surface, initial_value=0.0_real64)
! Alternatively, the setter allocates on its first copy:
call lcm_set_field(surface, host_surface)
```

For host input updates, do not change `expected_shape` or reallocate `values`
directly; the setter manages input storage. Working and diagnostic storage is
allocated by the initialization lifecycle.
An unallocated `values` array means the input has not been supplied or the
working/diagnostic field has not been initialized. There is no
separate datatype or readiness flag. Writers take dimension names from the
nonempty entries of `dimensions` and lengths from the matching axes of `values`.
Velocity face-coordinate names are `x_face`, `y_face` and `z_face`; volume fields
use `x`, `y`, `z`. A horizontal surface variable can use `x`, `y`, an empty
third name, and `(nx,ny,1)` storage, using the same `lcm_var_t`.
This change does not modify output files or implement the writer from PR #88.

`lcm_configure_runtime` only validates config and grid state.
`lcm_initialize` validates supplied atmospheric fields, allocates LCM-owned
storage, and records the fresh or restart initialization mode. If a host does
not call `lcm_configure_runtime` explicitly, `lcm_initialize` calls it
automatically.

Fresh initialization is the default. A host can request restart initialization
through `lcm_config_t%start_from_restart`, which should be filled from the host
namelist. That path currently stops with a clear error until the standalone
restart lifecycle is implemented.

## `micro_set` Responsibility Map

| SAM-LCM `micro_set` responsibility | Standalone LCM location | Status |
| --- | --- | --- |
| Validate configuration consistency | `lcm_set_config` / future config validation work | Partly covered. Basic config validation exists in `lcm_set_config`. Broader physics-mode compatibility checks from SAM-LCM `micro_set` should not live in the initialization lifecycle unless they are required to allocate or initialize LCM-owned state. |
| Compute initial particle counts `n_init`, `n_total` | `lcm_initialize` | Covered as expected counts through `lcm_initial_particle_count_local` and `lcm_initial_particle_count_global`. Actual particle creation remains follow-up work because the new design stores particles by cell instead of in a global flat array. |
| Compute domain width `xwidth`, `ywidth` | `lcm_set_grid` | Covered. |
| Compute inverse grid spacing `idx`, `idy` | `lcm_set_grid` | Covered. |
| Compute grid-cell volume `dV` | `lcm_set_grid` | Covered. |
| Compute vertical bounds `ztop`, `zbottom` | `lcm_set_grid` | Covered. |
| Store LCM grid spacings `dx_LCM`, `dy_LCM` | `lcm_set_grid` through `grid_state%grid%dx`, `grid_state%grid%dy` | Covered by the host grid state, not by legacy scalar globals. |
| Compute local/global subdomain offsets | `lcm_set_grid` | Covered through `global_i_start`, `global_j_start`, `nx_sb`, and `ny_sb`. |
| Print SAM-LCM initialization summary | Not yet assigned | Not implemented. If needed, this should become standalone diagnostics/logging rather than SAM-style `PRINT*` blocks. |
| Create MPI datatype for legacy flat particle array | Future MPI particle exchange interface | Not implemented in #42. The standalone design uses cell-owned particles and will need explicit exchange buffers instead of the old flat particle datatype. |
| Fill grid side/center arrays `gpxs`, `gpys`, `gpzs`, `gpxc`, `gpyc`, `gpzc` | `lcm_set_grid` | Covered. |
| Allocate velocity and atmospheric working arrays | Future atmospheric/internal state refactor | Not implemented in #42. Host fields are copied into LCM-owned arrays by `lcm_set_field`; subsequent calls reuse the allocated storage. |
| Initialize output/history state | Future diagnostics/output work | Not implemented in #42. |
| Choose fresh initialization vs restart read | `lcm_config_t` / `lcm_initialize` | Covered for lifecycle selection. Fresh initialization is the default; `config_state%start_from_restart` selects restart mode and stops with a clear error until restart lifecycle work exists. |
| Host-independent setup readiness | `lcm_configure_runtime` / `lcm_runtime_is_configured` | Covered. This lets hosts with DALES-like setup order validate config/grid before atmospheric fields are available. |
| Set `flag_LCM_init` | `lcm_is_initialized` | Partly covered. `lcm_is_initialized` records that host setup and LCM-owned storage initialization are complete before `lcm_advance`. |

## Derived Grid/Helper Audit

SAM-LCM computes several grid helper values in `micro_set`. Standalone LCM
keeps these responsibilities in `lcm_set_grid`, because they are derived from
the host grid and should exist before `lcm_initialize`.

| SAM-LCM helper from `micro_set` | Standalone LCM state | Status |
| --- | --- | --- |
| `xwidth = nx_gl * dx` | `grid_state%xwidth` | Covered in `lcm_set_grid`. |
| `ywidth = ny_gl * dy` | `grid_state%ywidth` | Covered in `lcm_set_grid`. |
| `idx = 1.0 / dx` | `grid_state%idx` | Covered in `lcm_set_grid`. |
| `idy = 1.0 / dy` | `grid_state%idy` | Covered in `lcm_set_grid`. |
| `dV(k) = dx * dy * (zi(k+1)-zi(k))` | `grid_state%dV(:)` | Covered using host `dx`, `dy`, and `dz(:)`. |
| `dz_LCM(k) = zi(k+1)-zi(k)` | `grid_state%grid%dz(:)` | Covered by the host grid type; no duplicate `dz_LCM` scalar array is needed. |
| `ztop = zi(nz) - boundary_distance` | `grid_state%ztop` | Covered with the current standalone boundary offset. Boundary policy remains part of particle-boundary work. |
| `zbottom = boundary_distance` | `grid_state%zbottom` | Covered with the current standalone boundary offset. Boundary policy remains part of particle-boundary work. |
| `dx_LCM = dx` | `grid_state%grid%dx` | Covered by storing the host grid. |
| `dy_LCM = dy` | `grid_state%grid%dy` | Covered by storing the host grid. |
| `task_rank_to_index(rank, i_global_LCM, j_global_LCM)` | `grid_state%i_global_LCM`, `grid_state%j_global_LCM` | Covered from host-supplied local/global index metadata. |
| `nx_sb`, `ny_sb` | `grid_state%nx_sb`, `grid_state%ny_sb` | Covered from `global_i_start` and `global_j_start`. |
| `gpxs(0:nx+1)` | `grid_state%gpxs(:)` | Covered in `lcm_set_grid`. |
| `gpys(0:ny+1)` | `grid_state%gpys(:)` | Covered in `lcm_set_grid`. |
| `gpzs(1:nz)` | `grid_state%gpzs(:)` | Covered from host `z_face(:)`. |
| `gpxc(-1:nx+1)` | `grid_state%gpxc(:)` | Covered in `lcm_set_grid`. |
| `gpyc(-1:ny+1)` | `grid_state%gpyc(:)` | Covered in `lcm_set_grid`. |
| `gpzc(1:nzm)` | `grid_state%gpzc(:)` | Covered from host `z_center(:)`. |
| `x1u/x2u`, `y1u/y2u`, etc. | `grid_state%x1u`, `grid_state%x2u`, etc. | Covered as derived halo/field bounds. |

The audit does not identify additional grid-helper state that must be
initialized in `lcm_initialize`. The one area that still needs a later design
decision is boundary policy: SAM-LCM used `boundary_distance` when setting
`ztop` and `zbottom`; standalone LCM currently stores bounds in `grid_state`,
but the exact particle deletion/reflection behavior belongs to the particle
boundary issue.

## Shared field state

See [the field-state contract](field_state.md) for field ownership, coupling
metadata, lifecycle and the migration from `host_fields`. Host inputs and
working values are distinct members: `fields%qv_host` / `fields%qv_LCM` and
`fields%static_energy_host` / `fields%tabs_LCM`. Working absolute temperature
is derived from dry static energy in K using `T = s - g*z/cp`.

Initialization allocates working fields and the condensation and collision diagnostics.
`lcm_couple_from_host` seeds the working fields after allocation and once at the
start of each advance. Process calls retain updates in these arrays. Direct
whole-grid growth callers explicitly call `lcm_couple_from_host` before their
process sequence; individual cells must not refresh the whole domain. The
existing liquid-growth solver is unchanged; the bulk vapor/latent-heating
feedback and explicit return boundary are extracted from the collision branch.
`lcm_couple_to_host` returns dry static energy in K and vapor in kg/kg without
modifying input snapshots or advected history. The host adapter must apply them.

Raw condensation/evaporation mass and activation/deactivation counts are stored
as `lcm_var_t` members of `fields`. `lcm_reset_condensation_diagnostics` resets
only these members. File-output selection and diagnostic resets do not follow
from `coupling_way`; the separate lifecycle routines remain authoritative.

## What #42 Implements

Issue #42 introduces the explicit lifecycle boundary:

- `lcm_configure_runtime` validates that config and grid have been supplied.
- `lcm_initialize` calls `lcm_configure_runtime` automatically if needed, then validates
  that required atmospheric fields have been supplied.
- `lcm_initialize` allocates LCM-owned cell particle containers with
  `config_state%np_xy` as the initial per-cell capacity.
- `lcm_initialize` records expected local and global initial particle counts.
- `lcm_initialize` fails explicitly when
  `config_state%start_from_restart=.true.` because restart initialization is not
  implemented yet.
- `lcm_runtime_is_configured` records that host-independent setup is complete.
- `lcm_is_initialized` records that field-dependent initialization has completed.
- `lcm_advance` rejects calls before `lcm_initialize`.
- `lcm_host_interface` exports `lcm_configure_runtime` and `lcm_initialize`.

## What Remains Outside #42

The following pieces are intentionally left to focused follow-up work:

- actual initial particle population from config, replacing
  `micro_place_particle` and `micro_init_particles`
- broader SAM-LCM physics-mode compatibility checks from `micro_set`
- restart initialization and output/restart file design
- diagnostics and feedback accumulator initialization
- MPI particle exchange buffers and particle communication topology
- replacement of legacy atmospheric working arrays with `lcm_fields`
