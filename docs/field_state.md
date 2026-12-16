# Unified LCM field state

`lcm_var_t` represents one owned real-valued field and its metadata. The
`lcm_fields_t` type contains named variables, and `lcm_fields` owns one public
`fields` instance. Physics and host adapters refer to those same objects.
There is no second collection of owned copies for output.

## Variable contract

Each variable has `values`, `var_name`, `long_name`, `units`, `dimensions`,
`expected_shape` and `coupling_way`. Metadata exists before values are allocated.
The grid setup configures expected shapes without allocating field arrays.
`allocated(variable%values)` indicates whether storage has been supplied or
initialized; a default or unallocated variable is not a computed diagnostic.

Storage is rank three. Volume fields use `(nx,ny,nz)`; staggered velocities
retain the extra face on their staggered axis. Vertical input profiles use
`(1,1,nz)` with dimensions `["","","z"]`. Horizontal surface fields
use `(nx,ny,1)` with dimensions `["x","y",""]`. Empty dimension names
identify singleton storage axes, not physical file dimensions.

The public named constants describe host exchange:

| Constant | Meaning |
| --- | --- |
| `lcm_coupling_none` | No host exchange is designated. File output is still possible. |
| `lcm_coupling_in` | Supplied by the host. |
| `lcm_coupling_out` | Computed by LCM and available to the host. |
| `lcm_coupling_inout` | Supplied by the host and subsequently returned after updates. |

These are descriptive metadata. They do not execute coupling, decide file-output
selection, classify a quantity as prognostic/diagnostic, or reset storage.
`lcm_allocate_field(variable, initial_value)` allocates from `expected_shape`,
which the caller configures before allocation. If values already exist, their
shape must match the configured shape; the helper preserves that storage and
its contents.
The optional `initial_value` is applied only to newly allocated values. Without
it, new values must be populated before reading. Repeated allocation requests
never reset a working field or a diagnostic.

`lcm_set_field(variable, values)` is a checked array copy usable with any
`lcm_var_t`, including host inputs and independently computed arrays. It checks
the supplied shape, uses `lcm_allocate_field` to allocate or validate storage,
and copies the values in place. It preserves all metadata and existing storage.
Coupling direction does not restrict this generic operation or trigger other
field updates. Host arrays need no `TARGET` attribute and may be temporary or
noncontiguous sections.
Coupling policy can be configured at setup for the selected host adapter.

For example, after configuring the expected shape:

```fortran
call lcm_allocate_field(variable, initial_value=0.0_real64)
! Later, compute directly into variable%values or copy a supplied array:
call lcm_set_field(variable, supplied_values)
```

Both helpers are exported by `lcm_host_interface`. Neither configures shapes,
refreshes other fields, resets diagnostic intervals or registers file output.
Initialization and reset routines remain responsible for their own lifecycles.

## Distinct states in one container

| Members | Meaning and lifecycle |
| --- | --- |
| `u`, `v`, `w`, `pressure`, `density`, `dry_air_density`, `cloud_liquid` | Host input snapshots with the existing units and staggering. |
| `qv_host`, `static_energy_host` | Current host vapor and dry static energy inputs. |
| `qv_LCM`, `tabs_LCM` | Shared working vapor and absolute temperature, initialized from the inputs and updated by microphysics. |
| `absolute_supersaturation`, `relative_supersaturation`, `last_temperature` | Working thermodynamic diagnostics/history updated with the microphysics state. |
| `transported_temperature`, `transported_pressure`, `transported_qv` | Separately supplied, advected previous state for non-LEM growth. |
| `condensation_mass`, `evaporation_mass`, `activation_weight`, `deactivation_weight` | Raw diagnostic increments with a separate reset lifecycle. |

The host energy input is dry static energy in temperature units (K), not
absolute temperature. Working temperature is `tabs_LCM = static_energy_host -
g*z/cp`. Feedback performs the inverse conversion. Vapor is kg vapor/kg dry air.
The separate input/output objects give the vapor exchange an overall in/out
behavior while preserving the original host snapshot.

`lcm_initialize` allocates working fields and the condensation diagnostics,
seeds the working values and initializes last temperature. Each `lcm_advance`
refreshes working state once before processes. Condensation then retains its
bulk vapor consumption and latent heating in the shared working fields; these
already-reviewed updates and the coupling boundary are extracted from PR #94.
The liquid droplet-growth equations are unchanged. Direct process callers
explicitly call `lcm_couple_from_host` once before their process sequence.

`lcm_couple_from_host` changes working thermodynamics without resetting raw
diagnostic totals or replacing transported history. The diagnostic reset routine
changes only the four condensation diagnostic arrays, even if a diagnostic's
coupling direction is configured as `out`. `lcm_couple_to_host` returns the
updated energy/vapor into separate arrays; the host adapter applies the result.

## Contract for an external output registry

The single `fields` instance has `TARGET`. An external registry can hold a
`type(lcm_var_t), pointer` to a complete member such as `fields%qv_LCM` or
`fields%condensation_mass`. It can read both the metadata and the current
`%values` without owning another array. The pointed-to module objects remain
alive; values must be allocated before reading. References to complete members
continue to see in-place process and coupling updates.

Write working thermodynamic results after physics and before the next refresh.
References are live views, not snapshots of previous timesteps. Raw diagnostic
mass is in kg; evaporation retains its existing signed (negative) mass changes.
Represented activation/deactivation counts are dimensionless numbers. A rate or averaged output requires its own normalization and time
meaning; output conversion must not overwrite raw state. Registry construction,
selection, MPI output and NetCDF writing belong to the separate output work.

## Migration and branch boundaries

The host-facing module now exports `fields` and `lcm_fields_t`. Replace
`host_fields%qv` with `fields%qv_host`, `host_fields%static_energy` with
`fields%static_energy_host`, and other `host_fields%name` accesses with
`fields%name`. The owning module is `lcm_fields`, replacing `lcm_host_fields`.
The setter retains its existing `lcm_set_field(variable, values)` interface.

Standalone processes use `fields%qv_LCM%values` and
`fields%tabs_LCM%values`. Particle initialization/source conversion helpers are
replaced by the same explicit arithmetic already used on the collision branch.

Collision diagnostics are now members of the same container. Cell budgets use
`(nx,ny,nz)` and profiles use `(1,1,nz)` with physical dimensions `["","","z"]`.
Their metadata describes raw represented masses (kg) or numbers (1). Profile
values are rank-local sums over cells at each level, not global averages or
normalized rates. All are available for output registration independently of
host coupling direction.

The existing diagnostic lifecycle is preserved: cell budgets accumulate across
configured averaging windows, while vertical profiles reset every timestep.
Read the completed cell budgets after physics when `diagnostics_ready` is true;
`diagnostic_elapsed_time` and `diagnostic_step_count` describe the actual window.
`lcm_reset_microphysics_diagnostics` controls this lifecycle; allocation and host
refresh do not select averaging/reset policy from field metadata.

Sedimentation adds the host `reference_temperature` input (K, `(1,1,nz)`,
`coupling_in`), distinct from the evolving `tabs_LCM`. Its four cell diagnostics
store represented water mass times settling speed (kg m s-1) over the same
averaging window. `sfx_prof` stores the rank-local per-step sum by level in
`(1,1,nz)`. The per-step surface fields `precsfc` and `prec_xy` use `(nx,ny,1)`
and dimensions `["x","y",""]`; they retain SAM's bottom-layer estimate
`mass*speed/(dz*dV*rho_air)` in kg kg-1 s-1. They do not measure actual particle
removal. All seven diagnostics use `coupling_none`; a registry can reference
any complete member and its metadata. No registry or writer is added here.
