# Collision port progress

## Agreed reference and workflow

Use the [SAM file at commit d19664a](https://github.com/faho-clouds/SAM6.10.10.LCM/blob/d19664a04378bd35552f529326369fc45b297495/SRC/MICRO_LAGRANGE/micro_coll.f90)
for every source line reference in the port. The file's Git blob SHA is
`35bda54bb2a46c071e556c0cf296a5301f4b88d8`.
The local SAM checkout and legacy `src/micro_coll.f90` are older.
The original [dependency inventory](collision_dependency_inventory.md)
describes that older baseline, as its version-correction section explains.

The user requested a source-order, line-by-line port. Resolve dependencies
where encountered, reuse existing standalone code, and ask the user before
making new design or numerical/physics decisions. Preserve known source
behavior unless an explicit change is agreed. The user additionally requested
minimal textual changes so equivalent SAM/standalone lines can be compared,
and helper bodies after the driver rather than declarations at the top.

## First block: SAM lines 1-193

The initial translation is in [`src/lcm_collision.f90`](../src/lcm_collision.f90).
It introduces module `lcm_collision` and the cell routine
`micro_collision(i,j,k,time_step)`, following the existing standalone
cell-index access pattern. The cell is `cell_particles(i,j,k)`; the explicit
timestep replaces SAM's global `dtn_LCM` and is forwarded to the three future
probability-determination helpers. In the pinned reference these read
`dtn_LCM` at collision-file lines 749, 1446 and 2274; the timestep determines
how many collisions are expected during this process interval. This explicit
input is a task requirement in issue #38.

| Pinned SAM lines | Translation |
| --- | --- |
| 1-18 | Replace SAM module imports with existing `lcm_config_state`, `lcm_parameters`, `lcm_particle_state`, `lcm_types` and `iso_fortran_env`. Only entry-driver dependencies are imported. |
| 20-32 | Preserve local counters, flags, fragment categories and pair arrays, including `check_d2` and `nfrag_liq`. Use `real64` for reals to match standalone particle storage. |
| 34-37 | Existing LCM timer callbacks and the same three initial false flags. |
| 39-48 | Same maximum water mass per represented droplet versus 5 micrometre water-equivalent mass. Keep the strict comparison and do not substitute the aerosol-inclusive radius helper. |
| 50 | Use the cell's active `count`, independent of allocated `capacity`; local particle indices run from 1 through count. |
| 53-75 | Same sampling switch, half count, odd-count minimum mass/weight, sentinel, allocations and permutation dependency. |
| 77-126 | Same liquid/liquid, ice/ice and mixed-phase dispatch, call argument ordering, conditional updates and `check_d2` branch. |
| 128-129 | Deallocate both sampled-pair arrays. |
| 131-188 | Same all-unordered-pairs traversal and duplicate phase dispatch. No dispatch refactor or selection-policy change. |
| 191-193 | Close timing and return. |

The following implementation adaptations are explicit:

- Keep empty-cell handling in the caller, matching pinned SAM
  `microphysics.f90:1783`, rather than adding a `count < 2` guard to this
  driver. The caller must skip empty cells and supply initialized valid cell
  storage and positive particle weights. No singleton early-return block is
  added here.
- Use `cell_particles(i,j,k)%particles(...)` explicitly at every particle
  access, as requested by the user; no `ASSOCIATE` abbreviation is used.
- Preserve SAM's `FLOOR(n_particles / 2.0)` expression, using a real64
  literal. Real calculations and constants use real64; no bitwise-equivalence
  claim is made for default-real SAM arithmetic.
- Keep SAM's printed invalid-parameter message, replacing only the following
  `micro_task_abort` call with standalone `ERROR STOP`.
- Keep SAM's driver/helper/local-variable names, original comments, statement
  order, expressions and formatting wherever possible. The added module
  wrapper provides a namespace. Timer imports are renamed to `t_startf` and
  `t_stopf`, preserving the original call sites and timer label.
- No separate helper `INTERFACE` block or empty helper bodies are present.
  Actual helper implementations belong after `micro_collision` inside the
  module, in pinned SAM order. Fortran supplies explicit interfaces for
  contained procedures automatically once those procedures exist.
- `permutation` currently receives cell indices in place of its flat-array
  bounds. Other helper calls keep their original argument order, with
  `time_step` appended to each `determine_*` call. The actual helper bodies
  and any further required input changes will be addressed when reached.

## Build and runtime status

This is an incomplete collision implementation: the driver is not added to
`LCM_CORE_SOURCES` and is not called by `lcm_advance`. The legacy source is
untouched. Calls to unported helpers remain in SAM order without surrogate
implementations or separate interfaces. Do not link this unfinished module
against legacy external helpers with the same names; their state and argument
contracts are incompatible. The eventual contained helper definitions will
resolve these calls within `lcm_collision`.

A syntax-only compiler pass can check parsing/type use in this incomplete
source. It cannot validate the interfaces or behavior of helpers that do not
yet exist. Full compilation/linking and physics tests follow after those
helpers are implemented. No collision diagnostics or thermodynamic state
design has been added in this driver-only step.

Collection/start-step gating remains a caller responsibility, as in SAM.
The eventual advance insertion belongs after diffusional growth and must
respect `switch_collection` and `start_collection`.

Checks for the current layout:

- Syntax-only GNU Fortran 15.2 check against freshly built standalone module
  files, with `-std=f2008 -Wall -Wextra -ffree-line-length-none`.
- Verify the pinned source's Git blob SHA and compare all 23 helper call
  sites in source order. The argument audit accounts explicitly for local
  cell identification in permutation and the appended `time_step` input in
  the three event-determination routines. Both `check_d2` branches remain.
- No helper implementations or helper interface declarations are claimed to
  be ported. No collision-physics runtime tests have been run.

## Remaining source dependencies

The driver calls these twelve helpers; their implementations will be added
after the driver in the module, when reached in the pinned SAM source:

- `permutation`
- `determine_collision`
- `update_coalescence`
- `update_breakup`
- `determine_icecoll`
- `update_aggregation`
- `update_icebreak_phillips`
- `update_icebreak_sullivan`
- `determine_riming`
- `update_riming`
- `update_shattering`
- `update_d2`

The next source block is `E_H80`, beginning at pinned SAM line 195. It does
not itself resolve these dependencies. Continue in the agreed source order;
the incomplete driver is not evidence that any physics helper is ported.
In particular, retain the upstream permutation behavior until its routine
is reached and any change to tied-minimum handling or shuffle statistics
has been discussed. Cold fraction, mode-2 shattering configuration, diagnostics
and freezing feedback will likewise be addressed at the corresponding blocks.
