# nonlocal / nonlocal_name

## Implementation

- **`nonlocal` alias** (database.cc, `db_number()`): the short
  Professional name routes to `OPTIONS_NONLOCAL` (DOUBLE_PRECISION,
  length 1, `no_index=1`):
  ```c
  if ( !strcmp( str, "nonlocal" ) )
    return OPTIONS_NONLOCAL;
  ```
  The GNU machinery (nonloc.cc) already reads `OPTIONS_NONLOCAL` as the
  averaging radius.

- **`nonlocal_name` record** (database.cc, `db_initialize()`): new enum
  `NONLOCAL_NAME` (tochnog.h / tochnog-mod.h in sync, after
  `OPTIONS_NONLOCAL_SOFTVAR`); INTEGER, length 1, `no_index=1`. The
  value is a negative name (`-group_materi_plasti_...`), parsed by the
  standard INTEGER-with-name path of input.cc.

## Verification

- slope_nonlocal_refine parses the records and starts the nonlocal
  computation. The run aborts in the legacy neighbour search
  (nonloc.cc): the `NONLOCAL_ITEM_SIZE` (160) buffer of `node_nonlocal`
  overflows for dense meshes - a pre-existing jan-2014 bug, documented
  in SEGUIMIENTO (PENDIENTE).
- Classic nonlocal path fix (top.cc, equilibrium iteration loop):
  `nonlocal_set()` builds the NODE_NONLOCAL/NODE_NONLOCAL_WEIGHT node
  lists once per mesh change (flag `nonlocal_first_set`, cleared by
  `mesh_changed()`), mirroring the softvar branch. Previously the call
  was only wired to the softvar branch and the classic path crashed on
  the missing lists (`node_nonlocal` db_error). validation_12
  (nonlocal tension, kap target 0.0065) passes with the fix.

## nonlocal_name gate (C164, 2026-12-09)

`stress.cc`, static `nonlocal_law_applies( plasti_type )`: reads
`NONLOCAL_NAME`; without the record it returns 1 (every law, GNU
legacy), otherwise `labs(name)==labs(plasti_type)`. Both places that
replace the local `f` by `new_unknowns[fn_indx]` (the viscoplastic
trial and iteration branches) require it. Professional 02-08-2026 probe
c164 (`validation_12`: name of the tension law = target kap; name of
`-group_materi_plasti_vonmises` = the tension law diverges; no record =
input error in the Professional).

## Pending

- The gradient form in `plasti.cc` (`f += options_nonlocal * grad`) has
  no `nonlocal_name` gate.
- The nonlocal neighbour-search buffer bug (NONLOCAL_ITEM_SIZE).
