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

## Order of fn in a step (C164, 2026-12-11)

`top.cc`: `nonlocal_apply()` (classic path, `nonloc.cc`) averages the
nodal `f` into `fn` just before the `element_loop()` of the first
equilibrium iteration of a step (2026-12-12; before: of every iteration),
and once more after the post-solve material pass (printed fn and start
value of the next step). `fn` stays fixed through all the iterations of
the step and its post-solve pass. The viscoplastic return
(`stress.cc` `set_stress()`) uses that `fn`, fixed during the return.
Before, the average ran after the solve, so the post-solve material pass
used the `fn` of the last iteration's own state instead of the `fn` that
iteration used: a homogeneous visco bar never yielded (kap 0) and a
two-element bar blew up (kap 201). With the new order the homogeneous bar
equals the Professional 02-08-2026 to 1e-12 (test
`nonlocal_visco_order1`). `validation_12` moves from 0.0065144 to 0.0065694
(Professional 0.0064733).

2026-12-12: the Professional keeps `fn` of the previous step through the
whole step. A two-element softening bar (radius 0.001, dt 2e-4, so
E eta dt 0.2, where the Professional visco return converges) showed it
yielding exactly one step after the elastic fn turned positive, while
the GNU, refreshing fn at every iteration, yielded one step earlier.
With fn averaged only at the first iteration the bar equals the
Professional to 1e-12 (test `nonlocal_fn_step1`), and so does
`validation_12`: kap 0.006473318154 (100 elements, test
`nonlocal_name_law1`) and 0.006043461191 (600 elements, test
`nonlocal_dense1`). The earlier attribution of the gap to C183 was wrong:
the validation_12 plastic steps use dt 1e-4 (E eta dt 0.1).

## Pending

- The gradient form in `plasti.cc` (`f += options_nonlocal * grad`) has
  no `nonlocal_name` gate.

## Neighbour lists without a limit (C164, 2026-12-09)

`nonloc.cc` `nonlocal_set()`, classic path: the neighbour list of every
node is built breadth-first over `NODE_NODE` in a `std::vector` (a
`nl_member` flag array replaces the linear `array_member` search; the
set and its order equal the legacy repeated sweep, so the weights are
bitwise equal: `nonlocal_name_law1` gives the same kap with the old and
the new binary). The weights are normalized in the vector, the record
length of `NODE_NONLOCAL` / `NODE_NONLOCAL_WEIGHT` is set to the
largest list with `db_data_length_put` (as `NODE_NODE` in node.cc) and
the lists are stored. `nonlocal_apply()` sizes its read buffers with
`db_data_length(NODE_NONLOCAL)`. Storage is (1+max_node) times the
largest list. Test `nonlocal_dense1` (600 elements, old binary: "too
small", rc 1; Professional runs it: kap 0.0060435, GNU 0.0061307).

## Softvar path without a limit (C164, 2026-12-09)

- `nonlocal_set()` (softvar branch): the neighbours of every integration
  point are collected in `std::vector<nl_entry>` (element, point, bell
  weight times volume) per element and point; the stride is the largest
  list (`nl_stride`), `db_data_length_put()` sets the
  `ELEMENT_NONLOCAL`, `_IPOINT`, `_WEIGHT` lengths to
  `nl_stride*npointmax`, and the records are written with the weights
  already normalized (the separate normalization sweep is gone; empty
  slots stay -10).
- The stride is kept in the file static `nonlocal_softvar_stride`, read
  by `calc_nonlocal_softvar()` for its buffers and loops.
- `NONLOCAL_ITEM_SIZE` stays only as the initial record length in
  `database.cc`.
- Check: a radius-0.1 Masin clay case gives a byte-identical `.dbs`
  (apart from time / version) before and after; test
  `nonlocal_softvar_dense1`.
