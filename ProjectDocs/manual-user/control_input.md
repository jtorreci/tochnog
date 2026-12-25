# control_input

Reads simple data records from the file `<index>.dat` at the start of one control index.

**Status:** partial: a control record added by the file at an index above the highest control index already present in the main input is not visited.

## Description

`control_input <index> -yes` opens the file `<index>.dat` in the working
directory when control index `index` starts. The read happens at the
control-index entry, after the optional GiD batch step and before
`control_check_data` and `control_element_group_apply`, and before the
timesteps of the index. Only the exact value `-yes` reads the file; `-no`, an
absent record or any other value does nothing.

The file holds simple data-part records and is closed by `end_data`; text after
that word is ignored. Comments `( ... )`, defines, arithmetic and ranges are
not accepted. Record names must be known; each record is checked as in the
data part, indexed records need an integer index, fixed-length records need
their exact number of values, and variable-length records end at the next
record name or `end_data`. A record at an index replaces the existing record
with the same index; new records are added, including nodes and elements,
which extends the mesh.

A missing or unopenable file is skipped silently: the run continues with exit
status 0 and no message. A malformed file stops the run with exit status 1 and
prints `Error for control_input detected.` followed by
`Error detected near: <word>`.

## Syntax

```
control_input <index> -yes
```

The file `<index>.dat` contains simple records, for example:

```
group_materi_elasti_young 0 2000
end_data
```

`control_input` is an `INTEGER` control record of length 1 with data class
`CONTROL`, indexed by the control index (`db_records.cc`). There is no
companion record; the file name is formed from the control index and the
suffix `.dat`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index whose start reads `<index>.dat`; also the base name of the file. |
| `-yes` | Read and apply the file records at the start of this index. |
| `-no` | Do not read any file. An absent record or any value other than `-yes` also does nothing. |

## Example

The documentation runner has no `0.dat` or `1.dat` in its working directory.
At control index 0 `control_input 0 -no` does not read; at control index 1
`control_input 1 -yes` attempts the missing `1.dat` and skips it silently, so
the model runs normally and exits 0:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 1 2 -velx
bounda_dof 1 1 3 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
control_timestep 0 0.5 1
control_timestep 1 0.5 1
control_input 0 -no
control_input 1 -yes
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  `input_control_input()` in `input.cc` opens the file and calls the strict
  simple-record reader `input_simple_records()` (`input.cc`). `top()` in
  `top.cc` calls `input_control_input()` at every control-index entry.
  `check()` in `check.cc` validates each record name.
- When the file adds a `node` or `element` record, `input_control_input()`
  initializes new nodes with zero `node_dof` and the start-coordinate and
  start-dof copies when the model has dofs, gives new elements zero
  integration-point state and nonlocal info, records their birth time for the
  incremental nodal recovery (`element_recovery_birth_control_input()` in
  `group.cc`), and calls `mesh_has_changed()`. A new element therefore starts
  stress-free instead of taking over the node values of the old mesh.
- With `options_element_dof -no` the new element keeps the node-value
  initialization instead; that case was not measured against the
  Professional.
- The control loop limit is computed before the control loop starts, so a
  control record read from `<index>.dat` at an index above the highest control
  index already present in the main input is stored but not visited.
- Both programs stop reading the file at the first `end_data`; the
  Professional manual's statement that two `end_data` lines are required
  contradicts that behavior.

## Differences with the Professional version

None known.

## See also

- [control_mesh_gid_batch](control_mesh_gid_batch.md)
- [control_check_data](control_check_data.md)
- [check_data](check_data.md)
- [control_timestep](control_timestep.md)
