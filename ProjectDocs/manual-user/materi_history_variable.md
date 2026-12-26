# materi_history_variable

Declares scalar material history variables in the nodal records.

**Status:** complete

## Description

`materi_history_variable n` is an initialization-part entry that adds `n`
scalar history variables to the `node_dof` records. The dofs are named `hisv0`
to `hisv(n-1)` and are numbered in the order of the declaration.

The manual name `materi_history_variable` is an alias of the GNU record
`materi_history_variables`; both names write the same record, and the database
prints `materi_history_variables n`.

The variables are written by the user routine `user_materi_history_variable`
(`user.cc`), which a group enables with
`group_materi_history_variable_user -yes` (see
[group_materi_history_variable_user](group_materi_history_variable_user.md)).
The distributed routine is a stub that stops with an error, so a model without
a programmed routine only declares the dofs. The history variables of the
built-in plasticity laws use their own entries
([materi_plasti_diprisco_history](materi_plasti_diprisco_history.md),
[materi_plasti_hypo_history](materi_plasti_hypo_history.md),
[materi_plasti_camclay_history](materi_plasti_camclay_history.md)) and share
the same dof block.

## Syntax

```
materi_velocity
materi_displacement
materi_stress
materi_history_variable 2
end_initia
```

The keyword is followed by one integer `n` (at least 1); it has no index.
Initial values are given with `node_dof`, in the dof order of the
initialization list.

## Parameters

| Parameter | Meaning |
|---|---|
| `n` | Number of history variables; the dofs `hisv0` to `hisv(n-1)` are added. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
materi_history_variable 2
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
node_dof 1  0 0  0 0 0 0 0 0  5. 7.
node_dof 2  0 0  0 0 0 0 0 0  5. 7.
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.e-3
control_timestep 0  0.1 0.5
global_element_dof_apply -no
target_item 0 -node_dof 2 -hisv0
target_value 0 5. 1.e-8
target_item 1 -node_dof 2 -hisv1
target_value 1 7. 1.e-8
end_data
```

Two history variables are declared after the stress dofs, so `node_dof` holds
ten values per node: velocity, displacement, six stresses, `hisv0` and
`hisv1`. The values start at 5 and 7 and keep them over the five steps. Look
at the `-hisv0` and `-hisv1` targets of node 2.

## Output

The dofs `hisv0` ... `hisv(n-1)` in the `node_dof` records. They are
integration-point states by default, as the record `dof_element_dof` reports
with `-yes`.

## Notes

- A variable that no routine writes keeps its value at every step, with the
  integration-point state handling on (the default, `global_element_dof_apply
  -yes`) or off. With it on, the integration-point value starts at zero
  (`global_element_dof_from_node_dof -no`, the default), so `element_intpnt_dof`
  shows 0 while the `node_dof` value keeps the initial value. A group routine
  that assigns `new_hisv` replaces the stored value at every integration point.
- The entry shares its dof block with the per-model history entries listed
  above: a second history initialization in the same input replaces the dof
  index of the first, so declare only one. The bonded-soil Cam clay history
  cannot be combined with any other history initialization (input error).
- A model with history variables does not take the displacement-primary
  dynamics branch of [materi_dynamic](materi_dynamic.md); it keeps the blended
  momentum path for any factor.
- The initial value of each variable is read from the `node_dof` records like
  any other dof value; a variable does not need an initial value of zero.

## Differences with the Professional version

No known differences in behaviour. The GNU stores and prints the record as
`materi_history_variables`; see [names_2026_aliases](names_2026_aliases.md).

## See also

- [names_2026_aliases](names_2026_aliases.md)
- [group_materi_history_variable_user](group_materi_history_variable_user.md)
- [materi_plasti_diprisco_history](materi_plasti_diprisco_history.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [materi_plasti_camclay_history](materi_plasti_camclay_history.md)

## History

- 2026-12-26 (C229): with `global_element_dof_apply -yes` an unwritten variable no
  longer grows at every step (before, 5 became 20, 35 and 50 in the example bar).
  Guarded by the suite inputs `hisv_keep_yes` and `hisv_keep_no`.
