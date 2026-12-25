# control_element_group_apply

Selects one numbered group from each active `element_group_apply` record at the start of a control index.

**Status:** complete

## Description

At the start of control index `index`, `control_element_group_apply` visits
every active element that also has an active `element_group_apply` record. For
each such element it reads the group list of `element_group_apply` and sets the
element's `element_group` to the entry at position `number`, counting from 0.
The selected group is kept afterwards until another record changes it.

Elements without an `element_group_apply` record and elements that are not
active are left unchanged. A negative `number` stops with a database error on
`control_element_group_apply`; a `number` beyond the length of any active
`element_group_apply` list stops with a database error on `element_group_apply`
at that element. The selection runs once per control index, before the
timesteps of the index. If `control_element_group -yes` is present at the same
index, the area re-evaluation runs after this selection and can overwrite the
selected groups.

## Syntax

```
element_group_apply <element> <group_0> <group_1> ...
control_element_group_apply <index> <number>
```

`control_element_group_apply` is an `INTEGER` control record of length 1 with
data class `CONTROL`, indexed by the control index (`db_records.cc`).
`element_group_apply` is a variable-length `INTEGER` record with data length
`DATA_ITEM_SIZE`, fixed length 0, data class `ELEMENT` and required companion
`element`; its index is the element number and its values are group numbers in
the order in which the control record selects them.

## Parameters

| Parameter | Meaning |
|---|---|
| `element_group_apply` | `element`: element number. `group_0 ...`: variable-length list of group numbers for that element. |
| `index` | Control index whose start applies the selection. |
| `number` | Zero-based position in each active `element_group_apply` list. Must be non-negative and within every list length. There is no default; an absent record changes nothing. |

## Example

Elements 1 and 2 have `element_group_apply` lists `1 0` and `0 1`. At control
index 1 `control_element_group_apply 1 0` selects position 0 of both lists, so
element 1 becomes group 1 and element 2 becomes group 0. The targets report
`sigyy` 85 at node 4 and 65 at node 6:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element_group 1 0
element_group 2 1
group_type 0 -materi
group_type 1 -materi
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_young 1 2000.
group_materi_elasti_poisson 0 0.
group_materi_elasti_poisson 1 0.
geometry_line 1 0 0 2 0 0.01
geometry_line 3 0 1 2 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
bounda_dof 1 -geometry_line 3 -vely
bounda_time 1 0 0 2 0.04
control_timestep 0 0.5 1
control_timestep 1 0.5 1
element_group_apply 1 1 0
element_group_apply 2 0 1
control_element_group_apply 1 0
target_item 0 -node_dof 4 -sigyy
target_value 0 85. 1.e-8
target_item 1 -node_dof 6 -sigyy
target_value 1 65. 1.e-8
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  `control_element_group_apply()` in `group.cc` reads
  `control_element_group_apply`, loops over the `element_group_apply` indices,
  copies the selected group into `element_group`, and then handles
  `control_element_group`. `top()` in `top.cc` calls it at every control-index
  entry.
- The loop bound is the highest `element_group_apply` index, and each element is
  checked to be an active `element` before its group is written.
- A `number` beyond a list stops with `db_error( ELEMENT_GROUP_APPLY, element )`;
  a negative `number` stops with `db_error( CONTROL_ELEMENT_GROUP_APPLY, icontrol )`.

## Differences with the Professional version

None known.

## See also

- [element_group_apply](element_group_apply.md)
- [control_element_group](control_element_group.md)
- [area_element_group](area_element_group.md)
