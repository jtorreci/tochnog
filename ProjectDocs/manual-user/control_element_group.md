# control_element_group

Re-evaluates the `area_element_group` records at the start of one control index.

**Status:** complete

## Description

`control_element_group <index> -yes` calls `area_element_group()` once at the
start of control index `index`. The call is made at the control-index entry,
after `control_input` and before the timesteps of the index. Every active
`area_element_group` record is evaluated again in ascending record index order,
so element groups can follow a changed geometry or be reset after a previous
group selection.

The switch is off by default: an absent record, `-no`, or any value other than
`-yes` leaves the element groups unchanged. `area_element_group_time -yes`
re-evaluates the area records at every step independently of this switch.

If `control_element_group_apply` is also present at the same index, its group
selection runs first and `control_element_group -yes` then re-evaluates the
`area_element_group` records, which can overwrite the selected groups.

## Syntax

```
control_element_group <index> <-yes|-no>
```

`control_element_group` is an `INTEGER` control record of length 1 with data
class `CONTROL`, indexed by the control index (`db_records.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index whose start triggers the re-evaluation. |
| `-yes` | Evaluate every active `area_element_group` record once at the start of the index. |
| `-no` | Do nothing. This is the default; any value other than `-yes` also does nothing. |

## Example

Two `-quad4` blocks lie in groups 0 and 1 with Young's modulus 1000 and 2000.
An `area_element_group` record selects a quadrilateral around element 2 and
assigns group 0. At index 0 `control_element_group_apply 0 0` moves element 2
to group 1; at index 1 `control_element_group 1 -yes` evaluates the area record
again and returns element 2 to group 0. The target reports `sigyy` 65 at node 6:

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
geometry_quadrilateral 5 0.9 -0.1 2.1 -0.1 0.9 1.1 2.1 1.1 0.01
area_element_group 0 -geometry_quadrilateral 5 0
element_group_apply 2 1
control_element_group_apply 0 0
control_element_group 1 -yes
target_item 0 -node_dof 6 -sigyy
target_value 0 65. 1.e-8
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  `control_element_group_apply()` in `group.cc` reads the record and calls
  `area_element_group()` in `group.cc`. `top()` in `top.cc` invokes it at the
  control-index entry, before `control_timestep` processing.
- The default `-no` comes from the initialization of the local switch in
  `control_element_group_apply()` before `db_get_if_exists()` reads the record.
- Only `-yes` re-evaluates the area records. With `-no` or an absent record,
  the element groups are left as they are.

## Differences with the Professional version

- The GNU implements `control_element_group` and re-evaluates the
  `area_element_group` records at the start of the index. The Professional
  binary rejects the record as unknown. See `CTRL-EG` in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [area_element_group](area_element_group.md)
- [element_group_apply](element_group_apply.md)
- [control_element_group_apply](control_element_group_apply.md)
