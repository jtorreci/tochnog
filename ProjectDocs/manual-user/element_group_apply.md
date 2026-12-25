# element_group_apply

Lists the element groups that an element may take, so that a control record can switch the element to one of them during the run.

**Status:** complete

## Description

In a staged calculation an element often has to change group: a layer is excavated, a fill is added, or the stiffness of a region follows the construction stage. `element_group_apply` stores, for one element, the element groups that the element may take, in a fixed order. The element starts in the group given by `element_group` and keeps it until a control record switches it.

The switch is made by [control_element_group_apply](control_element_group_apply.md): at the start of its control index, every element that has an `element_group_apply` record receives the group that sits at the given position of its own list, counted from 0, and keeps that group afterwards. All elements that carry the record are switched in the same control step, so each of them needs a list long enough for every position that is asked for.

[control_element_group](control_element_group.md) `-yes` is the other way to change groups during a run: it evaluates the [area_element_group](area_element_group.md) records again at the start of its control index, so that elements that have entered or left a geometry during the run are regrouped.

The record is part of the input file. The program reads it, changes the element groups, and prints the record again in the `.dbs` database.

## Syntax

```
element_group_apply <element> <group_0> <group_1> ...
control_element_group_apply <index> <number>
control_element_group <index> -yes
```

`element_group_apply` is indexed by an element number and holds a variable number of element group numbers, at least one. `control_element_group_apply` is indexed by a control index and holds one integer, the position in the list. `control_element_group` is indexed by a control index and holds the switch `-yes`.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `group_0`, `group_1`, ... | Element group numbers that the element may take, in the order in which the control records use them. The numbers are not checked when the input is read: a number that no group record of the input mentions is accepted, and the element then behaves as a group with default properties. |
| `index` | Control index of `control_element_group_apply` or `control_element_group`. The record takes effect at the start of this index, before the time steps of the index. |
| `number` | Position in the list of each element, counted from 0. It must be smaller than the number of values of every `element_group_apply` record; otherwise the run stops with the input error `Error detected for data item : element_group_apply`. A negative value is also an input error. |

## Example

Two unit elements side by side in a `-total_linear` elastic material, pulled at the top. Element 1 starts in group 0 (Young's modulus 1000) and element 2 in group 1 (2000). At control index 1 the two elements swap groups, so that element 1 carries the stiff material in the second step and element 2 the soft one. The two targets check `sigyy` at the top nodes after the swap.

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

Look at `sigyy` at node 4 and node 6: 85 and 65 in the `.dbs` file, because the left element is the stiff one after the swap.

## Output

The `.dbs` database holds the record as given and the element group of every element after the last switch:

```
element_group  1  1
element_group  2  0
element_group_apply  1  1 0
element_group_apply  2  0 1
```

## Notes

- The order of the values matters and the position counts from 0: with `element_group_apply 1 1 0`, the control record `control_element_group_apply 1 0` gives element 1 the group 1, and `control_element_group_apply 1 1` would give it the group 0.
- Positions beyond the end of any list stop the run, so all elements that share the record must list the same number of groups as there are switches.
- The related record `mesh_element_group_apply` ([mesh_element_group_apply](mesh_element_group_apply.md)) does not change groups: it selects which element groups are evaluated in a control index.
- The switch is made by `control_element_group_apply()` in `group.cc`, which is called from `top.cc` at the start of every control index. The record definition is the `ELEMENT_GROUP_APPLY` entry of `db_records.cc`: an integer record of the `ELEMENT` class with a variable length.
- The group of an element can also be changed by [area_element_group](area_element_group.md) at the start of a control index, when [control_element_group](control_element_group.md) is `-yes` there.

## Differences with the Professional version

- `element_group_apply` and `control_element_group_apply`: no known differences.
- `control_element_group`: the Professional rejects the record (`I do not know : control_element_group`); this program evaluates the `area_element_group` records again, as the Professional manual describes (row `CTRL-EG` in `DIVERGENCES-PROFESSIONAL.md`).

## See also

- [control_element_group_apply](control_element_group_apply.md)
- [control_element_group](control_element_group.md)
- [area_element_group](area_element_group.md)
- [mesh_element_group_apply](mesh_element_group_apply.md)
