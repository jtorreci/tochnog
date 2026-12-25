# control_print_gid_mesh_activate_gravity

`control_print_gid_mesh_activate_gravity` selects whether the GiD files hold every element or only the elements that are active at the GiD print time in a model with `mesh_activate_gravity_time`.

**Status:** complete

## Description
In a model that activates elements with [mesh_activate_gravity_time](mesh_activate_gravity_time.md), the switch decides which elements reach the GiD output. With `-no`, the default, the writer keeps only the elements that are active at the print time. With `-yes` every element is written at every print. The nodes and the nodal results are not filtered: every node is written with either value, and a model without `mesh_activate_gravity_time` gives the same files with both switches.

An element is active at the print time when no `mesh_activate_gravity_time` record selects it, or when the print time is strictly after its `mesh_activate_gravity_time_initial` (when set) and has reached its start time of activation. With `mesh_activate_gravity_method` `-method1` the print time must be strictly after that start time; with the default `-method2` it is enough to reach it. The element start time is the record's `time_start` interpolated to `time_end` along the vertical coordinate of the element, as in the gravity ramp itself.

The global `print_gid_mesh_activate_gravity` sets the same switch for all control indexes; a `control_print_gid_mesh_activate_gravity` record overrules it for its own index.

## Syntax
```
control_print_gid_mesh_activate_gravity  index  switch
print_gid_mesh_activate_gravity  switch
```
`index` is the control index of a `control_print_gid` record. `print_gid_mesh_activate_gravity` has no index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the parent `control_print_gid`. |
| `switch` | `-no` (default): only elements active at the print time. `-yes`: every element. |

## Example
A column of four elements activated from the bottom up between `0` and `1`. The mesh file, written at the first print, holds the elements already active at `t = 0.25`; each later print adds the elements active then.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
node 7 0 3
node 8 1 3
node 9 0 4
node 10 1 4
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element 3 -quad4 5 6 7 8
element 4 -quad4 7 8 9 10
group_type 0 -materi
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_density 0 1.
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -velx -vely
force_gravity 0. -10.
mesh_activate_gravity_time 10 0. 1.
control_timestep 10 0.25 1.
control_print_gid 10 -yes
print_gid_mesh_activate_gravity -yes
control_print_gid_mesh_activate_gravity 10 -no
end_data
```

## Output
`<base>.flavia.msh` holds the elements already active at the first GiD print. `<base>.flavia.res` holds the element results of the elements active at each print, and no element results of elements not yet active.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`; `print_gid_mesh_activate_gravity` is the same record without index. `print_gi.cc` `print_gid_options_get()` reads both with `print_option()` from `miscel.cc`. `print_g6.cc` `print_gid_6()` calls `print_gi.cc` `print_gid_element_selected()`, which asks `mesh.cc` `mesh_activate_gravity_active()` with the element number of the normal version and the print time; that function uses `mesh_activate_gravity_index()` and `mesh_activate_gravity_window()` of `mesh.cc`. A value other than `-yes` or `-no` stops the run with an input error at print time.

The mesh file is written once, at the first GiD print. With `-no`, a later print can therefore hold element results of elements that were not yet active at the first print and are absent from the mesh. If no element is active at the first print, the mesh file is empty.

## Differences with the Professional version
No known differences.

## See also
[mesh_activate_gravity_time](mesh_activate_gravity_time.md), [control_print_gid_element_group](control_print_gid_element_group.md), [print_gid_options](../manual-developer/print_gid_options.md)
