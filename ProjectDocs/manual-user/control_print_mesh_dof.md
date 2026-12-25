# control_print_mesh_dof

`control_print_mesh_dof` is the Professional name of the GNU `print_mesh_dof` record and writes a one-shot dump of node coordinates and selected dof values to `print_mesh_dof.dat`.

**Status:** Professional alias

## Description
The record writes one line per active node to `print_mesh_dof.dat`: the node number, its coordinates and the requested values of the nodal dof vector. The dump is taken once per run, at the first evaluation before the first step, so the values are the initial dof values of the model.

The record is not indexed. Its values are a list of dof labels (negative tokens such as `-disy`) and zero-based part positions (nonnegative numbers) in the `node_dof` vector, in any order. Each listed value that resolves to a position inside the node's `node_dof` vector is appended to the line; a position outside the vector or an unknown label is skipped. When no value is given the line holds only the node number and the coordinates; the record does not print all dofs by default.

The dump is written with the coordinates stored in `node_start_refined`. An optional geometry record filters the nodes.

## Syntax
```
control_print_mesh_dof          <dof_label|part> ...
control_print_mesh_dof_geometry <geometry_item> <geometry_index>
```
Neither record takes an index. `control_print_mesh_dof` also accepts the GNU spelling `print_mesh_dof`, and the geometry record also accepts `print_mesh_dof_geometry`; `database.cc` `db_number()` translates the names.

## Parameters
| Parameter | Meaning |
|---|---|
| `dof_label` | Negative dof label such as `-disy`, resolved through the `DOF_LABEL` table to a position in the `node_dof` vector of the node. The position is divided by the derivative count `nder` only when the record holds the primary unknowns alone, and that never changes it: with derivative dofs the record is longer and the division is skipped. |
| `part` | Nonnegative zero-based position in `node_dof`. |
| `geometry_item` | First value of the optional geometry record: the negative keyword of a geometry record. A nonzero value enables the filter. |
| `geometry_index` | Second value of the optional geometry record: the integer index of that geometry record. |

## Example
A unit square loaded at its top edge. `control_print_mesh_dof -disy` records the initial `disy` values, and `control_print_mesh_dof_geometry -geometry_line 1` keeps only the nodes on the top edge, so `print_mesh_dof.dat` has two lines.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_displacement
materi_stress
end_initia

bounda_force  1  -geometry_line 1 -vely
bounda_time  0  0 0 100 0
bounda_time  1  0 1 100 1
bounda_unknown  0  -ra 1 2 -ra -velx -vely
control_print_mesh_dof  -disy
control_print_mesh_dof_geometry  -geometry_line 1
control_timestep  20  0.1 0.1
element  1  -quad4 1 2 3 4
element_group  1  0
geometry_line  1  0 1 1 1 1e-05
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total_linear
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
`print_mesh_dof.dat` is opened with truncation at the first evaluation, so it is created or replaced once per run. Each line is the node number, the `ndim` coordinates of `node_start_refined`, and the values that resolved for that node.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `print_mesh_dof` is a variable-length `INTEGER` record of class `PRINT` with no index; `print_mesh_dof_geometry` is an `INTEGER` record of two values of class `PRINT` with no index. `print_mesh_dof_values` is also registered as a variable-length `DOUBLE_PRECISION` record of class `PRINT`, but the dump does not read it.

`database.cc` `db_number()` translates `control_print_mesh_dof` and `bounda_print_mesh_dof`, with any suffix, to the global `print_mesh_dof` record names, so the record is not a separate indexed control enum. `data.cc` `data()` writes the dump once, guarded by `print_st.print_mesh_dof_done`. When a geometry record is present, the filter calls `geometry.cc` `geometry()` with `NODE_START_REFINED` coordinates and `PROJECT_EXACT`.

## Differences with the Professional version
None known.

## See also
[control_print_node](control_print_node.md), [node_dof_family](node_dof_family.md)
