# control_print_vtk_other

Controls whether a vtk file also holds the boundary conditions and the mesh
deformation of the model.

**Status:** complete

## Description

`control_print_vtk_other` has the index of the `control_print_vtk` record
whose files it steers, so it can only be given with a `control_print_vtk` at
the same index (`data_required` in `db_records.cc`); `print_vtk()` in
`print_vt.cc` reads the switch. With `-yes` (the default) those files also
hold the fields that describe the state of the model next to the solution:

- `SCALARS boundary_condition`: one value per node, `1.0` when at least one
  of the primary degrees of freedom of the node is bounded by a
  `bounda_unknown` condition and `0.0` otherwise. A node that only carries
  a `bounda_force` load is not bounded, so its value is `0.0`.
- `VECTORS mesh_deformation`: the nodal displacement of the node. The
  field is written only when `materi_displacement` is initialised.

With `-no` neither field is written.

The Professional manual does not list the fields that belong to this
switch. The GNU writes the two fields above and nothing else; the other
items of the Professional list (the element groups as cell data, the beam
and truss vectors, the safety slip surfaces) are not written.

## Syntax

```
control_print_vtk_other <index> <switch>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<index>` | Index of the `control_print_vtk` record whose files are steered. |
| `<switch>` | `-yes` (default) writes the `boundary_condition` and `mesh_deformation` fields, `-no` omits them. |

## Example

Two vtk files of the same model, one with the extra fields and one without:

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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_print_vtk 0 -yes
control_print_vtk_other 0 -no
end_data
```

The file `example1.vtk` of this example holds neither `SCALARS
boundary_condition` nor `VECTORS mesh_deformation`; with
`control_print_vtk_other 0 -yes` the same file holds both fields.

## Output

The `boundary_condition` and `mesh_deformation` fields are written in the
vtk file after the point fields and before the cell data.

## Notes

- The `boundary_condition` values are read from the `node_bounded` record,
  node `inod + 1` for the node number `inod` of the printed mesh, which is
  the same node while no node has been deleted.
- The two fields are independent of each other: a model without
  `materi_displacement` gets the `boundary_condition` field only.

## Differences with the Professional version

The GNU writes two of the fields that the Professional groups under this
switch; the remaining items of the Professional list are not written. The
Professional manual does not describe the list, so no other difference was
measured.

## See also

- [control_print_vtk](control_print_vtk.md)
- [print_vtk_calculation](print_vtk_calculation.md)
