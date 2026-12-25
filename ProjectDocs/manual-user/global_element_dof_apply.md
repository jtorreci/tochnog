# global_element_dof_apply

Chooses whether the state dofs of an element are kept in its integration points and averaged to the nodes, or reduced to one value per node.

**Status:** complete

## Description

`global_element_dof_apply` sets how the non-principal dofs (strains, stresses, history variables) are stored.
It is the Professional name of the GNU record `options_element_dof`: both names are accepted and stored in the
database under `options_element_dof`.

- `-yes` is the default. Each element keeps its own state in the integration points
  ([element_intpnt_dof](element_intpnt_dof.md)), and the state is also averaged to the nodes as output.
- `-no` stores no element state. The elements use the averaged nodal values instead, one value per node.
- `-only` keeps the integration-point state as with `-yes`, but does not add the non-principal dofs to the
  nodes: `node_dof` keeps its input values for those dofs.

The principal dofs (velocities, displacement, temperature, pressure and the other solved unknowns) always live
on the nodes.

With `-no` the program replaces the discontinuous integration-point field by one value per node and interpolates
that value back to the integration points at the next step. The interpolation does not return the original
values, so every step starts from a smoothed state and the displacements drift with the number of steps under a
constant load. Use `-no` only to save memory in a large linear calculation solved in one step. With several
steps, with plasticity or with any history variable, keep the default `-yes`.

## Syntax

```
global_element_dof_apply switch
```

The record is defined as `OPTIONS_ELEMENT_DOF` in `db_records_initialize()` in `db_records.cc` (INTEGER, one
value, no index). The name `global_element_dof_apply` is translated to it in `db_number()` in `database.cc`.
`top()` in `top.cc` reads the switch at the start of the calculation and turns `-only` into `-yes` plus the
internal flag `element_dof_only`. Any value other than `-yes` and `-only` behaves as `-no`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default): integration-point state and nodal output. `-no`: no element state, the elements use the averaged nodal values. `-only`: integration-point state kept, non-principal dofs not added to the nodes. |

## Example

```tochnog
(
One quad4 compressed by a moving top edge with global_element_dof_apply
-only: the node stress sigyy stays 0, while post_element_force, computed
from the integration points, gives 3.2967033.
)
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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
post_element_force 0 0. 1. 0. 0. 0.5 0.
post_element_force_geometry 0 -geometry_line 1
control_timestep 0 0.1 0.5
global_element_dof_apply -only
target_item 0 -node_dof 4 -sigyy
target_value 0 0. 1.e-12
target_item 1 -post_element_force_result 0 0
target_value 1 3.2967032967 1.e-6
end_data
```

The two targets pass: the nodal `sigyy` of node 4 stays 0 and the section force from the integration points is
3.2967033.

## Output

The switch is stored in the printed database under its GNU name `options_element_dof`.

## Notes

- `-only` keeps the state of the elements and stops the nodal update of the non-principal dofs: the routine
  `parallel_new_dof_diagonal()` in `dof.cc` skips those dofs when `element_dof_only` is set.
- With `control_mesh_map` and `-yes` the state is projected to the nodes once per map; see
  [control_mesh_map](control_mesh_map.md).
- The switch is also consulted in `elem()` in `elem.cc`, in `materi.cc`, in `data()` in `data.cc` and in
  `rotate3d.cc`.
- The integration-point stresses are also kept for the section force when `-no` is set, so
  `post_element_force` gives the same result as with `-yes`.
- `global_element_dof_from_node_dof` controls the initial fill of `element_intpnt_dof` from `node_dof`; see
  [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md).

## Differences with the Professional version

- With `-no` the GNU nodal values are the same recovery as with `-yes`. The Professional uses a lumped
  projection. In a column of two hex27 under a constant self weight and with a linear elastic material the
  displacements drift with the steps in both programs: after 50 steps the limit is -0.0200737 in the GNU and
  -0.0199184 in the Professional, against -0.0193006 with `-yes`. After one step from a zero state the
  displacements agree and only the printed nodal stresses differ. Id: `C136-GEDA-NO-NODAL`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The Professional stops on `-only` with "Program error detected for data item: element_intpnt_dof". The GNU
  implements `-only` as the manual describes it. Id: `GEDA-ONLY`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [element_intpnt_dof](element_intpnt_dof.md)
- [element_dof](element_dof.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)
- [control_mesh_map](control_mesh_map.md)

## History

- `post_element_force` with `-no` now gives the `-yes` result (`C93`, 2026-11-27).
- `-only` follows the manual (`GEDA-ONLY`, 2026-11-02).
- The record was named `element_dof` before the split into `element_intpnt_dof` and `element_dof`; the `.dbs`
  name is `options_element_dof`.
