# force_point

Applies a concentrated point force at an arbitrary point of the mesh, distributed to the nodes of the element that contains it.

**Status:** complete

## Description

`force_point` applies a point force at an arbitrary point in space, not
necessarily on a node. Tochnog locates the element that contains the point
and distributes the force to the nodes of that element with the element's
shape functions. It is useful for concentrated loads at positions that do not
coincide with a mesh node. The load is an external load on the velocity
equations, so the model needs `materi_velocity`.

## Syntax

```
force_point <index> <x> <y> [<z>] <fx> <fy> [<fz>]
```

In 2D the record has the index, two coordinates and two force components:

```
force_point 0 1.0 0.5 2.0 0.0
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the point-force record; several records can be given. |
| `x y [z]` | Coordinates of the point, one value per space dimension. |
| `fx fy [fz]` | Force components, one value per space dimension. A positive component is an external load along +x, +y or +z. |

## Example

A unit square of one `-quad4` element, fixed on the left edge in x and on the
bottom edge in y, loaded by a point force of 2 along +x at (1.0, 0.5), midway
between nodes 2 and 4:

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
force_point 0 1.0 0.5 2.0 0.0
control_timestep 0 1 1
target_item 1 -node_dof 2 -disx
target_value 1 2.0 1.e-6
target_item 2 -node_dof 4 -disx
target_value 2 2.0 1.e-6
end_data
```

The point lies on the edge between nodes 2 and 4, so each receives half of the
force; the two targets check that both nodes reach `-disx` = 2.0 and the run
ends with `CPU time` and no error.

## Output

The force is added to `node_rhside` of the nodes of the containing element;
the solution appears in `node_dof` as usual.

## Notes

- The point must lie inside an element of the mesh; otherwise the run stops
  with `Error: force_point not in any element.`
- The first active element (in ascending element number) that contains the
  point is used.
- Positions are matched against the mesh geometry (`node_start_refined`).
- The load is applied to the velocity equations; without `materi_velocity`
  the record has no effect.

## Differences with the Professional version

The point is located iteratively with a tolerance of 1e-6 (`point_el` in
`point_el.cc`), so the nodal shares can differ from the exact shape-function
values by about 1e-7 (a documented GNU choice, `PRINT-DECISIONS`). In the
unit-square probe the displacement differs from the Professional in the last
digits.

## See also

- [node_force](node_force.md)
- [post_point](post_point.md)
- [bounda_dof](bounda_dof.md)
