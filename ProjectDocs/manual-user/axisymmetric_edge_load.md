# axisymmetric_edge_load

How an edge load acts on a 2D axisymmetric group: the load is integrated over
the ring of revolution, not over the 2D side alone.

**Status:** complete

## Description

In a 2D axisymmetric model (`group_axisymmetric -yes`, x is the radius) every
edge of an element describes a full ring. A distributed edge load therefore
acts on the whole ring: the nodal force of side node i is

```
F_i = integral( N_i q 2 pi r ds )
```

where `N_i` is the side shape function, `q` the load per unit area and `ds` the
arc length element of the side. The factor `2 pi r` makes the resultant grow
with the radius, so a uniform pressure on the top of a cylinder gives the same
axial stress and the same axial displacement everywhere along the top, including
at the node on the axis; a load lumped at the node radius would leave the axis
node unloaded and bend the stress field near the axis.

`area()` in `area.cc` applies the ring factor to the plane weight of each side
node, using the consistent radius

```
r_eff,i = integral( N_i r ds ) / integral( N_i ds )
```

of that node (`axisym_side_radius()` in `area.cc`, four point Gauss quadrature
on the side nodes). On `-quad4` and `-quad9` sides this is the consistent ring
integral. On `-tria3` and `-tria6` sides the node radius is used instead; on a
straight tria6 side the consistent radius equals the node radius. In a 1D
`-bar2` model the side is the end node: the load acts directly on the end node
and is multiplied by `2 pi r` of that node.

No record switches this on: it follows from `group_axisymmetric -yes` for every
2D axisymmetric group.

## Syntax

None. This is not an input record and has no syntax of its own: the ring
integration is used by every edge load on a 2D group with
`group_axisymmetric -yes`.

```
group_axisymmetric <group> -yes
```

The records whose edge integrals run through `area()` in `area.cc` are
`force_element_edge`, `force_element_edge_normal`,
`force_element_edge_projected`, `force_element_edge_water`,
`condif_convection`, `condif_radiation`, `condif_heat_edge_normal`,
`condif_convection_edge_normal`, `condif_radiation_edge_normal`,
`groundflow_flux_edge_normal` and `support_edge_normal`. The short spellings
`force_edge`, `force_edge_normal`, `force_edge_water` and `force_edge_projected`
are accepted as well.

## Parameters

`axisymmetric_edge_load` has no parameters. What the ring factor does depends on
the group and the element type:

| Input | Effect on the edge load |
|---|---|
| `group_axisymmetric <group> -yes` | Multiplies the side node weight by `2 pi r_eff,i`. Without it, or with `-no`, the plane weight is used. |
| `group_axisymmetric <group> -yes` in 1D (`-bar2`) | The end node weight is `2 pi r` of that node. |
| `-quad4`, `-quad9` sides | Consistent radius `integral(N_i r ds)/integral(N_i ds)` per side node. |
| `-tria3`, `-tria6` sides | Node radius `r_i` per side node. |
| `number_of_space_dimensions 3` | No ring factor: the group is a 3D solid. |

## Example

A cylinder of radius 1 and height 1 with a 2 x 2 mesh of `-quad4` elements,
Young's modulus 1000 and Poisson's ratio 0. The bottom is held in y, the axis
(x = 0) in x, and a uniform pressure 1 acts on the top edge with `force_edge
-1`:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 0.5 0.
node 3 1. 0.
node 4 0. 0.5
node 5 0.5 0.5
node 6 1. 0.5
node 7 0. 1.
node 8 0.5 1.
node 9 1. 1.
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
geometry_line 1 0. 1. 1. 1. 1.e-4
geometry_line 2 0. 0. 1. 0. 1.e-4
geometry_line 3 0. 0. 0. 1. 1.e-4
bounda_dof 1 -geometry_line 2 -vely
bounda_time 1 0. 0. 1. 0.
bounda_dof 2 -geometry_line 3 -velx
bounda_time 2 0. 0. 1. 0.
force_edge 0 0. -1.
force_edge_geometry 0 -geometry_line 1
force_edge_time 0 0. 1. 1. 1.
control_timestep 1 1. 1.
target_item 0 -node_dof 7 -disy
target_value 0 -1.e-3 1.e-9
target_item 1 -node_dof 8 -disy
target_value 1 -1.e-3 1.e-9
target_item 2 -node_dof 9 -disy
target_value 2 -1.e-3 1.e-9
end_data
```

All three top nodes reach `disy` -0.001, including node 7 on the axis (x = 0):
the ring load gives the uniform axial stress -1 over the whole top, and the
targets confirm the uniform field.

## Notes

- The load is the consistent ring integral of the shape function; the total
  resultant on a side equals the pressure times the annular area.
- Triangular sides (`-tria3`) keep the load lumped at the node radius, which is
  less accurate near the axis; use quadrilaterals for axisymmetric edge loads.
- The same factor acts on edge convection, radiation, heat flux, groundflow
  flux and water pressure, because they are integrated by the same routine.

## Differences with the Professional version

None known.

## See also

- [force_edge_projected](force_edge_projected.md)
- [force_edge_diagram](force_edge_diagram.md)
- [bounda_dof](bounda_dof.md)
