# post_element_force

Computes the normal force, the shear forces and the bending moments of a cross section.

**Status:** complete

## Description

`post_element_force` computes the section forces from the nodal forces that
the selected elements exert on the section nodes, and writes them to
`post_element_force_result`. Use it to read the force in a pile, a wall or a
beam modelled with continuum elements, or to get the soil force on a pile
shaft or toe.

The cross section must lie on element sides, typically the common side of
two element layers or the boundary of the domain. A plane that cuts through
the middle of elements cannot be used. `post_element_force_calculate()` in
`calcul_force.cc` does the work at each step close; `top()` in `top.cc`
gates it with [post_apply](post_apply.md) and
[control_post_element_force](control_post_element_force.md) before
`step_close()` and once more for a control index without timesteps.

## Syntax

```
post_element_force <index> <n_x> <n_y> <n_z> <s0_x> <s0_y> <s0_z> <s1_x> <s1_y> <s1_z> <mid_x> <mid_y> <mid_z>
post_element_force <index> <n_x> <n_y> <s0_x> <s0_y> <mid_x> <mid_y>
post_element_force <index> <n_x> <mid_x>
post_element_force_geometry <index> <geometry_item> <geometry_index>
post_element_force_group <index> <group_0> <group_1> ...
post_element_force_number <index> <element_0> <element_1> ...
post_element_force_normal <index> -yes
post_element_force_force <index> -yes
post_element_force_inertia <index> -yes
post_element_force_multiply_factor <index> <factor>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_element_force` record and of its selection records and result. |
| `n_x`, `n_y`, `n_z` | Normal direction of the section; the nodal force components along it give `normal_force`. |
| `s0_x`, `s0_y`, `s0_z` | First shear direction, perpendicular to the normal; its components give `shear0_force`. |
| `s1_x`, `s1_y`, `s1_z` | Second shear direction, used in 3D only; its components give `shear1_force`. |
| `mid_x`, `mid_y`, `mid_z` | Exact middle point of the section; the moments use the distance from it. |
| `post_element_force_geometry` | Restricts the section to the nodes on this geometry, taken at their initial location. |
| `post_element_force_group` | Restricts the section to the listed element groups. |
| `post_element_force_number` | Restricts the section to the listed element numbers. |
| `post_element_force_normal -yes` | Restricts the section to the elements on the positive `n` side of the section plane. |
| `post_element_force_force -yes` | 1D: the result is the summed lumped gravity force of the element group, without the elastic term. |
| `post_element_force_inertia -yes` | 1D: the result is the summed lumped inertia force of the element group, without the elastic term. |
| `post_element_force_multiply_factor` | Multiplies the result; default 1. |

The record has twelve values in 3D, six in 2D and two in 1D. Any other
number stops the input in `input.cc` with
`Number of data values expected : <count>` and
`Number of data values found : <count>`.

## Example

One `quad4` element, fixed at the left edge, with a horizontal force of 10 at
the upper right node. The section is the left edge:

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
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx -vely
bounda_dof 1 3 -velx -vely
geometry_line 1 0. 0. 0. 1. 1.e-5
bounda_force 10 4 -velx
bounda_time 10 10.
post_element_force 0 1. 0. 0. 1. 0. 0.5
post_element_force_geometry 0 -geometry_line 1
control_timestep 0 1 1
target_item 0 -post_element_force_result 0 0
target_value 0 10. 1.e-8
target_item 1 -post_element_force_result 0 1
target_value 1 0. 1.e-8
target_item 2 -post_element_force_result 0 2
target_value 2 5. 1.e-8
end_data
```

The database line is `post_element_force_result 0 10 0 5`: normal force 10,
shear 0 and moment 5 (the force at y = 1 is 0.5 above the middle of the
section).

## Output

`post_element_force_result` at the same index:

- 3D: `normal_force shear0_force shear1_force moment0 moment1`.
- 2D: `normal_force shear0_force moment0`.
- 1D: one value, the normal force.

`moment0` sums the normal force components times the distance along
`dir_shear0` from `middle`; `moment1` uses `dir_shear1`.

## Notes

- Without `post_element_force_normal -yes`, elements on both sides of the
  section plane are used when they are present. The result is then the mean
  of the positive-side forces and the negated negative-side forces, so an
  interior section gives the section force and a load on the section nodes is
  split between both sides. With elements on one side only (a boundary
  section) that side gives the result, negated when it is the negative side.
- Continuum elements: `quad4`, `quad9`, `quad16`, `quad6`, `tria3`, `tria6`
  in 2D, and `hex8`, `hex27`, `tet4`, `tet10`, `prism6`, `prism15`,
  `prism18`, `prism12` in 3D. Each element is integrated with its own rule
  and integration-point stresses, so the same cantilever gives the same
  section forces on any mesh. In an axisymmetric group the forces are those
  of the full ring.
- Trusses (`-truss`) and springs (`-spring1`, `-spring2`) with a node on the
  section add their nodal force, so the result is the total force through the
  section. Each one counts on the side of its centroid; a `-spring1` on a
  section node counts on the positive side. Beams (`-beam`) and truss-beams
  (`-truss_beam`) add their end forces and their end moments; the truss part
  of a truss-beam adds its axial force.
- Contact springs (`-contact_spring`, `-contact_spring2`) add their nodal
  force like a `-spring2`; a spring with both nodes on the section adds
  nothing. An element of an interface group counts on its side of the section
  with no force. Two `quad4` joined by an interface 0.2 thick, with the
  section on the lower face, therefore give half the load; restrict the
  section with `post_element_force_group` or `post_element_force_normal` to
  leave the interface side out.
- Any other element stops the run with
  `Error: post_element_force does not support element : <number>`.
- The integration-point stresses come from `element_intpnt_dof`. With
  [global_element_dof_apply](global_element_dof_apply.md) `-no`,
  `pef_intpnt_dof()` reads the integration-point stress store of the element
  loop, so the result is the same as with `-yes`.
- `post_element_force_force -yes` and `post_element_force_inertia -yes` are
  read in the 1D branch only; in 2D and 3D they do not change the result.
  With either switch the 1D branch replaces the elastic section force by the
  lumped gravity or inertia share of the element group, as the Professional
  does.
- In 2D and 3D the results equal the Professional for every continuum
  element type, plane and axisymmetric, at boundary and interior sections
  and with a reversed normal (corpus `force14` and `force15`).

## Differences with the Professional version

- Beams and truss-beams add their end forces and end moments here. The
  Professional adds the end forces but not the end moments, so on a beam
  cantilever with the section on a beam node it gives moment 0 where the
  exact value and the quad4 cantilever give -1. Row `C84-BEAM-MOMENT` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- Contact springs and interface groups are handled as in the Professional,
  but this program also accepts a single-node `-contact_spring`, which adds
  its force at its node; the Professional refuses that element.

## See also

- [control_post_element_force](control_post_element_force.md)
- [post_apply](post_apply.md)
- [global_element_dof_apply](global_element_dof_apply.md)
- [element_intpnt_dof](element_intpnt_dof.md)

## History

2026-10-17: the 6-value 2D record and the 3-value 2D result, and the support
of every continuum element type (row `C84`). 2026-10-19: trusses and springs
in the selection. 2026-11-27: `global_element_dof_apply -no` gives the same
result as `-yes`. 2026-12-01: beams and truss-beams add their end moments
(row `C84-BEAM-MOMENT`); before, the program stopped with an error. 2026-12-06:
contact springs and interface groups accepted, as the Professional (the
former refusals were closed). Before 2026-10-17 the 1D result wrote the
normal force followed by four zeros; it now writes one value.
