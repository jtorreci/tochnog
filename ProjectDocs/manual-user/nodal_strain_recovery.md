# nodal_strain_recovery

The nodal values of the strain tensors are recovered from the integration-point strains with the same operator as the nodal stresses.

**Status:** complete

## Description

`materi_strain_total` (`eptxx`, `eptyy`, ...), `materi_strain_elasti` (`epe..`)
and `materi_strain_plasti` (`epp..`) are integration-point quantities that are
also written to the nodes. The nodal value is recovered with the same operator
as the nodal stress:

- per element, the integration-point values are evaluated at the nodes with the
  rule of the element and its integration rule, exactly as for the stress (see
  [nodal_stress_recovery](nodal_stress_recovery.md));
- the node takes the arithmetic mean over the elements that share it.

The operator is therefore the physical linear least-squares fit `1,x,y` (or
`1,x,y,z`) of the integration-point values for the `quad4` 2 x 2, the `quad9`
2 x 2 and 3 x 3, the `hex8`, the `hex27` and the other rules listed on
[nodal_stress_recovery](nodal_stress_recovery.md), the point value for a
1-point rule, the value of its point at the node for the Lobatto rules whose
points sit at the nodes, the corner fit for the Lobatto `-minimal` `quad9` and
`hex27`, and the on-axis shape-function weighted average for an axisymmetric
`quad4` or `quad9` with a node exactly on the symmetry axis.

The strain tensors are the states that follow the stress: a model in which the
strain dofs are declared gives nodal strains consistent with its nodal
stresses. On a clamped edge the recovered `eptyy` is exactly 0, and the shear
strain next to the clamp is not smeared over the adjacent elements.

The element values, the integration-point values and the solution itself do not
depend on the recovery; only the nodal values that are written and reported
change.

## Syntax

No keyword. The recovery applies whenever the strain dofs are declared in the
initialization part (`materi_strain_total`, `materi_strain_elasti`,
`materi_strain_plasti`, `materi_strain_total_...`).

## Parameters

None.

## Example

Two `quad4` elements in a row, the left edge clamped and the right edge pulled
by 1e-3 in x:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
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
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 4 -ra -velx -vely
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 -ra 3 6 -ra -velx
bounda_time 1 0. 0. 1. 1.e-3
control_timestep 0 1. 1.
target_item 0 -node_dof 1 -eptyy
target_value 0 0. 1.e-12
target_item 1 -node_dof 1 -eptxy
target_value 1 6.44824708e-05 1.e-12
target_item 2 -node_dof 2 -eptyy
target_value 2 -2.57929883e-04 1.e-12
end_data
```

The vertical strain `eptyy` of the clamped node 1 is exactly 0, its shear
strain `eptxy` is 6.44824708e-5, and `eptyy` of the interior node 2 is
-2.57929883e-4; all three equal the Professional values.

## Notes

- `group_element_selective_reduced_integration` (the SRI switch of a `quad4`
  or `hex8` group) is the exception to the common operator: an element with
  SRI active keeps the shape-function weight for its strain recovery, because
  its stress recovery mixes the Lagrange extrapolation of the Gauss points
  with the shape-function weight. See
  [group_element_selective_reduced_integration](group_element_selective_reduced_integration.md).
- An element that is born or dies takes the absolute form of the strain
  recovery, as the stress does.
- The same operator covers the rules of the bars and of the `quad16`, the
  Lobatto and `-reduced` rules, `tet4` `-maximal`, `prism15`, `prism6`
  `-minimal` and the `tria6`; the per-element table is on
  [nodal_stress_recovery](nodal_stress_recovery.md).

## Differences with the Professional version

No known differences. The corpus inputs that the Professional runs give its
nodal strains; the remaining changes are round-off of zero fields.

## See also

- [nodal_stress_recovery](nodal_stress_recovery.md)
- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)
- [group_element_selective_reduced_integration](group_element_selective_reduced_integration.md)

## History

- Nodal strain tensors recovered with the stress operator (per-element
  least-squares fit, arithmetic mean over the elements): audit K11,
  2026-10-06. Before, the strain used a shape-function-weighted average
  (`strain_recovery_clamped1`: eptyy(node 1) -8.59766e-5 instead of 0, the
  shear strain near the clamp smeared by a factor 3 in `tslv_part`).
- Physical-coordinate fit for the `quad4` and `quad9` 2 x 2 Gauss rules: F4
  T6f K21, 2026-10-12. 3 x 3 `quad9`, `hex8`, `hex27`, `tet10`, `prism6`: F4
  T6f C70, 2026-10-13.
- Element value for `tria3`, `tria6`, `tet4` and the 1-point `bar2`: F4 T6f,
  2026-10-11.
- Lobatto rules: F4 T6f C79, 2026-10-13. Bars and `quad16`: C67, 2026-10-16.
  `tria6` 7 and 4 points: C66, 2026-10-16. `tet4` `-maximal`, `prism15` and
  `prism6` `-minimal`: C67 remainder and C76, 2026-10-16. `-reduced`: C80,
  2026-10-16.
- Absolute strain recovery at a birth or a death: STRAIN-RECOVERY-BIRTH
  closed, 2026-12-06.
