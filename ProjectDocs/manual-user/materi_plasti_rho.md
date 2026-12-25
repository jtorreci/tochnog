# materi_plasti_rho

Initialization record that adds the back-stress tensor of the kinematic hardening plasticity laws to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_rho` is an initialization record. It adds a symmetric
second-order tensor dof to the `node_dof` records, with the six
components

```
rhoxx  rhoxy  rhoxz  rhoyy  rhoyz  rhozz
```

The tensor is the back stress of the plasticity model: the yield
function is evaluated on the shifted stress `sigma - rho`, so a plastic
flow moves the yield surface in stress space instead of expanding it.
The tensor grows with the plastic strain increment of the step,

```
inc_rho = H * inc_epp
```

where `H` is the kinematic hardening modulus.

The record is the state variable of
`group_materi_plasti_kinematic_hardening`, which requires it together
with `materi_stress` and `materi_strain_plasti`. The tensor is kept per
integration point; the nodal values in the output are the recovered
weighted average of the adjacent integration points with the same
weights as the strain tensors, and the constitutive update always uses
the integration-point value.

The components are reported and reset under their own names, for
example `-rhoyy` in `target_item`, `post_point_dof` and control resets.

## Syntax

```
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_rho
end_initia
```

The record takes no index and no value; it adds the six components of
the tensor dof.

## Parameters

| Parameter | Meaning |
|---|---|
| `rhoxx` `rhoxy` `rhoxz` `rhoyy` `rhoyz` `rhozz` | Components of the back-stress tensor at the material point (dof names). |

## Example

One membrane quad4 of a von Mises material with a kinematic hardening
modulus of 2000, pushed down for one step:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_rho
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 -velx -vely
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 2 -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 3 -vely
bounda_time 2 0. -0.1 1.e10 -0.1
bounda_dof 3 4 -vely
bounda_time 3 0. -0.1 1.e10 -0.1
group_type 0 -materi
group_materi_elasti_young 0 7.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
group_materi_membrane 0 -yes
group_materi_plasti_vonmises 0 24.3
group_materi_plasti_kinematic_hardening 0 2000.
control_timestep 10 0.1 0.1
target_item 0 -node_dof 4 -rhoyy
target_value 0 -9.05606 1.e-4
end_data
```

At node 4 the back stress in the loading direction is `rhoyy` =
-9.05606.

## Notes

- The tensor is updated inside the plasticity return of each step; a
  step without plastic flow leaves it unchanged.
- The nodal value in the output is the recovered weighted average of the
  integration points of the adjacent elements; the model always uses the
  value of the integration point.
- `group_materi_plasti_kinematic_hardening` takes the modulus `H`, the
  factor between the plastic strain increment and the back stress
  increment. Without this record the group fails its data check.
- The classical yield laws (`group_materi_plasti_vonmises` and the
  other yield surfaces) are evaluated on `sigma - rho` when the record
  is declared; they can be combined with the kinematic hardening group.

## Differences with the Professional version

No known differences.

## See also

- [materi_plasti_kappa](materi_plasti_kappa.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2026-10-12: the back stress is kept per integration point (feature
  C68); before, the averaging over the elements of the node changed the
  reactions by up to 11 %.
- Tests: `test-2026/rho_ip_state1`.
