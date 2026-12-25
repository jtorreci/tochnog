# materi_plasti_cap1_history

Initialization record that adds the scalar hardening variable of the cap1 plasticity models, the cap position, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_cap1_history` adds one scalar history dof to the
`node_dof` records for an element group with `group_materi_plasti_cap1`.
The dof is named `c1his` and holds the position `pc` of the cap along
the pressure axis: the yield surface of the law is

```
f = q*q/(M*M) + p_star*(p_star - pc_star)
```

with `p_star = p + c*cot(phi)` and `pc_star = pc + c*cot(phi)`. The
value stored in the dof is `-pc`, so it is never positive, in the sign
convention of the stresses (compression negative). The initial value
is read sign-insensitively: 100 and -100 start the calculation from
`pc = 100`.

The cap moves during plastic compression and stands still otherwise.
The increment of a step uses the volumetric part of the cap plastic
strain, `deps_p_cv = -trace(inc_epp)` clamped at 0:

```
new_pc = old_pc + deps_p_cv * K_ref/(lambda_star/kappa_star - 1)
         * ((old_pc + c*cot(phi))/p_ref)^m
```

so unloading and dilation never lower `pc`.

`group_materi_plasti_cap1` requires this record, `materi_stress` and
`materi_strain_plasti`. Give the initial value in the `node_dof` record
of the nodes, together with the initial stresses, and switch
`global_element_dof_from_node_dof -yes` so that the element starts from
it.

## Syntax

```
materi_velocity
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_cap1_history
end_initia
```

The record takes no index and no value; it adds one scalar dof.

The initial value is given in the `node_dof` records. The dofs keep
their order of declaration in the initialization part, and with
`derivatives` every dof occupies `2 + ndim` slots, so the record holds
one value per unknown slot:

```
node_dof -ra 1 2 3 4 5 6 7 8 -ra  0 0 0 ... 100
```

The last value of a 3D model without `derivatives` is the `c1his`
slot; the values before it belong to velocity, stress and the two
strain records.

## Parameters

| Parameter | Meaning |
|---|---|
| `c1his` | Cap position of the material point, stored as `-pc` (dof name). |

The other records of the model are those of the cap1 elasticity and
plasticity, for example `group_materi_plasti_cap1` with its eight
parameters `index phi c M lambda_star kappa_star K_ref p_ref m`.

## Example

One hex8 element of `group_materi_plasti_cap1` in isotropic
compression, linear hardening (`m` 0), with the cap initially at
`pc = 100`:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_cap1_history
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 1 0
node 4 1 1 0
node 5 0 0 1
node 6 1 0 1
node 7 0 1 1
node 8 1 1 1
element 1 -hex8 1 2 3 4 5 6 7 8
bounda_dof 0 -ra 1 3 5 7 -ra -velx
bounda_dof 1 -ra 1 2 5 6 -ra -vely
bounda_dof 2 -ra 1 2 3 4 -ra -velz
bounda_dof 3 -ra 2 4 6 8 -ra -velx
bounda_time 3 0. -0.05 2. -0.05
bounda_dof 4 -ra 3 4 7 8 -ra -vely
bounda_time 4 0. -0.05 2. -0.05
bounda_dof 5 -ra 5 6 7 8 -ra -velz
bounda_time 5 0. -0.05 2. -0.05
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -updated_linear
group_materi_plasti_cap1 0 0.5 10 1.2 0.2 0.02 833.3 100 0
node_dof -ra 1 2 3 4 5 6 7 8 -ra 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 100
global_element_dof_from_node_dof -yes
control_timestep 0 1. 2.
control_timestep_iterations 0 8
target_item 0 -node_dof 8 -sigxx
target_value 0 -114.999 1.e-3
target_item 1 -node_dof 8 -c1his
target_value 1 -114.999 1.e-3
end_data
```

After two steps of compression the normal stress `sigxx` and the stored
cap variable `c1his` are both -114.999: the stress lies on the moved
cap.

## Notes

- The dof is kept per integration point and recovered to the nodes for
  output only; after each step the nodal value is set to `-|c1his|`.
- The data check of `group_materi_plasti_cap1` requires
  `materi_stress`, `materi_strain_plasti` and this record, so a cap1
  group without them stops at the input check.
- At `pc = 0` the cap has no size; give an initial value that reflects
  the preconsolidation of the material.

## Differences with the Professional version

- **Hardening of the cap** (`C68b`, class D): the Professional returns
  the stress to the cap of the start-of-step `c1his` and updates the cap
  afterwards, so after a plastic step the stress lies inside the cap and
  the answer depends on the time step. The GNU hardens with the cap of
  the current step, so the stress stays on the cap and the result does
  not depend on the time step. On the example above the Professional
  gives -203.746 for a step of 1, -213.871 for 0.1 and -214.883 for
  0.01, against the analytic -214.996 of the GNU for every step. See the
  `C68b` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_plasti_cap1](group_materi_plasti_cap1.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2026-10-12: `c1his` kept per integration point.
- 2026-11-28: name and sign aligned with the Professional (`c1his <= 0`,
  initial value read sign-insensitively); class D decision on `C68b`
  (BACKLOG `C68b`).
- Tests: `test-2026/cap1_c1his_analytic1`, `test-2026/cap1_c1his_negative1`.
