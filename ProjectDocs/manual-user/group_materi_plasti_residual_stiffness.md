# group_materi_plasti_residual_stiffness

Fraction of the elastic shear stiffness used in the material matrix of plastic points.

**Status:** complete

## Description

`group_materi_plasti_residual_stiffness` sets the stiffness that a plastic integration point
uses in the material matrix of the equilibrium iterations. The value `factor` is the part of
the original shear stiffness that is kept in a plastic point; the volumetric part of the
stiffness is kept unchanged. Without the record the factor is `1`, the full elastic stiffness.

Only the material matrix changes; the stresses are still computed by the plasticity law. A
converged calculation therefore gives the same result with or without the record. A factor
below `1` brings the matrix of a yielding point closer to its softer response, which can reduce
the number of equilibrium iterations or give a better state when a step ends without
convergence. Very small factors make the matrix ill-conditioned.

A point counts as plastic when its yield test started plastic iterations in the current stress
update, or when a direct cut-off
([group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)) changed its
stress and produced a plastic strain. Hypoplastic points and laws without a yield test never
count as plastic.

## Syntax

```
group_materi_plasti_residual_stiffness index factor
```

The record has one floating-point value after the integer element-group index. `factor` must be
larger than zero; a value of zero or less stops the run with
`Error: group_materi_plasti_residual_stiffness must be larger than 0.`

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `factor` | Part of the original shear stiffness kept in plastic points; larger than `0`. Default `1` when the record is absent. |

## Example

One quad4 under vertical compression with Mohr-Coulomb plasticity and factor `0.1`. With 50
equilibrium iterations the converged state is the same as without the record; the targets check
the displacement `disx` and the vertical stress `sigyy` at node 4.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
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
group_materi_plasti_mohr_coul 0 0.5 1. 0.
group_materi_plasti_residual_stiffness 0 0.1
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.02 100 -0.02
control_timestep 0 0.1 1.
control_timestep_iterations 0 50
target_item 0 -node_dof 4 -disx
target_value 0 0.0182467717 1.e-8
target_item 1 -node_dof 4 -sigyy
target_value 1 -3.37159283 1.e-6
end_data
```

## Output

No output record of its own; the factor changes only the material stiffness matrix of plastic
points, not the stress update.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as one `DOUBLE_PRECISION` value
  of class `MATERI` that requires `GROUP_TYPE`. `stress.cc` `set_stress()` reads the factor
  with `get_group_data()` and stops when it is `0` or less.
- With `C = Cmem + Cuser + Chyper + Chypo` and `S = C_mmnn`, the volumetric part is
  `V_ijkl = delta_ij delta_kl S / 9`. A plastic point receives `C' = V + factor (C - V)` in
  `ddsdde`; the compressibility term of `group_materi_elasti_compressibility` is volumetric and
  is not scaled.
- "Plastic" is decided per integration point from the current stress update; a point of a
  hypoplasticity group is not plastic for this record.
- Validation inputs: `group_materi_plasti_residual_stiffness1.dat` to
  `group_materi_plasti_residual_stiffness3.dat` and `_error1.dat` in
  `validation-suite/test-2026/`.

## Differences with the Professional version

- [The record has no effect in the reference Professional binary](../DIVERGENCES-PROFESSIONAL.md):
  this program applies the factor to the material matrix of plastic points as the manual
  describes, so an unconverged step differs; the reference Professional binary accepts the
  record without a measurable effect and also accepts a factor of zero, while this program
  stops on a factor of zero or less.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [control_timestep](control_timestep.md)

## History

The record was implemented following the manual and the project decision to keep the material
matrix reduction; the reference Professional behaviour is recorded as a divergence.
