# group_materi_plasti_mohr_coul_direct_hardening_softening

Hardening and softening Mohr-Coulomb plasticity with the four angles in degrees.

**Status:** complete

## Description

`group_materi_plasti_mohr_coul_direct_hardening_softening` is the degree-based form of the
hardening-softening Mohr-Coulomb law. Its seven values have the same order and meaning as those
of
[group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md),
except that the friction and dilatancy angles `phi_0`, `phi_flow_0`, `phi_1` and `phi_flow_1`
are given in degrees. The angles of the non-direct record are in radians.

Although the name contains `direct`, this record is not a direct stress cut-off. `plasti.cc`
`mohr_coul_hs_data()` reads this record into the same incremental Mohr-Coulomb yield and flow
surface as the non-direct record; the code converts the four angles with `PIRAD/180`. The
surface is

```
f = 0.5 (sig1 - sig3) + 0.5 (sig1 + sig3) sin(phi) - c cos(phi)
```

with `sig1` the largest and `sig3` the smallest principal stress. The cohesion `c`, the friction
angle `phi` and the flow angle `phi_flow` vary linearly with the hardening variable from their
`_0` values at zero to their `_1` values at `kappa_shear_crit`; above that value the final
values are kept. Hardening is obtained when the final values are larger, softening when they
are smaller.

The hardening variable is the shear plastic strain dof `kapsh` when
[materi_plasti_kappa_shear](materi_plasti_kappa_shear.md) is declared, otherwise `kappa` when
[materi_plasti_kappa](materi_plasti_kappa.md) is declared. Without either declaration the law
reads zero and keeps the initial values. The standard plastic driver accumulates the variable.
The yield and flow values are read from the previous global iteration at the integration point;
with converged global iterations this is the end-of-step value.

The edge and apex returns of the classic law also apply here, with `c`, `phi` and `phi_flow` at
the current hardening variable: two equal principal stresses stay equal and tension beyond the
surface ends at the apex `c cot(phi)`.

## Syntax

```
group_materi_plasti_mohr_coul_direct_hardening_softening index phi_0 c_0 phi_flow_0 phi_1 c_1 phi_flow_1 kappa_shear_crit
```

The record has seven floating-point values after the integer element-group index. The angles
are in degrees, `c` is in stress units and `kappa_shear_crit` is a shear plastic strain.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `phi_0` | Friction angle of the yield surface at zero hardening variable, in degrees. |
| `c_0` | Cohesion at zero hardening variable. |
| `phi_flow_0` | Dilatancy angle of the flow rule at zero hardening variable, in degrees. |
| `phi_1` | Friction angle at `kappa_shear_crit`, in degrees. |
| `c_1` | Cohesion at `kappa_shear_crit`. |
| `phi_flow_1` | Dilatancy angle of the flow rule at `kappa_shear_crit`, in degrees. |
| `kappa_shear_crit` | Hardening variable at which the final values are reached. |

## Example

One quad4 in vertical compression with `E = 7000`, `poisson = 0.2` and a direct
hardening-softening record whose angles are the degrees equivalents of the radians values of
the non-direct validation input `mohr_coul_hs_flow_kapsh1.dat`. The targets are the same final
vertical stress `sigyy` and shear plastic strain `kapsh` at node 4.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa_shear
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -vely
bounda_dof 2 -ra 3 4 -ra -vely
bounda_time 2 0. -0.01 1.e10 -0.01
group_type 0 -materi
group_materi_elasti_young 0 7.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
group_materi_plasti_mohr_coul_direct_hardening_softening 0 28.6478897565 10 5.72957795131 17.1887338539 2 2.86478897565 0.01
control_timestep 10 0.1 1.
control_timestep_iterations 10 40
target_item 0 -node_dof 4 -sigyy
target_value 0 -5.53282 1.e-3
target_item 1 -node_dof 4 -kapsh
target_value 1 9.9525e-3 1.e-6
end_data
```

## Output

The plastic strain is stored in `materi_strain_plasti`. The hardening variable is the `kapsh`
dof with `materi_plasti_kappa_shear`, or the `kap` dof with `materi_plasti_kappa`.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as seven `DOUBLE_PRECISION`
  values of class `MATERI` that require `GROUP_TYPE`. `plasti.cc` `mohr_coul_hs_data()` reads
  the non-direct record first and this record when the non-direct one is absent; in that case
  it converts values `0`, `2`, `3` and `5` (`phi_0`, `phi_flow_0`, `phi_1`, `phi_flow_1`)
  from degrees to radians. `plasti_rule()` and the edge and apex return in `stress.cc`
  `mohr_coul_law_data()` use the same function.
- The interpolation is linear in `ratio = kappa / kappa_shear_crit`, clamped to `[0, 1]`;
  `kappa_shear_crit <= 0` leaves `ratio = 1` and the final values. The wall reduction of
  [group_materi_plasti_bounda](group_materi_plasti_bounda.md) multiplies `phi`, `phi_flow` and
  `c` by the wall factor.
- Use several small time steps and enough equilibrium iterations
  (`control_timestep_iterations`) so that the hardening variable converges and the surface does
  not move faster than the return in one step.
- Validation input: `mohr_coul_hs_near_edge_direct1.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

- [Edge and tensile apex return of the hardening-softening law](../DIVERGENCES-PROFESSIONAL.md):
  this program uses the edge and apex return of the classic law with the parameters at the
  current hardening variable; the reference Professional binary is off the analytic answer and
  depends on the number of steps near an edge and at the apex.
- [Hardening variable when `materi_plasti_kappa_shear` is not declared](../DIVERGENCES-PROFESSIONAL.md):
  this program falls back to `kappa` of `materi_plasti_kappa`; the reference Professional
  binary stops with `materi_plasti_kappa_shear should be initialised`.

## See also

- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [materi_plasti_kappa_shear](materi_plasti_kappa_shear.md)
- [materi_plasti_kappa](materi_plasti_kappa.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)

## History

The degree-based record was added for the dam building case and uses the edge and apex return
of the classic hardening-softening law since December 2026.
