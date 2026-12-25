# group_materi_plasti_mohr_coul_hardening_softening

Mohr-Coulomb plasticity with linear hardening or softening of cohesion and friction angles.

**Status:** complete

## Description

`group_materi_plasti_mohr_coul_hardening_softening` is the hardening and softening form of the
classic Mohr-Coulomb law. The yield surface is the classic surface, with `sig1` the largest and
`sig3` the smallest principal stress (tension positive):

```
f = 0.5 (sig1 - sig3) + 0.5 (sig1 + sig3) sin(phi) - c cos(phi)
```

The cohesion `c`, the friction angle `phi` of the yield surface and the dilatancy angle
`phi_flow` of the flow rule vary linearly with the hardening variable. At zero they have the
`_0` values; at `kappa_shear_crit` they have the `_1` values; above that value the final values
are kept. The interpolation ratio is `kappa / kappa_shear_crit`, clamped to `[0, 1]`. Hardening
is obtained when the final strength values are larger than the initial ones; softening when
they are smaller. The angles are in radians.

The hardening variable is the shear plastic strain dof `kapsh` when
[materi_plasti_kappa_shear](materi_plasti_kappa_shear.md) is declared, otherwise `kappa` when
[materi_plasti_kappa](materi_plasti_kappa.md) is declared. Without either declaration the law
reads zero and keeps the initial values. The standard plastic driver accumulates the total
plastic strain `kappa` as `sqrt(0.5 depsp:depsp)` and the shear plastic strain `kapsh` as
`sqrt(0.5 dev(depsp):dev(depsp))`.

The yield and flow values are read from the previous global iteration at the integration point.
With converged global iterations this is the end-of-step value; with few iterations the result
depends on their number. For softening, use several small time steps and enough equilibrium
iterations (`control_timestep_iterations`) so that the hardening variable follows the moving
surface.

The law uses the edge and apex returns of the classic Mohr-Coulomb law with `c`, `phi` and
`phi_flow` at the current hardening variable: two equal principal stresses stay equal and
tension beyond the surface ends at the apex `c cot(phi)`. In a group with a tension cut-off,
the joint return of `stress.cc` `multi_surface_dir()` also applies.

## Syntax

```
group_materi_plasti_mohr_coul_hardening_softening index phi_0 c_0 phi_flow_0 phi_1 c_1 phi_flow_1 kappa_shear_crit
```

The record has seven floating-point values after the integer element-group index. The angles
are in radians, `c` is in stress units and `kappa_shear_crit` is a shear plastic strain.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `phi_0` | Friction angle of the yield surface at zero hardening variable, in radians. |
| `c_0` | Cohesion at zero hardening variable. |
| `phi_flow_0` | Dilatancy angle of the flow rule at zero hardening variable, in radians. |
| `phi_1` | Friction angle at `kappa_shear_crit`, in radians. |
| `c_1` | Cohesion at `kappa_shear_crit`. |
| `phi_flow_1` | Dilatancy angle of the flow rule at `kappa_shear_crit`, in radians. |
| `kappa_shear_crit` | Hardening variable at which the final values are reached. |

## Example

One quad4 in vertical compression with `E = 7000`, `poisson = 0.2`, `materi_plasti_kappa_shear`
declared and the record `0.5 10 0.1 0.3 2 0.05 0.01`. The targets check the final vertical
stress `sigyy` and the shear plastic strain `kapsh` at node 4.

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
group_materi_plasti_mohr_coul_hardening_softening 0 0.5 10 0.1 0.3 2 0.05 0.01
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
  the values and builds `phi`, `c` and `phi_flow`; `plasti.cc` `plasti_rule()` evaluates the
  yield and flow values, and `stress.cc` `mohr_coul_law_data()` reads the same function for the
  edge and apex return. The degree-based record
  `group_materi_plasti_mohr_coul_direct_hardening_softening` feeds the same function.
- `check.cc` `check()` has no explicit requirement for a kappa declaration for this record; a
  declaration of `materi_plasti_kappa_shear` or `materi_plasti_kappa` is needed for the
  hardening variable to accumulate.
- The wall reduction of [group_materi_plasti_bounda](group_materi_plasti_bounda.md) multiplies
  `phi`, `phi_flow` and `c` by the wall factor.
- Validation inputs: `mmchs_soft.dat` in `validation-suite/test-2014/`, and
  `mohr_coul_hs_flow_kapsh1.dat`, `mohr_coul_hs_apex1.dat`, `mohr_coul_hs_apex2.dat`,
  `mohr_coul_hs_edge1.dat`, `mohr_coul_hs_near_edge_direct1.dat`,
  `mohr_coul_hs_global_iterations1.dat`, `mohr_coul_hs_global_iterations2.dat` and
  `tension_corner_mohr_coul_hs1.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

- [Edge and tensile apex return of the hardening-softening law](../DIVERGENCES-PROFESSIONAL.md):
  this program returns to the analytic edge and apex state with the parameters at the current
  hardening variable; the reference Professional binary is off the analytic answer and depends
  on the number of steps near an edge and at the apex.
- [Hardening variable when `materi_plasti_kappa_shear` is not declared](../DIVERGENCES-PROFESSIONAL.md):
  this program falls back to `kappa` of `materi_plasti_kappa`; the reference Professional
  binary stops with `materi_plasti_kappa_shear should be initialised`.

## See also

- [group_materi_plasti_mohr_coul_direct_hardening_softening](group_materi_plasti_mohr_coul_direct_hardening_softening.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [materi_plasti_kappa_shear](materi_plasti_kappa_shear.md)
- [materi_plasti_kappa](materi_plasti_kappa.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)

## History

The hardening-softening law was added for the hardening-softening test `mmchs_soft`; the edge
and apex return of the classic Mohr-Coulomb law followed in December 2026.
