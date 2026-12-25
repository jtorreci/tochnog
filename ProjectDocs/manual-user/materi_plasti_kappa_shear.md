# materi_plasti_kappa_shear

Initialization record that adds the accumulated deviatoric plastic strain, kapsh, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_kappa_shear` is an initialization record. It adds one
scalar dof, named `kapsh`, to the `node_dof` records. The dof holds the
accumulated size of the deviatoric part of the plastic strain,

```
kappa_shear = integral of sqrt(0.5 dev(eps_p)/dt : dev(eps_p)/dt) dt
```

The volumetric part of the plastic strain does not enter, so the dof
differs from the total `kap` of
[materi_plasti_kappa](materi_plasti_kappa.md) whenever the plastic flow
dilates or contracts. For an isochoric law such as von Mises the two
dofs are equal.

The dof is the hardening variable of the Mohr-Coulomb hardening and
softening family: `group_materi_plasti_mohr_coul_hardening_softening`
and `group_materi_plasti_mohr_coul_direct_hardening_softening` scale
their cohesion and friction angles linearly with `kapsh` up to
`kappa_shear_crit`. When this record is declared, the law reads `kapsh`;
only if it is absent does the law fall back to the total `kap`.

Like the other plastic state variables, `kapsh` is kept per integration
point. The nodal value in the output is the recovered weighted average
of the adjacent integration points with the same weights as the strain
tensors; the constitutive update always uses the integration-point
value. The dof can be reset (for example when a construction layer is
activated) and reported as `kapsh` in `target_item`, `post_point_dof`,
plot filters and control resets.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_kappa_shear
end_initia
```

The record takes no index and no value; it adds one scalar dof.

## Parameters

| Parameter | Meaning |
|---|---|
| `kapsh` | Accumulated size of the deviatoric plastic strain at the material point (dof name). |

## Example

One membrane quad4 with a Mohr-Coulomb hardening-softening law that has
a dilatancy angle of 0.2 rad, pushed down for one step; the volumetric
plastic flow makes `kapsh` smaller than the total `kap`:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
materi_plasti_kappa_shear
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
group_materi_plasti_mohr_coul_hardening_softening 0 0.5 1. 0.2 0.5 1. 0.2 0.01
control_timestep 10 0.1 0.1
target_item 0 -node_dof 4 -kapsh
target_value 0 0.0119561 1.e-6
target_item 1 -node_dof 4 -kap
target_value 1 0.0121104 1.e-6
end_data
```

At node 4 the shear measure `kapsh` is 0.0119561 while the total `kap`
is 0.0121104.

## Notes

- The record is read directly by the Mohr-Coulomb hardening-softening
  law (`mohr_coul_hs_data()` in `plasti.cc`); the total `kap` is used
  only when the shear dof has not been declared.
- The update of the dof is `new_kapsh = old_kapsh + sqrt(0.5 dev_epp :
  dev_epp)` with the deviatoric part of the plastic strain increment.
- Within a time step the law uses the value of the previous global
  iteration at the integration point, as in the Professional.
- `group_materi_plasti_mohr_coul_hardening_softening` keeps working
  without `materi_plasti_kappa`, and also without this record (see the
  differences below). `materi_stress` and `materi_strain_plasti` are
  needed for the plastic strain increment to exist.

## Differences with the Professional version

- When
  `group_materi_plasti_mohr_coul_hardening_softening` runs without
  `materi_plasti_kappa_shear`, the GNU uses `kap` as the hardening
  variable, while the Professional stops with
  `materi_plasti_kappa_shear should be initialised` (row
  `MC-HS-KAPPA-FALLBACK` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- Near an edge or at the tensile apex of the Mohr-Coulomb surface the
  hardening-softening law returns to the analytic corner state while
  the Professional drifts off it (row `MC-HS-EDGE-APEX`).

## See also

- [materi_plasti_kappa](materi_plasti_kappa.md)
- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- [group_materi_plasti_mohr_coul_direct_hardening_softening](group_materi_plasti_mohr_coul_direct_hardening_softening.md)
- [materi_history_variable](materi_history_variable.md)

## History

- 2026-10-12: `kapsh` kept per integration point (feature C68).
- 2026-11-28: the Mohr-Coulomb hardening-softening law reads the
  end-of-step `kapsh` (C68c closed); the fallback to `kap` recorded as
  GNU extension `MC-HS-KAPPA-FALLBACK`.
- Tests: `test-2026/kappa_shear_ip_state1`, `mohr_coul_hs_flow_kapsh1`,
  `mohr_coul_hs_edge1`, `mohr_coul_hs_apex1`,
  `mohr_coul_hs_global_iterations1`, `test-2014/mmchs_soft`.
