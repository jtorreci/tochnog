# group_materi_plasti_mohr_coul

Classic Mohr-Coulomb plasticity with an independent dilatancy angle.

**Status:** complete

## Description

`group_materi_plasti_mohr_coul` adds a Mohr-Coulomb yield surface to an element group. With
`sig1` the largest and `sig3` the smallest principal stress (tension positive), the friction
angle `phi` in radians and the cohesion `c`, the yield function is

```
f = 0.5 (sig1 - sig3) + 0.5 (sig1 + sig3) sin(phi) - c cos(phi)
```

The flow rule uses the same expression with `phi_flow` in place of `phi`. When `phi_flow`
equals `phi` the flow is associated; `phi_flow = 0` gives no plastic volume change. The law is
used for soils and rocks whose shear strength grows with the confining pressure.

The surface has edges where two principal stresses are equal and a tensile apex where all
three equal `c / tan(phi)`. At an edge the two active planes are returned together with a
two-plane (Koiter) direction, so equal principal stresses stay equal. A trial near an edge
takes the same two-plane return whenever the one-plane return would cross the edge. A trial
beyond the apex returns to the apex. These directions are computed in `stress.cc`
`mohr_coul_edge_dir()`, `mohr_coul_edge_return()` and `mohr_coul_apex_dir()`, with
`mohr_coul_law_data()` and `mohr_coul_principal()` supplying the strength parameters and the
sorted principal stresses. The incremental return mapping itself is the cutting-plane driver
in `stress.cc` `set_stress()`, which asks `plasti.cc` `plasti_rule()` for the yield and flow
values.

The uniaxial tensile strength without a tension cut-off is `2 c cos(phi) / (1 + sin(phi))`.
For hardening or softening of `c` and `phi` with accumulated plastic strain see
[group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md);
for a direct stress cut-off see
[group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md). Add
[group_materi_plasti_tension](group_materi_plasti_tension.md) when the real tensile strength is
below the apex.

## Syntax

```
group_materi_plasti_mohr_coul index phi c phi_flow
```

The stress update needs `materi_stress` in the initialization part; declare
`materi_strain_plasti` to store the plastic strain. `check.cc` `check()` has no explicit
requirement for this record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `phi` | Friction angle of the yield surface in radians. |
| `c` | Cohesion in stress units. |
| `phi_flow` | Dilatancy angle of the flow rule in radians. |

## Example

One quad4 in plane strain under uniaxial tension with `E = 1000`, `poisson = 0`, `phi = 0.5236`
radians (30 degrees), `c = 40` and `phi_flow = 0`. The stress at the post point reaches the
uniaxial tensile strength `2 c cos(phi) / (1 + sin(phi)) = 46.188`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
bounda_dof 0 -ra 1 3 -ra -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -ra 2 4 -ra -velx
bounda_time 1 0. 1. 100. 1.
bounda_dof 2 -ra 1 2 -ra -vely
bounda_time 2 0. 0. 100. 0.
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_plasti_mohr_coul 0 0.5236 40 0.
post_point 1 0.5 0.5
control_timestep 0 0.05 0.5
target_item 0 -post_point_dof 1 -sigxx
target_value 0 46.1879 1.e-3
end_data
```

## Output

The plastic strain is stored in `materi_strain_plasti`. When the dof
`materi_strain_plasti_mohr_coul` is declared, the part of the plastic strain produced by this
law is stored in its own dof as well.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as three `DOUBLE_PRECISION`
  values of class `MATERI` that require `GROUP_TYPE`. `plasti.cc` `plasti_rule()` reads
  `phi = plasti_data[0]`, `c = plasti_data[1]` and `phi_flow = plasti_data[2]`;
  `stress.cc` `mohr_coul_law_data()` reads the same order for the edge and apex returns.
- The yield tolerance in `stress.cc` `plasti_f_tolerance()` is `max(1e-6, 1e-9 |sig|)`. In
  `plasti.cc` `yield_principal_stresses()` the Jacobi rotation is used when two principal
  stresses are within `1e-3` of the largest, which keeps the digits near an edge, apex or
  corner.
- On a wall marked by [group_materi_plasti_bounda](group_materi_plasti_bounda.md) or
  [group_materi_plasti_mpc](group_materi_plasti_mpc.md), `phi`, `phi_flow` and `c` are
  multiplied by the wall factor from `group.cc` `plasti_wall_factor()`.
- The edge return uses the elastic stiffness of the return; with
  [group_materi_elasti_lade](group_materi_elasti_lade.md) and coarse steps the time
  discretisation of the Lade stiffness inside the return shows (use about 40 steps or more for
  the triaxial edge case). With a lagged free normal stress at the vertex the equilibrium
  iterations must converge; raise `control_timestep_iterations` when the result near the
  vertex is not stable.
- In plane stress and in bars (`group_materi_membrane -yes`) the apex is not reached; the
  return goes to the corner of the plane stress surface. See
  [group_materi_membrane](group_materi_membrane.md).
- Validation inputs include `mmc_tension.dat`, `mc_return_exact1.dat` and
  `mc_return_exact2.dat`, `mohr_coul_edge_triaxial1.dat` and `_2.dat`,
  `mohr_coul_near_edge1.dat`, `_2.dat`, `_outer1.dat` and `_outer2.dat`,
  `mohr_coul_apex1.dat` to `_apex3.dat`, `mmc_tension_vertex1.dat` and `_vertex2.dat`, and
  `group_materi_elasti_lade_mohr_coul1.dat`.

## Differences with the Professional version

- [Vertex stress state in uniaxial tension](../DIVERGENCES-PROFESSIONAL.md): with converged
  equilibrium this program gives `sigyy = sigzz = 0` and `eppzz = 0` at the vertex for every
  time step; the reference Professional binary leaves a time-step dependent artefact in
  `sigzz` and `eppzz`.
- [Return to the Mohr-Coulomb face](../DIVERGENCES-PROFESSIONAL.md): away from corners this
  program returns the stress to the face exactly and the answer does not depend on the step
  count under proportional loading; the reference Professional binary rotates the principal
  axes in one step and drifts with more steps.
- [Edge return with Lade elasticity at coarse steps](../DIVERGENCES-PROFESSIONAL.md): with
  linear elasticity the edge state equals the reference binary; with
  [group_materi_elasti_lade](group_materi_elasti_lade.md) the programs agree when the step is
  refined and differ at coarse steps.
- [Tensile apex return](../DIVERGENCES-PROFESSIONAL.md): this program returns to the apex
  `c cot(phi)` for any step count; the reference Professional binary ends off the apex and its
  result depends on the number of steps.
- [Return near an edge](../DIVERGENCES-PROFESSIONAL.md): a trial whose one-plane return would
  cross an edge takes the two-plane return and lands on the analytic edge state for any step
  count; the reference Professional binary drifts off the edge and depends on the step size.

## See also

- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)
- [group_materi_membrane](group_materi_membrane.md)
- [group_materi_elasti_lade](group_materi_elasti_lade.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [materi_strain_plasti_mohr_coul](materi_strain_plasti_mohr_coul.md)

## History

The classic incremental law, the two-plane edge return, the near-edge return and the apex
return were added during 2026; earlier versions could lose the symmetry of two equal principal
stresses at an edge and could end off the apex.
