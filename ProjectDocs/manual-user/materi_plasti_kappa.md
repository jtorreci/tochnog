# materi_plasti_kappa

Initialization record that adds the size of the accumulated plastic strain, the isotropic hardening variable kap, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_kappa` is an initialization record. It adds one scalar
dof, named `kap`, to the `node_dof` records. The dof holds the
accumulated size of the plastic strain,

```
kappa = integral of sqrt(0.5 d(eps_p)/dt : d(eps_p)/dt) dt
```

which is the standard isotropic hardening variable of the plasticity
laws. The laws use it in two ways: a `dependency_item` with `-kap` and
a `dependency_diagram` makes a yield parameter a function of `kappa`,
and the softening laws read `kap` directly. These are
`group_materi_plasti_mohrcoul_softening`, the Mohr-Coulomb
hardening-softening family when `materi_plasti_kappa_shear` is absent,
`group_materi_plasti_vonmises_nadai` and
`group_materi_failure_plasti_kappa`.

The value is kept per integration point: each point hardens with its
own history. The nodal `kap` in the output is the weighted average of
the adjacent integration points with the same recovery weights as the
strain tensors, and is shown as 0 where that average is negative. The
constitutive update always uses the integration-point value. The nodal
value is output only, except when the mesh is rebuilt
(`control_mesh_new_mesh`), where it is mapped to the new mesh.

The plasticity law that reads the dof needs `materi_stress` and
`materi_strain_plasti`. The dof can be reset and reported under its name
`kap` in `target_item`, `post_point_dof`, plot filters and control
resets.

## Syntax

```
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
end_initia
```

The record takes no index and no value; it adds one scalar dof.

## Parameters

| Parameter | Meaning |
|---|---|
| `kap` | Accumulated size of the plastic strain at the material point (dof name). |

## Example

One membrane quad4 of a von Mises material whose yield stress grows
linearly with `kap` from 24.3 at 0 up to 248.3 at 1, pushed down by a
prescribed vertical velocity for one step of 0.1:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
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
dependency_item 1 -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1 0. 1. 24.3 248.3
control_timestep 10 0.1 0.1
target_item 0 -node_dof 4 -kap
target_value 0 0.00547176 1.e-7
end_data
```

After the step the nodal `kap` at node 4 is 0.00547176; the von Mises
yield stress has grown from 24.3 to about 25.5 along the diagram.

## Notes

- The update of the dof is `new_kappa = old_kappa + sqrt(0.5 inc_epp :
  inc_epp)`, where `inc_epp` is the plastic strain increment of the
  plasticity return of the current step.
- Within a time step the yield and flow rules that depend on `kap` use
  its value from the previous global iteration at the integration
  point, as the Professional does; at convergence this is the
  end-of-step value. The hardening-soil law does not read `kap`: it
  forms its hardening variable from its own plastic strain dof of
  `materi_strain_plasti_hardsoil`, so its result does not depend on the
  number of global iterations.
- The other plastic state dofs (`kapsh`, `c1his`, `rho`, `dam`) are
  integration-point states as well.

## Differences with the Professional version

- No known differences for the dof itself; the nodal recovery is the
  weighted average of the integration-point values clamped at 0, as in
  the Professional.
- When `group_materi_plasti_mohr_coul_hardening_softening` runs without
  `materi_plasti_kappa_shear`, the GNU uses this dof `kap` as the
  hardening variable of the interpolation while the Professional stops
  with `materi_plasti_kappa_shear should be initialised` (row
  `MC-HS-KAPPA-FALLBACK` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also

- [materi_plasti_kappa_shear](materi_plasti_kappa_shear.md)
- [dependency_item](dependency_item.md)
- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- `group_materi_plasti_vonmises_nadai`

## History

- 2026-10-11: `kap` kept per integration point (feature F4 T6f); the
  von Mises plate with a hole (`validation_3`) moved from 1.25 % to
  0.06 % of the maximum displacement of the Professional.
- 2026-11-28: nodal recovery as the Professional (audit `K15`).
- 2026-12-06: `kap` used from the previous global iteration at the
  integration point (BACKLOG `C151`).
- Tests: `test-2026/kappa_ip_state1`, `plasti_kappa_nodal_absolute1`,
  `hardsoil_kappa_iterations1`, `materi_strain_total_kappa1`.
