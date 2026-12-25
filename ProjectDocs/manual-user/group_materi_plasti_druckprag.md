# group_materi_plasti_druckprag

Drucker-Prager cone plasticity with a separate dilatancy angle.

**Status:** complete

## Description

`group_materi_plasti_druckprag` adds a Drucker-Prager yield surface to an element group. The surface
is a smooth cone around the hydrostatic axis, so it is used for soils, rock and concrete where a
pressure-dependent shear strength is wanted without the corners of a Mohr-Coulomb pyramid.
`group_materi_plasti_druck_prag` is accepted as an alias in `database.cc` `db_number()`.

With stresses positive in tension, the mean stress `sigm = (sigxx + sigyy + sigzz) / 3`, the
equivalent stress `sig_eq = sqrt(s_ij s_ij / 2)`, the friction angle `phi` in radians and the cohesion
`c`, the yield function is

```
alpha = 2 sin(phi) / ((3 - sin(phi)) sqrt(3))
K     = 6 c cos(phi) / ((3 - sin(phi)) sqrt(3))
f     = 3 alpha sigm + sig_eq - K
```

The plastic potential has the same shape with `phi_flow` in place of `phi`; `alpha_flow` and
`K_flow` use `phi_flow` and the same `c`. In triaxial compression the cone matches the Mohr-Coulomb
strength for the same `phi` and `c`.

The cone closes at a tensile apex where all three normal stresses equal `c / tan(phi)`. For a
nonzero friction angle the return to that apex is part of `stress.cc` `druckprag_apex_dir()`, except
with Lade elasticity or a membrane group where the apex is not used. A lower tensile strength can be
imposed with [group_materi_plasti_tension](group_materi_plasti_tension.md).

## Syntax

```
group_materi_plasti_druckprag index phi c phi_flow

group_materi_plasti_druckprag_tensionlimit 0 -yes|-no
group_materi_plasti_druckprag_tensioncutoff 0 -yes|-no
```

The main record has three floating-point values after the integer element-group index. The two
option records are integer switches read at index `0`; they apply to every group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `phi` | Friction angle in radians. |
| `c` | Cohesion in stress units. |
| `phi_flow` | Dilatancy angle of the flow rule in radians. |
| `_tensionlimit` | `-yes` replaces the cone by `sig_eq - K` when the mean stress is tensile (`sigm > 0`); default `-no`. |
| `_tensioncutoff` | `-yes` selects the explicit apex branch of `plasti_rule()`; default `-no` (the exact apex return in `stress.cc` is used). |

The main record has no default values. Both option switches are GNU additions and default to `-no`.
When the element group is on a wall marked by [group_materi_plasti_bounda](group_materi_plasti_bounda.md),
`phi`, `phi_flow` and `c` are multiplied by the wall factor in `plasti_rule()` and
`druckprag_law_data()`.

## Example

One hex8 is stretched in the three space directions with `E = 1000`, `poisson = 0.2`, `phi = 0.5`,
`c = 0.6` and `phi_flow = 0.25`. The trial stress passes the apex `c / tan(phi) = 1.0982926`; the
target checks that all three normal stresses end at that value in the apex return.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1 0. 0. 0.
node 2 1. 0. 0.
node 3 0. 1. 0.
node 4 1. 1. 0.
node 5 0. 0. 1.
node 6 1. 0. 1.
node 7 0. 1. 1.
node 8 1. 1. 1.
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.2
group_materi_plasti_druckprag 0 0.5 0.6 0.25
bounda_dof 0 -ra 1 3 5 7 -ra -velx
bounda_time 0 0. 0.0 100. 0.0
bounda_dof 1 -ra 2 4 6 8 -ra -velx
bounda_time 1 0. 0.002 100. 0.002
bounda_dof 2 -ra 1 2 5 6 -ra -vely
bounda_time 2 0. 0.0 100. 0.0
bounda_dof 3 -ra 3 4 7 8 -ra -vely
bounda_time 3 0. 0.002 100. 0.002
bounda_dof 4 -ra 1 2 3 4 -ra -velz
bounda_time 4 0. 0.0 100. 0.0
bounda_dof 5 -ra 5 6 7 8 -ra -velz
bounda_time 5 0. 0.002 100. 0.002
control_timestep 20 0.1 1.
control_timestep_iterations 20 10
target_item 0 -node_dof 1 -sigxx
target_value 0 1.0982926 1.e-5
end_data
```

## Output

The plastic strain is stored in `materi_strain_plasti`. The optional record
`materi_strain_plasti_druckprag` stores the part of the plastic strain produced by this law in its own
dof; see [materi_strain_plasti_druckprag](materi_strain_plasti_druckprag.md).

## Notes

- `db_records.cc` `db_records_initialize()` defines the three-value floating-point record and the two
  integer option records. `plasti.cc` `plasti_rule()` reads the main values as `phi = plasti_data[0]`,
  `c = plasti_data[1]` and `phi_flow = plasti_data[2]`. `stress.cc` `druckprag_law_data()` reads the
  same order for the corner and apex returns.
- `check.cc` `check()` requires `materi_stress` and `materi_strain_plasti` in the initialization
  part. `plasti_rule()` applies the apex branch only when `phi > 0`; with `phi = 0` the cone has no
  apex.
- `stress.cc` `druckprag_apex_dir()` returns the stress along the elasticity-weighted direction to
  `c / tan(phi)`. It is not called with `group_materi_elasti_lade`, and the apex return is not used
  with `group_materi_membrane -yes` (the joint corner return of the other laws does apply there).
  With hyperelasticity the apex is reached only approximately;
  use small time steps. With `group_materi_plasti_kinematic_hardening` (the `materi_plasti_rho`
  state) the apex can be missed by
  a few percent of `c` without a warning.
- With several laws in the same group (Drucker-Prager together with
  [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md) or
  [group_materi_plasti_tension](group_materi_plasti_tension.md)), `stress.cc`
  `multi_surface_dir()` computes a joint return to all active surfaces, solving the corner systems
  with `corner_linear_solve()`.
- `_tensionlimit -yes` uses `sig_eq - K` (yield) and `sig_eq - K_flow` (flow) for positive mean
  stress and disables the apex return. `_tensioncutoff -yes` enables the apex formula in
  `plasti_rule()`; leave it out unless an old input needs it.
- Validation inputs include `druckprag_apex1.dat`, `druckprag_apex2.dat`,
  `druckprag_tension_apex1.dat`, `druckprag_tensionlimit1.dat`, `druckprag_corner_tension1.dat` and
  `druckprag_membrane1.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

- [Return beyond the tensile apex](../DIVERGENCES-PROFESSIONAL.md) (`DRUCKPRAG-APEX`): this program
  returns to the apex `c / tan(phi)` for any strain ratio and step count. The reference Professional
  binary can end outside the cone and its result depends on the number of steps.
- [Joint return with Mohr-Coulomb or tension in one group](../DIVERGENCES-PROFESSIONAL.md)
  (`DRUCKPRAG-CORNER`): this program returns to all active surfaces at a corner. The reference
  Professional binary returns to one surface at a time and its result depends on the step size.
- [Plane-stress corner with a membrane group](../DIVERGENCES-PROFESSIONAL.md) (`MEMBRANE-CORNER`):
  this program returns to the analytic plane-stress corner; the reference Professional binary
  differs when two surfaces are active.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [group_materi_membrane](group_materi_membrane.md)
- [materi_strain_plasti_druckprag](materi_strain_plasti_druckprag.md)

## History

The exact apex return and the joint corner return with Mohr-Coulomb and tension were added in
December 2026; earlier versions could stay off the surface beyond the apex and at a corner.
