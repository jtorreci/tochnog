# group_materi_plasti_hypo_strain_isa

ISA extension of the intergranular strain for the von Wolffersdorff hypoplastic law.

**Status:** complete

## Description

`group_materi_plasti_hypo_strain_isa` switches on the intergranular strain anisotropy (ISA)
extension of the intergranular strain for the von Wolffersdorff hypoplastic law (Fuentes and
Triantafyllidis 2015; Poblete et al. 2016; without the cyclic mobility terms of Fuentes et al. 2020).
The intergranular strain `h` moves inside an elastic locus of radius `R/2` around the back strain
`c`:

- inside the locus (`|h - c| < R/2`) the strain changes `h` elastically and the stiffness is
  `m_R L`;
- on the locus, a loading increment moves `h` and `c` with kinematic hardening and the stiffness is
  `m (L + rho^chi N N)`, where `m = m_R + (1 - m_R) y_h` and `y_h = rho^chi <N:de>/|de|`;
- under cyclic loading the accumulated strain `eacc` raises the exponent from `chi_0` to `chi_max`:
  `chi = chi_0 + eacc (chi_max - chi_0)`;
- the accumulated strain grows as `deacc = (Ca / R) (1 - y_h - eacc) |de|`.

The companion parameters come from
[group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md): `R`
is the diameter of the elastic locus in strain space, `m_R` the stiffness factor inside the locus,
`beta_r` the hardening factor `b_h` of the back strain, `chi` the minimum exponent `chi_0`, and
`m_T` and `theta` are not used by the ISA extension.

The implementation is in `hypo.c` `hypo_isa_substep()` and `hypoplas.cc` `hypoplasticity()`. The
metadata comment above the record in `db_records.cc` `db_records_initialize()` still says that the
record is stored as metadata only; that comment is stale, the extension is implemented and active.

## Syntax

```
group_materi_plasti_hypo_strain_isa index chi_max Ca
```

The record has two floating-point values after the integer element-group index. The initialization
part must contain the three state declarations `materi_strain_intergranular`,
`materi_strain_isa_c` and `materi_strain_isa_eacc`, together with the usual hypoplastic
initialization (`materi_stress`, `materi_strain_total`, a velocity formulation,
`materi_plasti_hypo_history` or at least four `materi_history_variables`) and the group law
[group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md). The record is an
option of that law only.

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `chi_max` | Maximum exponent of `rho`, reached for `eacc = 1`. | floating point; no range check |
| `Ca` | Accumulation rate factor of `eacc`. | floating point; no range check |

No default values exist. Without the three state declarations the run stops with
`Error: group_materi_plasti_hypo_strain_isa needs materi_strain_intergranular,
materi_strain_isa_c and materi_strain_isa_eacc.` With any other hypoplastic law, or without
`group_materi_plasti_hypo_wolfersdorff`, it stops with `Error:
group_materi_plasti_hypo_strain_isa is only available with
group_materi_plasti_hypo_wolffersdorff.`

## Example

An axisymmetric quad4 under initial stress `-166.667`, initial void ratio `0.857`, intergranular
strain `h` on the ISA locus (`-8.0829e-5` in the normal directions) and back strain `c = h/2`
(`-4.04145e-5`). The clay sand-like parameters are `phi_c = 33` degrees, `hs = 862600`,
`n = 0.32`, `ec0 = 1.09`, `ed0 = 0.67`, `ei0 = 1.21`, `alpha = 0.21`, `beta = 1.5`; the
intergranular record uses `R = 1.4e-4`, `m_R = 5`, `m_T = 2`, `beta_r = 0.2`, `chi = 7`, `theta = 6`
and the ISA record uses `chi_max = 20`, `Ca = 0.017`. The targets check the axial strain, vertical
stress, accumulated strain and `hyhis7`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_strain_intergranular
materi_strain_isa_c
materi_strain_isa_eacc
materi_plasti_hypo_history
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
geometry_line 0 0. 0. 0. 1. 1.e-5
geometry_line 1 0. 0. 1. 0. 1.e-5
geometry_line 2 0. 1. 1. 1. 1.e-5
geometry_line 3 1. 0. 1. 1. 1.e-5
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 -geometry_line 2 -vely
bounda_time 2 0. -1.e-5 1.e10 -1.e-5
force_edge_geometry 0 -geometry_line 3
force_edge 0 -166.667 0.
group_type 0 -materi
group_axisymmetric 0 -yes
group_integration_points 0 -minimal
group_materi_memory 0 -total_linear
group_materi_plasti_hypo_void_ratio_linear 0 -yes
group_materi_plasti_hypo_wolfersdorff 0 33. 862600. 0.32 1.09 0.67 1.21 0.21 1.5
group_materi_plasti_hypo_intergranularstrain 0 1.4e-4 5.0 2.0 0.2 7. 6.
group_materi_plasti_hypo_strain_isa 0 20. 0.017
post_point 1 1.0 1.0
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -166.667
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 0.857
control_reset_dof 3 -epixx -epiyy -epizz
control_reset_value_constant 3 -8.0829e-5
control_reset_dof 4 -episa_cxx -episa_cyy -episa_czz
control_reset_value_constant 4 -4.04145e-5
control_reset_dof 5 -episa_eacc
control_reset_value_constant 5 0.
control_timestep 20 1. 1.
target_item 0 -post_point_dof 1 -eptxx
target_value 0 1.9634220807e-06 1.e-10
target_item 1 -post_point_dof 1 -sigyy
target_value 1 -167.741050563 1.e-5
target_item 2 -post_point_dof 1 -episa_eacc
target_value 2 7.98093638276e-04 1.e-8
target_item 3 -post_point_dof 1 -hyhis7
target_value 3 0.96912967184 1.e-6
end_data
```

## Output

The state dofs are `epixx` to `epizz` (`materi_strain_intergranular`), the six components
`episa_cxx` to `episa_czz` of the back strain `c` (`materi_strain_isa_c`) and `episa_eacc`
(`materi_strain_isa_eacc`). With `materi_plasti_hypo_history`, `hyhis7` holds `rho` of the last
plastic ISA state; it stays `0` while the step is elastic.

## Notes

- `db_records.cc` `db_records_initialize()` defines two `DOUBLE_PRECISION` values with required
  class `GROUP_TYPE`. `hypoplas.cc` `hypoplasticity()` checks that the von Wolffersdorff law is
  active and that `materi_strain_intergranular`, `materi_strain_isa_c` and
  `materi_strain_isa_eacc` are initialized, reads `chi_max` and `Ca`, copies the old back strain and
  accumulated strain into its ISA state, and writes the new values back to the integration-point
  unknowns.
- `hypo.c` `hypo_isa_substep()` integrates `h`, `c` and `eacc` once per time step over the whole
  strain increment. It uses `nsub = 1, 2, 4, ...` sub-increments (at least `HYPO_ISA_NMIN = 10`, at
  most `HYPO_ISA_NMAX = 1999`), doubles them while the change of `h` or `c` exceeds the relative
  tolerance `HYPO_ISA_TOL = 1e-3` (floor `HYPO_ISA_FLOOR = 1e-9`), projects `c` back onto the
  surface once after the substepping, when the last sub-increment was plastic, and updates `chi`,
  `y_h` and `eacc` `HYPO_ISA_NITER = 1`
  times. The stiffness state of the stress substeps is the end state of the step: `m_R L` when the
  step ended elastic, `m (L + rho^chi N N)` when it ended plastic.
- With `materi_plasti_hypo_substepping -no` the ISA state is integrated in one sub-increment with
  one accumulation update, and the stress is integrated in one substep of the whole time step, as
  the reference scheme; see [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md).
  `materi_plasti_hypo_substepping_order -second` is ignored for ISA.
- `incremental_driver` has no hypoplastic stress update: when `group_materi_plasti_hypo_strain_isa`
  is active, `incremental_driver_run()` in `incremental.cc` writes a syntax-only result file and
  performs no calculation.
- The cyclic mobility extension (factor `c_z`) is not implemented; the two values of this record are
  `chi_max` and `Ca` only.
- Validation inputs in `validation-suite/test-2026/`: `group_materi_plasti_hypo_strain_isa1`
  (monotonic plastic), `_isa2` (elastic inside the locus), `_isa3` (one strain cycle), `_isa_error1`
  (missing ISA state declarations) and `_isa_error2` (Masin law instead of von Wolffersdorff).

## Differences with the Professional version

- [Published accumulation rate of the ISA strain](../DIVERGENCES-PROFESSIONAL.md)
  (`ISA-EACC-RATE`): this program updates `chi`, `y_h` and `eacc` once per step and keeps the
  published rate `Ca/R (1 - y_h - eacc) |de|`. The reference Professional binary repeats the update
  ten times per step, so its `eacc` grows about ten times faster and its lateral strain and history
  slots differ by about 0.2 % in the monotonic test.
- [Re-yield after a strain reversal](../DIVERGENCES-PROFESSIONAL.md) (`ISA-REYIELD`): this program
  integrates the ISA state with the same semi-implicit scheme, projects `c` back onto the surface and
  keeps one accumulation update per step; the remaining difference at re-yield after a reversal is
  explained by the accumulation rate above. With `materi_plasti_hypo_substepping -no` the stress
  agrees with the reference Professional binary within `1e-10` in the monotonic test.

## See also

- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md)
- [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)
- [group_materi_plasti_hypo_void_ratio_linear](group_materi_plasti_hypo_void_ratio_linear.md)

## History

The ISA extension was implemented after the metadata registration. Its integration scheme and
post-processing slot were later aligned with the reference binary, while the published accumulation
rate was kept as a deliberate divergence.
