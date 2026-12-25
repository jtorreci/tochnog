# group_materi_plasti_mohr_coul_direct

Direct stress cut-offs for Mohr-Coulomb and tension plasticity, with optional cut-off planes.

**Status:** complete

## Description

The direct cut-off records cut the stress directly onto a strength limit instead of running an
incremental plastic return. They are applied on the elastic stress inside `stress.cc`
`set_stress()`, before the incremental plastic-yield test, so they combine with the incremental
plasticity laws of the same group. After a cut, the cut is stored as the equivalent plastic
strain `C^-1 (sig_before - sig_after)`; it reaches `materi_strain_plasti` when that dof is
declared, and the per-model strain dof when one is declared.

The family has two main records and their options:

- `group_materi_plasti_mohr_coul_direct index phi c phi_flow` limits the principal stress
  differences with the Mohr-Coulomb criterion (or the traction on a plane when that law has a
  plane normal). The angles are in radians.
- `group_materi_plasti_tension_direct index sigy` limits the principal stresses (or the normal
  traction on a plane when that law has a plane normal) to `sigy`. When
  `group_materi_plasti_tension_direct` is absent but `group_materi_plasti_mohr_coul_direct` is
  present, `sigy` is `0`.
- `group_materi_plasti_mohr_coul_direct_normal index nx ny nz` and
  `group_materi_plasti_tension_direct_normal index nx ny nz` give an explicit plane normal for
  the respective law. The record is ndim-flexible: one value in 1D, two in 2D and three in 3D.
- `group_materi_plasti_mohr_coul_direct_normal_automatic index -yes|-no` and
  `group_materi_plasti_tension_direct_normal_automatic index -yes|-no`: `-yes` takes the plane
  normal from `element_normal`, the inward normal of the mesh boundary computed by `area.cc`
  `element_normal_set()`. The default is `-no`. An element of a group with `-yes` whose
  `element_normal` is zero stops the run with an input error that names the element and the
  group and suggests restricting the group to the boundary layer or giving the normal
  explicitly.
- `group_materi_plasti_mohr_coul_direct_visco index tm` and
  `group_materi_plasti_tension_direct_visco index tm`: relaxation time for the respective
  cut. The correction is multiplied by `1 - exp(-dt/tm)` of the current time step; a `tm` of
  zero or less is used as `1` in the denominator. Without the record the cut is total.
- `group_materi_plasti_mohr_coul_direct_wall index phi c phi_flow` and
  `group_materi_plasti_tension_direct_wall index sigy`: values used when the element is on a
  wall. Without the `_wall` record the wall factor multiplies `phi`, `c` and `phi_flow` of
  `group_materi_plasti_mohr_coul_direct`; `group_materi_plasti_tension_direct` keeps its input
  `sigy` when its `_wall` record is absent (the wall factor is not applied to `sigy`).

The direct laws work in two modes, selected by the plane normals of the two laws: if neither law
has a plane normal, each law cuts the principal stresses (full mode); as soon as one law has a
plane normal, each law works on its own plane (plane mode), with the tension law applied first.

In the full mode, `stress.cc` `materi_direct_full_mc()` first caps every principal stress above
`sigy` at `sigy`. It then evaluates the Mohr-Coulomb function
`f = 0.5 (sig1 - sig3) + 0.5 (sig1 + sig3) sin(phi) - c cos(phi)` and, when positive, returns in
one step along the non-associative direction of `phi_flow` using the isotropic elastic stiffness
of the group. For `phi_flow = 0` this is a mean-preserving difference cut; for `phi_flow > 0`
the mean of the extreme pair moves into compression. The middle principal stress follows the
elastic coupling and is limited by the adjacent principal stress at the upper and lower
corners.

In the plane mode, `stress.cc` `materi_direct_cutoff()` first applies the tension law on its
plane: with a tension normal it caps the normal traction `sig_n <= sigy`; without it, it caps
the principal stresses as in the full mode. Then the Mohr-Coulomb law acts on its own plane,
with `sn` and `tau` the normal and shear traction of the stress after the tension step. When
`tau > max(c - sn tan(phi), 0)` the state returns along the non-associative flow direction with

```
k       = (M/G) tan(phi_flow)
tau_new = max( (c - sn tan(phi) + k tan(phi) tau) / (1 + k tan(phi)), 0 )
sn_new  = sn - k (tau - tau_new)
```

Only `sn` and `tau` change. `M` and `G` are the constrained modulus normal to the plane and the
shear modulus of the plane, from the elastic stiffness of the element (`stress.cc`
`direct_flow_factor()`); when no positive `M` and `G` are available, `M/G = 2` is used. Beyond
the apex, `c - sn tan(phi) < 0`, the shear goes to zero and `sn_new = sn - k tau`. If the
Mohr-Coulomb law has no normal while the tension law has one, the Mohr-Coulomb law is the full
principal cut-off without its tension step.

The direct cut is skipped when plasticity is switched off for the group or control index
(`group_plasti_apply`, `plasti_apply`, `control_plasti_apply`), when the current
pressure exceeds `group_materi_plasti_pressure_limit`, and when the vertical coordinate exceeds
`group_materi_plasti_coord_limit`.

## Syntax

```
group_materi_plasti_mohr_coul_direct index phi c phi_flow
group_materi_plasti_tension_direct index sigy

group_materi_plasti_mohr_coul_direct_normal index nx [ny [nz]]
group_materi_plasti_mohr_coul_direct_normal_automatic index -yes|-no
group_materi_plasti_mohr_coul_direct_visco index tm
group_materi_plasti_mohr_coul_direct_wall index phi c phi_flow

group_materi_plasti_tension_direct_normal index nx [ny [nz]]
group_materi_plasti_tension_direct_normal_automatic index -yes|-no
group_materi_plasti_tension_direct_visco index tm
group_materi_plasti_tension_direct_wall index sigy
```

The direct cut runs inside `stress.cc` `set_stress()`, which is called when `materi_stress` is
in the initialization part. The `_normal` records require their own direct law; the
`_normal_automatic`, `_visco` and `_wall` records require the direct law of their law as well,
except `group_materi_plasti_tension_direct_normal`, which is accepted alone (with
`mohr_coul_direct` its tensile limit is then `0`; without either direct law it has no effect).

## Parameters

| Record | Values | Meaning |
|---|---|---|
| `group_materi_plasti_mohr_coul_direct` | `phi c phi_flow` | Friction angle in radians, cohesion in stress units, and dilatancy angle of the flow rule in radians. |
| `group_materi_plasti_tension_direct` | `sigy` | Tensile limit on the principal stresses (full mode) or on the plane normal traction (plane mode). |
| `..._mohr_coul_direct_normal`, `..._tension_direct_normal` | `nx ny nz` | Plane normal of the respective law, `ndim` values (one in 1D, two in 2D, three in 3D). |
| `..._direct_normal_automatic` | `-yes` / `-no` | Use the element normal `element_normal` for the plane of that law; default `-no`. |
| `..._direct_visco` | `tm` | Relaxation time of the cut; factor `1 - exp(-dt/tm)`. Without the record the cut is total. |
| `..._mohr_coul_direct_wall` | `phi c phi_flow` | Values used when the element is on a wall. |
| `..._tension_direct_wall` | `sigy` | Tensile limit used when the element is on a wall. |

## Example

One quad4 in plane strain, `E = 1` and `poisson = 0`, with a plane normal `(0, 1)` for the
Mohr-Coulomb direct law and no tension record (`sigy = 0`). The tension step caps the principal
stresses at zero and the Mohr-Coulomb cut on the y plane limits `sigxy` to `c = 1e-4`; the
targets check the final stress at node 4.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1.0
group_materi_elasti_poisson 0 0.0
group_materi_plasti_mohr_coul_direct 0 0 0.0001 0.0
group_materi_plasti_mohr_coul_direct_normal 0 0. 1.
bounda_dof 0 1 -velx
bounda_time 0 0
bounda_dof 1 1 -vely
bounda_time 1 0
bounda_dof 2 2 -velx
bounda_time 2 0
bounda_dof 3 2 -vely
bounda_time 3 0
bounda_dof 4 3 -velx
bounda_time 4 0.001
bounda_dof 5 3 -vely
bounda_time 5 0
bounda_dof 6 4 -velx
bounda_time 6 0.001
bounda_dof 7 4 -vely
bounda_time 7 0
control_timestep 0 1. 1.
target_item 0 -node_dof 4 -sigxx
target_value 0 -2.500000e-04 1e-08
target_item 1 -node_dof 4 -sigxy
target_value 1 1.000000e-04 1e-08
target_item 2 -node_dof 4 -sigyy
target_value 2 -2.500000e-04 1e-08
target_item 3 -node_dof 4 -sigzz
target_value 3 0.000000e+00 1e-08
end_data
```

## Output

The cut stress and the equivalent plastic strain are written to the integration point; the
plastic strain goes to `materi_strain_plasti`, and to `materi_strain_plasti_mohr_coul` or
`materi_strain_plasti_tension` when those dofs are declared (`materi.cc`). The yield value of the
direct laws is stored in `materi_plasti_f` when that dof is declared (zero after a full cut).

## Notes

- `db_records.cc` `db_records_initialize()` defines the record lengths, types and required
  records: the two main records are three and one `DOUBLE_PRECISION` values; the `_normal`
  records have length three with flexible length; the `_normal_automatic` and `_visco` records
  are single values; the `_wall` records have the length of their law.
- `materi.cc` `direct_normal_get()` builds one normal for each law: the explicit `_normal`
  record wins, else `element_normal` when that law's own `_normal_automatic` is `-yes`, else
  zero. Both normals reach `stress.cc` `set_stress()`, which chooses the full mode when both
  are zero and the plane mode otherwise. The `_normal_automatic -no` switch leaves the law in
  the full mode.
- `stress.cc` `materi_direct_full_mc()` implements the principal-stress cut, including the
  tension cap, the one-shot Mohr-Coulomb return and the upper and lower corner limits of the
  middle principal stress. `materi_direct_cutoff()` implements the plane mode, and
  `materi_direct_principal_cap()` the principal tension cap. `stress.cc`
  `direct_plastic_strain()` solves `C deps = dsig` for the stored plastic strain.
- `area.cc` `element_normal_set()` generates `element_normal` from the mesh boundary before the
  element loop. For an element of a group that uses the automatic normal and has a zero normal,
  the run stops with an input error naming the element and the group and listing the remedies
  (restrict the group to the boundary layer or give the normal explicitly). In 2D give two
  values in the explicit normal record.
- On a wall marked by [group_materi_plasti_bounda](group_materi_plasti_bounda.md) or
  [group_materi_plasti_mpc](group_materi_plasti_mpc.md), `stress.cc` `direct_wall_factor()`
  selects `group_materi_plasti_mpc_factor` or the bounda factor; a `_wall` record replaces the
  reduced parameters. `incremental.cc` reads the Mohr-Coulomb direct parameters for its
  incremental driver.
- Validation inputs: `direct_cutoff_plane_shear1.dat`, `direct_cutoff_plane_phi_flow1.dat`,
  `direct_cutoff_plane_phi_flow2.dat`, `direct_cutoff_plane_phi_flow_floor1.dat`,
  `direct_cutoff_plane_tension_normal1.dat`, `direct_cutoff_plane_tension_normal2.dat`,
  `direct_cutoff_plane_tension_principal1.dat`, `direct_cutoff_plane_tension_value1.dat`,
  `direct_cutoff_plane_two_normals1.dat`, `direct_plastic_strain_mc1.dat`,
  `direct_plastic_strain_tension1.dat`, `direct_yield_value1.dat`,
  `mohr_coul_direct_lower_corner1.dat` and `group_materi_plasti_bounda_direct1.dat` to
  `_direct3.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

- [The `phi_flow` factor in the plane mode](../DIVERGENCES-PROFESSIONAL.md): this program uses
  the consistent elastic return `k = (M/G) tan(phi_flow)`; the reference Professional binary
  uses the constant `k = 2 tan(phi_flow)`. Both agree only when `poisson = 0`, and this program
  falls back to `2` when no elastic stiffness is available.
- [Shear plastic strain of the direct cut-offs](../DIVERGENCES-PROFESSIONAL.md): this program
  stores the tensor value `dsig_xy / (2 G)`, consistent with `sigma = C (eps - eps_p)`; the
  reference Professional binary stores `dsig_xy / G`, twice the tensor value.
- [More than `ndim` values in a plane-normal record](../DIVERGENCES-PROFESSIONAL.md): this
  program accepts up to three values in any dimension; the Professional manual quotes `ndim`
  values and the behaviour of the reference binary with three values in 2D is not measured.
- [Interface strength of the direct Mohr-Coulomb cut-off](../DIVERGENCES-PROFESSIONAL.md): the
  interface record `group_interface_materi_plasti_mohr_coul_direct` returns at once to
  `c + |Fn| tan(phi)` and stays there; the reference Professional binary starts above the
  strength and drifts down slowly.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [element_normal](element_normal.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [group_materi_plasti_mpc](group_materi_plasti_mpc.md)
- [direct_plastic_strain](direct_plastic_strain.md)

## History

The plane mode with separate normals per law, the automatic normal from `element_normal`, the
per-law relaxation records and the exact `M/G` return factor were introduced in October 2026;
the full principal mode and the plane mode are documented here as one family.
