# group_materi_membrane

Plane-stress response of a one- or two-dimensional material group.

**Status:** complete

## Description

With `-yes`, `group_materi_membrane` makes a material group plane stress: the stress normal to the
plane is kept at zero, that is `sigzz` in a two-dimensional model and `sigyy` and `sigzz` in a
one-dimensional model. Without the record a two-dimensional group is plane strain. The record is
useful for thin plates and membranes loaded in their own plane.

The elastic matrix of the group is built for plane stress directly. After the stresses of the step
are computed, a strain correction is determined that makes the normal stress zero, and the
correction is added to the increments and new values of the total and elastic strain. The `eptzz`
dof of the model is therefore the total zz strain of the final state: the elastic part plus, for a
plastic material, the accumulated plastic part.

The record only applies to models with `number_of_space_dimensions` `1` or `2`. It cannot be
combined with `group_axisymmetric`, `group_materi_elasti_compressibility`, `group_materi_elasti_lade`
or `group_materi_elasti_c`, and the initialization part must not contain `groundflow_pressure`; each
of these stops the run.

## Syntax

```
group_materi_membrane index switch
```

One record per element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `switch` | `-yes` plane stress; `-no` (default) plane strain. |

The record has no default value; when it is absent the group is plane strain.

## Example

A single quad4 with `E = 7000`, `poisson = 0.2`, `group_materi_memory -total_linear`,
`group_materi_membrane 0 -yes` and a von Mises law with `group_materi_plasti_vonmises 0 24.3` that
hardens linearly to `248.3` at `kap = 1`, stretched to `eptxx = 0.02` in 10 steps of `0.01`. At the
post point the check reads `sigxx = 27.42` and `eptzz = -0.00863`; the analytic value is
`-0.0088249` (`-nu*sigxx/E` plus the plastic part `-0.0080414`) and the target tolerance is `3.e-4`.
The small difference is the split of the plastic strain between `yy` and `zz`, which is first order
in the time step: with `dt = 0.001` the value is `-0.00880`.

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
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1 -quad4 1 2 3 4
bounda_dof 0  -ra 1 3 -ra -velx
bounda_time 0  0 0 1.e6 0
bounda_dof 1  -ra 2 4 -ra -velx
bounda_time 1  0 0.02 1 0.02 1.000001 0 1.e6 0
bounda_dof 2  -ra 1 2 -ra -vely
bounda_time 2  0 0 1.e6 0
group_type 0  -materi
group_materi_elasti_young   0  7.e3
group_materi_elasti_poisson 0  0.2
group_materi_memory 0  -total_linear
group_materi_membrane 0 -yes
group_materi_plasti_vonmises 0  24.3
dependency_item 1  -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1  0. 1.  24.3 248.3
control_timestep 10  1.e-2 1.
post_point 1  0.5 0.5
target_item 1 -post_point_dof 1 -eptzz
target_value 1 -0.0088249 3.e-4
target_item 2 -post_point_dof 1 -sigxx
target_value 2 27.4199 0.05
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value integer record. `check.cc`
  `check()` requires `number_of_space_dimensions` `1` or `2`, `materi_stress` in the initialization
  part, and no `groundflow_pressure`.
- `elasti.cc` `C_matrix()` builds the plane-stress matrix when the membrane switch is `-yes`: in two
  dimensions `E/(1-nu^2)` with the ratio, in one dimension `E`.
- `membrane.cc` `membrane_apply()` is called from `stress.cc` `set_stress()` after the elastic stress
  and damage and before the plastic yield test. In two dimensions it sets
  `work[2] = -new_sig[8]/memmat[2][2]`; in one dimension it solves the two-by-two system for the
  `yy` and `zz` corrections with `matrix_inverse()`. The correction is added to `inc_ept`, `inc_epe`,
  `new_ept` and `new_epe`.
- `membrane.cc` `membrane_apply()` stops the run when the group has `group_axisymmetric -yes` or
  `group_materi_elasti_compressibility`; `stress.cc` `set_stress()` stops for
  `group_materi_elasti_lade` and `group_materi_elasti_c`.
- The returns of [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md),
  [group_materi_plasti_tension](group_materi_plasti_tension.md),
  [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md), alone, combined or of the
  hardening-softening variants, give the analytic plane-stress state for the step, including the
  corner where two yield planes are active at the same time. The Mohr-Coulomb and tension returns
  use the condensed plane-stress stiffness `membrane_condensed_stiffness()` of `stress.cc` while
  the membrane iterations repeat.
- `crack.cc` `crack()` reads the record of the crack element group: with a membrane it uses the
  plane-stress constant `(3-nu)/(1+nu)`, otherwise `3-4*nu`.

## Differences with the Professional version

- [Total zz strain of a plastic membrane](../DIVERGENCES-PROFESSIONAL.md): this program stores the
  accumulated total zz strain (elastic plus plastic) in `eptzz`. The Professional stores only the
  zz correction of the last time step, which depends on the time step: `-9.6e-5` at `dt = 0.01` and
  `-7.9e-4` at `dt = 0.1` in the example, where the analytic value is `-0.0088249`.
- [Corner returns of the plane-stress plastic laws](../DIVERGENCES-PROFESSIONAL.md): with Mohr-Coulomb
  or the tension law and two active planes at the same time, this program returns the analytic corner
  of the plane-stress surface; the Professional returns a different state (`-0.010` instead of
  `-2.023` in the probe of the divergence table). With one active plane the two programs agree.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)
- [group_materi_elasti_c](group_materi_elasti_c.md)

## History

Before the plane-stress returns of the corner laws were corrected, the stress and the plastic strain
normal to the plane could be wrong without a warning when two principal stresses reached the strength
together. With the corrected returns the plane-stress state is the analytic one for one active plane
and for two active planes.
