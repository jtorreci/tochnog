# group_materi_elasti_stress_pressure_history_factor

Stiffness multiplier for unloading and reloading, switched by the pressure history.

**Status:** complete

## Description

`group_materi_elasti_stress_pressure_history_factor` models a soil with a different stiffness on
first loading and on unloading or reloading. While the current pressure is smaller than the largest
pressure reached so far, the state is on the unloading/reloading branch and `factor` scales the
elastic stiffness; while the pressure reaches a new maximum, first loading applies and the
stiffness stays unscaled. A typical value is `factor = 3`.

The history is the `sph` dof of
[materi_stress_pressure_history](materi_stress_pressure_history.md), a scalar in the `node_dof`
records that holds the running maximum of `|p|`, with `p = -(sig11 + sig22 + sig33)/3` positive in
compression. The initialization record `materi_stress_pressure_history` is required in the
initialization part.

The decision is made per step with the pressure the step is estimated to reach. The pressure at the
start of the step is `p_start` from the previous stress, and the elastic pressure increment `dp` is
evaluated with the current stiffness. When `|p_start|` is below the history at the start of the
step, `dp` is taken with the factored stiffness; the estimate is `p_est = p_start + dp`. The factor
is applied when `|p_est|` is strictly below the history maximum, with a relative tolerance of
`1e-10`, so a step that would end exactly at the history counts as first loading. The `sph` dof is
raised during the step to `max(old, |p|)` of the new nodal stress.

## Syntax

```
group_materi_elasti_stress_pressure_history_factor index factor
```

One record per element group with one floating-point value.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `factor` | Stiffness multiplier used while unloading or reloading; `1` has no effect. |

The record has no default value. It needs a stiffness from another elastic record of the group
(normally `group_materi_elasti_young` with
[group_materi_elasti_poisson](group_materi_elasti_poisson.md), or
[group_materi_elasti_young_power](group_materi_elasti_young_power.md)); with no stiffness built the
factor multiplies zero.

## Example

A laterally confined element with `E = 1000`, `poisson = 0.3` and `factor = 3`. Four loading steps
take the element to `sigyy = -0.5385`; then two unloading steps with the tripled stiffness recover
to `sigyy = +0.2692`. The `sph` dof keeps the peak pressure `0.3333`. With `factor = 1` the same
input recovers elastically to `sigyy = -0.2692`.

```tochnog
echo -no
number_of_space_dimensions 2
derivatives
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
materi_stress_pressure_history
number_of_integration_points 4
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 0 100 0
bounda_time 3 -0.002 -0.002 -0.002 -0.002 -0.002 0.002 0.002 0.002
bounda_time_increment 3 0.05
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 2 4 -ra -velx
bounda_unknown 2 -ra 1 2 -ra -vely
bounda_unknown 3 -ra 3 4 -ra -vely
control_timestep 0 0.05 0.2
control_timestep 1 0.05 0.1
control_timestep_iterations 0 8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_density 0 1
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_elasti_stress_pressure_history_factor 0 3
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigyy
target_value 1 0.2692 0.06
target_item 2 -post_point_dof 1 -sph
target_value 2 0.3333 0.03
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value record. `check.cc` `check()`
  requires `materi_stress`, `materi_velocity` and `materi_stress_pressure_history`.
- `stress.cc` `set_stress()` applies the block after the Young, Poisson, pressure-poisson and
  [group_materi_elasti_shear_factor](group_materi_elasti_shear_factor.md) entries, scaling `C` and
  `Cmem`. It runs before the strain-dependent, volumetric, Cam-Clay, Lade, TSKH, small-strain and
  `group_materi_elasti_c` contributions, so those are not scaled.
- `dof.cc` `parallel_new_dof_diagonal()` raises the `sph` dof at every step from the new nodal
  stress, and `top.cc` `top()` repeats the same update in its post-solve stress sync after the
  equilibrium loop. The initial state does not raise `sph`. The `sph` dof has no equation
  of its own.
- The example output can be inspected with `-post_point_dof 1 -sph` or `-node_dof <node> -sph`.

## Differences with the Professional version

- [Truncated last step with the pressure history factor](../DIVERGENCES-PROFESSIONAL.md): when the
  last step is shorter than the time step and starts on the first-loading curve, this program
  treats that step as first loading and does not apply the factor (`-2.8`, the analytic value). The
  Professional applies the factor there (`-3.2` with factor 3). A step that starts on the
  first-loading curve and keeps loading is first loading, so the Professional value is treated as
  suspect. All other measured steps and paths are equal.

## See also

- [materi_stress_pressure_history](materi_stress_pressure_history.md)
- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_shear_factor](group_materi_elasti_shear_factor.md)
- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md)

## History

Earlier versions estimated the end pressure of the step with the first-loading stiffness, so a
reloading step switched to first loading one step early. The estimate now uses the factored
stiffness when the step starts below the history, and a step that would end exactly at the history
counts as first loading.
