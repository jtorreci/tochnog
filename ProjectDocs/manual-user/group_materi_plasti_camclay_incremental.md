# group_materi_plasti_camclay_incremental

Modified Cam-Clay integrated with an explicit forward Euler scheme.

**Status:** GNU extension

## Description

`group_materi_plasti_camclay_incremental` is a Modified Cam-Clay law that is integrated explicitly
with a forward Euler scheme instead of the plastic iterations of the iterative Cam-Clay law. It can
be run with a fixed number of substeps or with an automatic error control that halves the substep
until a stress error is met.

The yield function and plastic potential are

```
f = q^2 - M^2 * p * (p0 - p)
```

with `p` the mean stress positive in compression, `q` the deviatoric stress invariant and `p0` the
preconsolidation pressure. The flow rule is associative. The preconsolidation pressure follows from
the void ratio `e`, the current pressure and the compression-line parameters:

```
p0 = exp((N - kappa*ln(p) - (1 + e)) / (lambda - kappa))
```

This law is not part of the Professional version; it is a GNU extension.

## Syntax

```
group_materi_plasti_camclay_incremental index M kappa lambda N
```

The record has four floating-point values after the element-group index. The initialization part
needs two history variables, for example `materi_history_variables 2`
(dofs `hisv0`, `hisv1`) or `materi_plasti_camclay_history` (dofs `cchis0`, `cchis1`). Give the
initial void ratio `e` in the first history variable and an initial compressive stress with
`control_reset_dof`. The elasticity is the one of the group (`group_materi_elasti_young`,
`group_materi_elasti_poisson`, ...).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `M` | Slope of the critical state line in the `p`-`q` plane. |
| `kappa` | Slope of the swelling line in the `e`-`ln(p)` plane. |
| `lambda` | Slope of the compression line in the `e`-`ln(p)` plane; must differ from `kappa`. |
| `N` | Specific volume `1 + e` of the compression line at `p = 1`. |

The two history variables are:

| History variable | Meaning |
|---|---|
| 1st (`hisv0`) | Current void ratio `e`. It follows the total volumetric strain of every step, also in elastic steps. |
| 2nd (`hisv1`) | Preconsolidation pressure `p0`. It is written only in a plastic step and keeps its initial value (0 when not given) until the first yielding. |

The following records control the integration. They are read per element group and apply only to
their own group:

| Record | Meaning | Default |
|---|---|---|
| `group_materi_plasti_incremental_feerror index error` | Allowed stress error of a step; the substep is halved until the error is met | `1e-5` |
| `group_materi_plasti_incremental_minsubsteps index n` | Lowest number of substeps of the error control | `2` |
| `group_materi_plasti_incremental_maxsubsteps index n` | Number of substeps at which the error control stops | 5000000 |
| `group_materi_plasti_incremental_fesubsteps index n` | Fixed number of substeps, without error control | not set |
| `group_materi_plasti_incremental_usematrix index switch` | `-yes`: use the elasto-plastic stiffness matrix as tangent; `-no`: keep the elastic matrix | `-no` |
| `group_materi_plasti_incremental_printf index element` | Print the yield value `f` of this element | not set |

The error is absolute, in the units of the stress.

## Example

A single hex8 compressed isotropically from `p = 100` with `E = 10000`, `poisson = 0.25`,
`M = 1`, `kappa = 0.02`, `lambda = 0.1` and `N = 2`. The initial stress `-100` and the initial void
ratio `0.53` are set with `control_reset_dof`. The targets check the final mean stress
`sigyy = -172.808` and the preconsolidation pressure `hisv1 = 172.808`, the compression line of the
final void ratio.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_history_variables 2
materi_stress
end_initia
options_element_dof -yes
node 1 0.0 0.0 0.0
node 2 1.0 0.0 0.0
node 3 0.0 1.0 0.0
node 4 1.0 1.0 0.0
node 5 0.0 0.0 1.0
node 6 1.0 0.0 1.0
node 7 0.0 1.0 1.0
node 8 1.0 1.0 1.0
element 1 -hex8 1 2 3 4 5 6 7 8
element_group 1 0
bounda_dof 0 -ra 1 3 5 7 -ra -velx
bounda_time 0  0 0 0.1 0
bounda_dof 1 -ra 2 4 6 8 -ra -velx
bounda_time 1  0 -0.1 0.1 -0.1
bounda_dof 2 -ra 1 2 5 6 -ra -vely
bounda_time 2  0 0 0.1 0
bounda_dof 3 -ra 3 4 7 8 -ra -vely
bounda_time 3  0 -0.1 0.1 -0.1
bounda_dof 4 -ra 1 2 3 4 -ra -velz
bounda_time 4  0 0 0.1 0
bounda_dof 5 -ra 5 6 7 8 -ra -velz
bounda_time 5  0 -0.1 0.1 -0.1
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 10000
group_materi_elasti_poisson 0 0.25
group_materi_plasti_camclay_incremental 0 1.0 0.02 0.1 2.0
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100
control_reset_dof 2 -hisv0
control_reset_value_constant 2 0.53
control_timestep 20 0.0005 0.1
control_timestep_iterations 20 3
target_item 1 -node_dof 1 -sigyy
target_value 1 -172.808 0.15
target_item 2 -node_dof 1 -hisv1
target_value 2 172.808 0.15
end_data
```

## Notes

- The law is implemented in `plasti_i.cc`: `Camclay_incremental::give_f()` evaluates the yield
  function and updates the history variables, `Camclay_incremental::give_matrix()` builds the
  tangent, `Camclay_incremental::inic_hisv()` initializes the two history values and
  `Camclay_incremental::elastic_hisv()` updates the void ratio in an elastic step. The forward Euler
  schemes are `Forw_eul_substep` for fixed substeps and `F_euler_errorc` for the error control;
  `plasti_incr()` selects the law and the scheme.
- `stress.cc` `set_stress()` calls `plasti_incr()` for the incremental laws
  (`group_materi_plasti_tskh`, `group_materi_plasti_aitskh` and this one) and requires either
  `options_element_dof -yes` (the default) or `group_integration_points index -maximal`. Otherwise
  the run stops with `You must set 'options_element_dof -yes'` / `for explicit time integration`.
- `plasti_apply` / `control_plasti_apply` / `group_plasti_apply -no` switch the law off; the
  element then responds elastically.
- `lambda = kappa` stops with `Error in Cam--Clay: lambda==kappa`.
- The second history variable is written in plastic steps only. The preconsolidation pressure is
  always recomputed from `e`, `p` and `N` at the next evaluation, so it can also change in elastic
  steps when the elasticity of the group has a constant Young modulus instead of the Cam-Clay bulk
  modulus.
- `group_materi_plasti_incremental_eraserecenthistory` belongs to the two 3-SKH laws; it has no
  effect on this law.
- The initial void ratio is written with `control_reset_dof` and the name of the first history dof
  (`-hisv0`, or `-cchis0` with `materi_plasti_camclay_history`). With fewer history variables
  declared, the run stops with `Error in data part.` and `I do not know : -hisv1`.
- `db_records.cc` `db_records_initialize()` defines the four-value record; `database.cc`
  `db_number()` resolves the name.

## Differences with the Professional version

- [The incremental Cam-Clay law and its controls](../DIVERGENCES-PROFESSIONAL.md): this program
  accepts `group_materi_plasti_camclay_incremental` and the `group_materi_plasti_incremental_*`
  controls; the Professional stops with `Error in initialisation part`.

## See also

- [materi_plasti_camclay_history](materi_plasti_camclay_history.md)
- [control_reset_dof](control_reset_dof.md)

## History

The law is a GNU extension coming from the Masin single-element program. C189 corrected the default
scheme crash and group control leakage, C190 the void ratio in elastic steps, C191 the flow
direction, C195 the shear part of the flow and C196 the step across the yield surface (all
2026-12-15).
