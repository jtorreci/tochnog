# group_materi_plasti_camclay_incremental

Modified Cam-Clay integrated explicitly (forward Euler), without the plastic
iterations of `group_materi_plasti_camclay`. GNU extension; the Professional
does not know it.

## Syntax

```
group_materi_plasti_camclay_incremental index M kappa lambda N
```

- `M`: slope of the critical state line in the p-q plane.
- `kappa`, `lambda`: slopes of the swelling and the compression line in the
  e - ln(p) plane; they must differ.
- `N`: specific volume 1+e of the compression line at p = 1.

The preconsolidation pressure follows from the void ratio e and p:
`p0 = exp((N - kappa ln(p) - (1+e)) / (lambda - kappa))`.

Required: `materi_history_variables 2` in the initialisation part (`hisv0` is
e, `hisv1` is p0) and `options_element_dof -yes` or
`group_integration_points index -maximal`. Give the initial e and a compressive
initial stress, for example with `control_reset_dof`. The elasticity is the one
of the group (`group_materi_elasti_young` ...).

## Integration controls

These records are also used by `group_materi_plasti_tskh` and
`group_materi_plasti_aitskh`. They apply only to their own group.

| record | meaning | default |
|---|---|---|
| `group_materi_plasti_incremental_feerror index error` | allowed stress error of a step; the substep is halved until it is met | 1e-5 |
| `group_materi_plasti_incremental_minsubsteps index n` | lowest number of substeps of the error control | 2 |
| `group_materi_plasti_incremental_maxsubsteps index n` | number of substeps where the error control stops | 5000000 |
| `group_materi_plasti_incremental_fesubsteps index n` | fixed number of substeps, no error control | - |
| `group_materi_plasti_incremental_usematrix index switch` | `-yes`: elasto-plastic stiffness matrix | `-no` |
| `group_materi_plasti_incremental_printf index element` | print the yield values of this element | - |

The error is absolute, in the units of the stress.

The substeps do not remove the error of the time step itself, because the
elastic stiffness is constant in a step. Isotropic compression
from 100 to 173 in 10 steps ends 1 % below the compression line
`p = exp((N-1-e)/lambda)`, in 200 steps 0.05 %.

`hisv0` (e) follows the total volume strain in every step. `hisv1` is updated
only in plastic steps: it keeps its initial value (0 if not given) until the
first yielding.

The yield stress follows from e and p. It stays constant in elastic steps only
with small steps and the Cam-Clay elasticity, K = (1+e) p / kappa
(`group_materi_elasti_camclay_poisson` or `group_materi_elasti_camclay_g`). With
a constant Young's modulus p0 also changes in the elastic range. The stiffness is
constant in a step, so large elastic steps raise p0: one step from p = 100 to 211
moves it from 200 to 219.

## Example

```
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 10000.
group_materi_elasti_poisson 0 0.25
group_materi_plasti_camclay_incremental 0 1.0 0.02 0.1 2.0
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -hisv0
control_reset_value_constant 2 0.6
```

## Notes

- Until 2026-12-15 (C195) the shear part of the plastic flow was twice too
  large when the stress had shear components, so the result depended on the
  orientation of the axes: the same isochoric path rotated 45 degrees gave
  p / q 250.05 / 79.28 instead of 229.97 / 108.33. `group_materi_plasti_camclay`
  had the same error.
- Until 2026-12-15 (C196) a step that started on the yield surface, unloaded
  and crossed the surface again (for example a reversal of the shear stress)
  stayed elastic and ended outside the surface, without a warning: q -200
  instead of -100 for a reversal at the critical state. `group_materi_plasti_tskh`
  and `group_materi_plasti_aitskh` use the same scheme and had the same error.
- Until 2026-12-15 (C192) a step much larger than the distance to the yield
  surface could give `nan` or a wrong stress with exit code 0. Such steps are
  still inaccurate (above 10 % in a third of the probes): use small steps.
- Until 2026-12-15 (C191) the plastic flow direction was wrong outside isotropic
  stress, without a warning. Oedometer compression past yielding gave q = 101.4
  instead of 85.5, and the undrained critical state was not at q = M p.
- Until 2026-12-15 (C190) e did not change in elastic steps. An overconsolidated
  soil yielded too early, without a warning: at p = 174 instead of 200 for a
  start at p = 100, and 11 % too low in p at the end of the compression.
- Until 2026-12-14 (C189) the default scheme of this law stopped with
  `free(): invalid pointer`. With several threads the three incremental laws
  could crash or give `nan`, and the controls of one group were also used in
  groups without them. The stress could also depend on the element order and
  the number of threads, and `hisv1` could stay 0 or lag behind.
- Tests: `camclay_incremental_default_scheme1`, `camclay_incremental_isotropic1`
  (analytic), `camclay_incremental_threads1`,
  `camclay_incremental_group_controls1`, `camclay_incremental_elastic_void_ratio1`,
  `camclay_incremental_undrained1`, `camclay_incremental_stiff_young1`
  (analytic), `camclay_incremental_oedometer1` (separate integration),
  `camclay_incremental_intersection1` and `2` (small steps),
  `camclay_incremental_usematrix1`.
