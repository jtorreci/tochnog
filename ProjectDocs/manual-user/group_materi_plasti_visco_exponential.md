# group_materi_plasti_visco_exponential / _power / _always

## Description

Viscoplastic (rate-dependent) plasticity for soils and other geomaterials.
These records must be used in combination with a plasticity model
(`group_materi_plasti_*`, e.g. Mohr-Coulomb, von Mises, Cam-Clay). They replace
the purely incremental plastic strain with a rate law driven by the yield
function value `f` and the mean (compressive) pressure.

Two rate laws are implemented:

- **Exponential** (`group_materi_plasti_visco_exponential gamma alpha`):
  ```
  lambda = gamma * (-pressure) * exp(alpha*f)
  ```
  with the exponent argument clamped to
  `group_materi_plasti_visco_exponential_limit` (default 3).

- **Power** (`group_materi_plasti_visco_power eta p f_ref`):
  ```
  lambda = eta * (f/f_ref)^p
  ```
  (`f_ref != 0` is asserted).

`lambda` is the viscoplastic multiplier used by the flow rule. Both laws give
zero strain rate on the yield surface (`f=0`) and rate-dependent flow when
`f>0` (overstress), which regularizes strain localization and models creep of
soft soils.

Optional `group_materi_plasti_visco_always -yes` forces plastic
(viscoplastic) flow even when `f < EPS_F` (i.e. plasticity is applied at every
iteration, not only when the stress exceeds the yield surface).

Requires `materi_stress`, `materi_strain_plasti`, a plasticity model, and a
velocity formulation.

## Usage

```
group_materi_plasti_visco_exponential <element_group>  gamma alpha
group_materi_plasti_visco_power      <element_group>  eta p f_ref
group_materi_plasti_visco_always     <element_group>  -yes|-no
```

## Parameters

| Parameter | Meaning |
|-----------|---------|
| `gamma` | Fluidity parameter of the exponential law (>= 0). |
| `alpha` | Exponential exponent coefficient (>= 0). |
| `eta`  | Viscoplastic viscosity coefficient of the power law (>= 0). |
| `p`    | Power exponent of the overstress ratio. |
| `f_ref` | Reference stress for the overstress ratio (must be non-zero). |
| `visco_always` | `-yes` applies viscoplastic flow at every iteration. |

`gamma<=0`, `alpha<=0` and `eta<=0` raise `db_error()` at the constitutive
level.

## Example

```
group_materi_plasti_visco_exponential 0  0.01  0.5
```

## Notes

- The exponent argument limit and the `_name` / `_values` variants
  (per-plasticity-model parameters) are described in
  `group_materi_plasti_visco_exponential_name.md` and
  `group_materi_plasti_visco_power_name.md`.
- Each time step applies the rate law once: the stress may stay outside the
  yield surface (overstress, `f > 0`) at the end of the step, as in the
  Professional 02-08-2026 (fixed 2026-11-29, BACKLOG C117; before, the GNU
  kept adding plastic increments while `f > 0`, about twice the flow).
  With very large steps and no exponent limit the step equation is still
  solved to convergence (since 2026-12-06; before, the result depended on
  the iteration cap), but the result naturally depends on the step size;
  use steps that resolve the flow.

## Differences with the Professional version

- Very large steps without an exponent limit (DIVERGENCES C117-VISCO-
  EXPONENTIAL, class D): the GNU converges the rate equation of the step
  (1D example: eppxx -0.8179868 for any iteration cap); the Professional
  02-08-2026 does not converge there and its result moves with
  `materi_plasti_maximum_iterations` (-0.973 to -0.997). Small steps
  agree.
