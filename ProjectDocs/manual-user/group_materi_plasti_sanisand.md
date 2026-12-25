# group_materi_plasti_sanisand

SANISAND bounding-surface sand plasticity with fabric and kinematic hardening.

**Status:** complete

## Description

`group_materi_plasti_sanisand` adds the SANISAND model (Dafalias and Manzari, 2004) to an
element group. It is a rate-independent plasticity model for sands with a conical yield surface
around the hydrostatic axis, kinematic hardening of the back stress `alpha`, a fabric tensor `z`
that evolves during plastic loading and memory of the back stress at stress reversal. It has a
critical state line in the void ratio–pressure plane and in the stress ratio plane, a bounding
surface and a dilatancy surface that depend on the state parameter `psi`, and fabric-dilatancy
coupling.

The model is formulated in the same units as the reference pressure `p_a`. Stresses use the
usual sign convention of the input, positive in tension.

The initialization part must contain `materi_stress` and `materi_history_variables n` with
`n >= 36`; a smaller count stops the run with
`Error: materi_history_variables should be at least 36 for GROUP_MATERI_PLASTI_SANISAND.` The
law is not available in a total formulation and stops with
`Error: hypoplasticity not available for this group_materi_memory.` A velocity formulation is
needed; the example uses `group_materi_memory -updated_without_rotation` with
`materi_velocity` and `materi_velocity_integrated`.

The void ratio is history slot `hisv6`. When it is at or below `0.001` at the first call, the
kernel initializes it from the parameter `e` of the record, and initializes the back stress and
the reversal memory from the current stress state, so the history slots may start at zero.

## Syntax

```
group_materi_plasti_sanisand index p_a e0 lambda xi M_c M_e mm G0 nu h0 c_h n_b A0 n_d z_max c_z bulk_w ptmult e
```

The record has 19 floating-point values after the integer element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `p_a` | Reference atmospheric pressure, in the stress units of the model. |
| `e0` | Critical state void ratio at `p = 0`; the line is `e_c = e0 - lambda (p/p_a)^xi`. |
| `lambda` | Coefficient of the critical state line in the void ratio–pressure plane. |
| `xi` | Exponent of the critical state line in the void ratio–pressure plane. |
| `M_c` | Critical state stress ratio in triaxial compression. A value above `5` is read as a friction angle in degrees and converted with `M_c = 6 sin(phi_c) / (3 - sin(phi_c))`. |
| `M_e` | Critical state stress ratio in triaxial extension. A value above `5` is read as a friction angle in degrees with `M_e = 6 sin(phi_e) / (3 + sin(phi_e))`; a value of `0.01` or less is derived from `M_c` as `M_e = M_c (3 - sin(phi_c)) / (3 + sin(phi_c))`; values between `0.01` and `5` are used directly. |
| `mm` | Opening of the yield cone; the yield function is `|s - p alpha| - sqrt(2/3) mm p`. |
| `G0` | Shear stiffness constant; `Gt = G0 p_a f(e) sqrt(p/p_a)` with `f(e) = (2.97 - e)^2 / (1 + e)`. |
| `nu` | Elastic Poisson ratio; with `Gt`, `Kt = Gt / (3 (1 - 2 nu) / (2 (1 + nu)))`. |
| `h0` | Plastic modulus constant in `b0 = G0 h0 (1 - c_h e) / sqrt(p/p_a)`. |
| `c_h` | Plastic modulus constant in the same expression; the product `c_h e` is limited to `0.99999`. |
| `n_b` | Bounding surface exponent in `M_b = M_c exp(-n_b psi)`. |
| `A0` | Dilatancy constant in `A_d = A0 (1 + max(Fab:n, 0))`. |
| `n_d` | Dilatancy surface exponent in `M_d = M_c exp(n_d psi)`. |
| `z_max` | Parameter of the fabric evolution term `h_fab = -c_z <mtrR> (z_max n + z)`. |
| `c_z` | Rate constant of the fabric evolution term. |
| `bulk_w` | Pore-water bulk modulus; adds `bulk_w` times the volumetric strain increment to the pore pressure and to the normal stiffness. Use `0` for drained loading. |
| `ptmult` | Mean-stress shift `ptmult * p_a` subtracted from the normal stresses before the law and added back; a stabilisation parameter. |
| `e` | Initial void ratio used when the void ratio slot `hisv6` is at or below `0.001`; a value above `5` is read as `10 + psi` for an initial state parameter `psi`. |

Typical values of the Nevada sand case are used in the example: `p_a = 101`, `e0 = 0.834`,
`lambda = 0.019`, `xi = 0.7`, `M_c = 1.25`, `M_e = 0`, `mm = 0.01`, `G0 = 125`, `nu = 0.05`,
`h0 = 7.05`, `c_h = 0.968`, `n_b = 1.1`, `A0 = 0.704`, `n_d = 2.1`, `z_max = 4`, `c_z = 600`,
`bulk_w = 0`, `ptmult = 1`, `e = 0.70`.

## Example

One quad4 in plane-strain oedometric compression from an isotropic initial stress of `-100` at
1 % vertical strain, with the Nevada sand parameters. The lateral sides are fixed in `x` and
the top compresses in `y`. The vertical stress becomes several times larger in magnitude than
the lateral stresses, and the void ratio `hisv6` falls from `0.70` to about `0.651`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
materi_strain_total
materi_history_variables 36
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 -ra 1 2 3 4 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 -ra 3 4 -ra -vely
bounda_time 2 0. -0.01 1.e10 -0.01
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_plasti_sanisand 0 101.0 0.834 0.019 0.7 1.25 0.0 0.01 125.0 0.05 7.05 0.968 1.1 0.704 2.1 4.0 600.0 0.0 1.0 0.70
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_timestep 20 0.1 1.
end_data
```

## Output

The stress is updated in the integration points. The history slots are the state of the model:
`hisv0` to `hisv5` hold the back stress, `hisv6` the void ratio, `hisv7` to `hisv12` the
fabric, `hisv14` to `hisv19` the back stress at the last reversal and `hisv28` the pore
pressure. The other slots hold internal variables and post-processing values of the kernel.

## Notes

- `db_records.cc` `db_records_initialize()` defines the record as 19 `DOUBLE_PRECISION` values
  of class `MATERI` that require `GROUP_TYPE`. `check.cc` `check()` requires `materi_stress`
  and `materi_history_variables`.
- `hypoplas.cc` `hypoplasticity()` reads the 19 values with `db_get_check()`, maps the 36
  history slots to the kernel state and calls `sanisand.c` `sanisand_umat()`. The parameter
  conversions of `M_c` and `M_e` are in `sanisand.c` `check_parms_DM()`. A severe kernel error
  stops the run with `Error: severe error in SANISAND.`
- The kernel integrates the strain increment with adaptive substepping and a yield tolerance of
  `1e-6`. A value of `bulk_w` above zero adds the pore pressure term for undrained loading; the
  other parameters are used as listed above.
- No validation input for this law is registered in `validation-suite/`.

## Differences with the Professional version

None known.

## See also

- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_minimum_void_ratio](group_materi_plasti_hypo_minimum_void_ratio.md)
- [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md)

## History

The law is a pure-C port of the reference Fortran UMAT of Dafalias and Manzari (2004) and is
called from the hypoplasticity dispatch of the material update.
