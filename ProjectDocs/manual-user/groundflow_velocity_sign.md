# groundflow_velocity_sign

## Description

Sign convention of the groundflow (Darcy) velocity when the
`groundflow_velocity` unknown is initialized.

The Professional manual (section 8.2, "Groundflow velocities") defines

```
v_i^g = k_ij * dh/dx_j
```

that is, the groundflow velocity follows from the permeability times the
**positive** gradient of the hydraulic pressure head `h` (the
`groundflow_pressure` dof, label `-pres`).

This matters when the groundflow equation is coupled with heat transport
(`-groundflow -condif`): the convection velocity of the temperature
equation is exactly the groundflow velocity (manual 8.3, "Heat transport
in ground water flow"). If the sign of the velocity is inverted, the
convection direction is inverted and an upwind node gets the downstream
temperature instead of the upstream one.

GNU (from the sfnet 2014 sources) had this term negated by a 2013 change
(`-pe*grad(h)`). The sign is now the Professional one (`+pe*grad(h)`), so
a coupled `-groundflow -condif` model produces the same upwind direction
as the Professional binary.

## Usage

The velocity is a solved dof; it is switched on by listing
`groundflow_velocity` in the initialisation block. No record has to be
set for the sign: it is the built-in convention.

```
groundflow_pressure
groundflow_velocity
condif_temperature
end_initia

group_type 0 -groundflow -condif
group_groundflow_permeability 0 10.
group_condif_density 0 1.0
group_condif_capacity 0 1.0
group_condif_conductivity 0 0.1
```

## Parameters

None. The velocity value is determined by `group_groundflow_permeability`
and the head gradient.

## Example

`condif5` (sfnet corpus): a 1D column with nodes at x=0,1,2. The head is
prescribed as `-2, -1, 0` at the three nodes, so `dh/dx = +1`. With
`k = 10` the groundflow velocity is `+10` and the temperature
prescribed `1` at x=0 is convected to the middle node, which reaches the
target `temp = 1.0`. Before the fix the velocity was `-10`, the upwind
node was x=2 (`temp = 0`), and the middle node settled at `1.1e-16`.

```
bounda_dof 0  1 -temp
bounda_time    0  0. 1. 100. 1.
bounda_dof 1  3 -temp -pres
bounda_time    1  0. 0. 100. 0.
bounda_dof 2  1 -pres
bounda_time    2  0. -2. 100. -2.
bounda_dof 3  2 -pres
bounda_time    3  0. -1. 100. -1.

group_groundflow_permeability 0  10.
group_condif_conductivity     0  0.1
```

Result: node dofs `temp/gvelx/pres` = `1,10,-2` / `1,10,-1` / `0,10,0`,
identical to the Professional binary.

## Differences with the Professional version

- **`gvelx` in the interface-coupled groundflow path (`groundflow_interface`)**
  (C2, closed = Professional 2026-11-28). The Professional 02-08-2026 and
  the GNU give the same velocities and pressures: gvelx = gvely = 0 with
  the default `groundflow_total_pressure_limit` (dry-zone rule) and gvelx
  -1.99960204e-6 with the limit 1.e10 (sign of the manual, `v = k dh/dx`).
  The former residual compared an older GNU (-1.99962e-6) with an archived
  dump of another Professional version (+1.99960e-6). Tests
  `test-2026/groundflow_interface_velocity1` and `_velocity2`.
- **groundflow `pres` dof datum** (AUDIT K09, resolved 2026-11-25). The
  `pres` dof now equals the Professional value, the head in pressure units
  (`pres = p_total + rho*g_vert*z`); before, the GNU stored the pressure
  (`ground4` pres 0 where the Professional gives 500). Total pore pressure
  and stresses were and stay identical. The van Genuchten saturation reads
  the total pore pressure since 2026-12-03 (= Professional); two related
  terms still read the raw dof (open row VG-SUCTION-DOF). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

Resolved (F4 T1, 2026-10-09): the groundflow velocity is 0 where the
calculated total pressure reaches `groundflow_total_pressure_limit`
(default 0, manual 6.587), as in the Professional 02-08-2026. Corpus
`ground1` now gives `gvely` 0 like the Professional (-0.05 with
`groundflow_total_pressure_limit 1.e10`). The former deliberate divergence
K10 rested on a wrong premise and was reversed by the project owner on
2026-10-07. See [groundflow_total_pressure_limit](groundflow_total_pressure_limit.md).
