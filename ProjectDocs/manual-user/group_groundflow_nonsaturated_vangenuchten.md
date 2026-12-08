# group_groundflow_nonsaturated_vangenuchten

## Description

Parameters of the van Genuchten non-saturated ground water flow model. The
saturation is a function of the pore-pressure head:

```
p     = h - density * g_vert * z
phi_p = -p / (density * |g|)
S(phi_p) = Sresidu + (Ssat - Sresidu) * (1 + (ga*|phi_p|)^gn) ^ ((1-gn)/gn)
```

`p` is the total (pore) pressure at the integration point, computed from the
`pres` dof, which is the hydraulic head `h` in pressure units (`z` is the
vertical coordinate, `g_vert` the vertical gravity component). Pressure is
negative in compression, so `p <= 0` is water under pressure: the point is
saturated (`S = Ssat`, `krel = 1`, no extra capacity). Only a suction `p > 0`
desaturates. In a hydrostatic column the saturation is 1 below the water
table and falls with the height above it.

The nodal `groundflow_saturation` is the weighted average of the
integration-point values (weight volume times shape function). It is updated
only while the law is applied.

The total capacity is the saturated capacity plus a non-saturated part, and the
total permeabilities are a relative factor of the saturated ones:

```
c  = csat + n * dS/dphi_p
ki = krel(S) * ksat,i
```

with the effective saturation and the relative permeability (Mualem):

```
Se   = (S - Sresidu) / (Ssat - Sresidu)
krel = Se^gl * (1 - (1 - Se^(gn/(gn-1))) ^ ((gn-1)/gn)) ^ 2
```

Requires the saturated `group_groundflow_capacity` and
`group_groundflow_permeability` as usual, the porosity in
`group_groundflow_porosity`, and `groundflow_saturation` initialised in the
initialisation part.

## Usage

```
group_groundflow_nonsaturated_vangenuchten <element_group>
    <Sresidu> <Ssat> <ga> <gl> <gn>
```

## Parameters

| Parameter   | Meaning                                                     |
|-------------|-------------------------------------------------------------|
| `element_group` | Element group, see `element_group`.                    |
| `Sresidu`   | Residual saturation.                                         |
| `Ssat`      | Saturated saturation (normally 1.0; less with trapped air). |
| `ga`        | van Genuchten constant `ga`.                                 |
| `gl`        | van Genuchten constant `gl` (exponent of the relative permeability). |
| `gn`        | van Genuchten constant `gn`.                                 |

## Example

```
group_groundflow_nonsaturated_vangenuchten 0
                        0.1
                        1.0
                        0.1
                        1.0
                        2.0
```

## Example: hydrostatic column

`validation-suite/test-2026/groundflow_vangenuchten_column1.dat`: three quad4
elements, uniform head `pres -20`, `groundflow_density 2`, gravity `-10`. The
pore pressure is -20 at the bottom and +20 per unit height above. The nodal
saturation is 1 / 0.99963 / 0.99482 / 0.98753 at y = 0 / 1 / 2 / 3, the same
as the Professional.

## Differences with the Professional version

- The saturation is the same as the Professional 02-08-2026 (12 digits).
- The relative permeability under a real suction is not (class D row
  VG-KREL in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`). GNU applies the
  Mualem formula above, as both manuals state. The Professional applies
  `krel = exp(-c * ga * phi_p)` instead, with a factor `c` that depends on
  `gl` and `gn` (4.46 for `gl` 0, `gn` 2) and almost vanishes for `gn` >= 4,
  which is not physical. GNU keeps the manual formula.
- The nodal saturation of nodes touched by elements without an applied
  van Genuchten law differs (class D row VG-GSAT-MIXED-GROUPS). GNU
  recovers the nodal value only from the van Genuchten elements: a node of
  other elements keeps its value. The Professional smooths the nodal
  saturation in every other groundflow element, iterations + 1 times per
  step, also with `groundflow_nonsaturated_apply -no`, so its result
  depends on the number of iterations. Example:
  `validation-suite/test-2026/groundflow_vangenuchten_mixed_groups1.dat`.
- The default floor of `krel` is `1.e-4` in both programs
  (`group_groundflow_nonsaturated_eps_permeability`).
- The Professional stops with an input error unless `post_calcul
  -groundflow_pressure -total_pressure` is in the input. GNU does not need it
  (row VG-POST-CALCUL).

Since the van Genuchten law is highly non-linear, convergence may be hard;
check `post_node_rhside_ratio` and consider including inertia. Use
`groundflow_nonsaturated_apply -no` or
`control_groundflow_nonsaturated_apply -no` to run saturated only.
