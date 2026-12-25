# group_groundflow_nonsaturated_vangenuchten

Defines the van Genuchten parameters for non-saturated ground water flow in an element group.

**Status:** complete

## Description
Sets the van Genuchten parameters of the unsaturated flow law for one element group. The law makes saturation, relative permeability and storage capacity depend on the pore-pressure head at each integration point.

The pore pressure at a point is built from the hydraulic head dof:
```
p     = h - density * g_vert * z
|g|   = sum over space directions of |force_gravity component|
phi_p = -p / (density * |g|)
```
Here `h` is the `pres` dof, `z` is the coordinate along the last space axis and `g_vert` is the last gravity component. Compression is negative in this program, so `p <= 0` means water under pressure: the point is saturated, `S = Ssat` (clamped to 0..1), the relative permeability factor is 1, and no extra capacity is added. Suction `p > 0` reduces the saturation:
```
S    = Sresidu + (Ssat - Sresidu) * (1 + (ga * |phi_p|)^gn)^((1 - gn) / gn)
Se   = (S - Sresidu) / (Ssat - Sresidu)
krel = Se^gl * (1 - (1 - Se^(gn / (gn - 1)))^((gn - 1) / gn))^2
```
`S` and `Se` are clamped to 0..1. `krel` is clamped at 0 and then at the floor from [group_groundflow_nonsaturated_eps_permeability](group_groundflow_nonsaturated_eps_permeability.md), whose default is `1.e-4`. At suction the permeability of each direction is multiplied by `krel`, and the capacity becomes `csat + porosity * (-dS/dphi_p)` using the analytic derivative. The negated derivative is positive for the saturation curve above.

The law is skipped when `density * |g|` is zero or negative. The pressure used by this law is calculated directly from the head and is not capped by `groundflow_total_pressure_limit`. The nodal `groundflow_saturation` is the volume-and-shape weighted average of the integration-point values, recovered in `groundflow()`, and is updated only while the law is applied.

When the record is absent the group keeps the saturated law. The law is gated by `groundflow_nonsaturated_apply` (default `-yes`); [control_groundflow_nonsaturated_apply](control_groundflow_nonsaturated_apply.md) can override it per step. The input check requires the `groundflow_pressure` and `groundflow_saturation` unknowns, and `group_type` must exist at the same group index. Saturated capacity and permeability are usually also required, and the porosity comes from `group_groundflow_porosity` (also accepted as `group_porosity`; zero if absent).

## Syntax
```
group_groundflow_nonsaturated_vangenuchten <element_group> <Sresidu> <Ssat> <ga> <gl> <gn>
```
`<element_group>` is the element-group index; the five parameters are double-precision values in the order `Sresidu`, `Ssat`, `ga`, `gl`, `gn`. Exactly five values are required.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `Sresidu` | Residual saturation, non-negative and below `Ssat`. |
| `Ssat` | Saturated saturation (normally 1.0; less with trapped air). |
| `ga` | van Genuchten scale constant in the suction term. |
| `gl` | Mualem exponent of the relative-permeability factor. |
| `gn` | van Genuchten shape exponent; the formula divides by `gn - 1`. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_saturation
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
node 7 0 3
node 8 1 3
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element 3 -quad4 5 6 7 8
group_type 0 -groundflow
group_groundflow_capacity 0 1
group_groundflow_permeability 0 0.1 0.1
group_groundflow_nonsaturated_vangenuchten 0 0.1 1 0.1 1 2
group_porosity 0 0.5
groundflow_density 2
force_gravity 0 -10
bounda_dof 0 -ra 1 8 -ra -pres
bounda_time 0 0 -20 100 -20
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The column has a uniform head of -20 and a water weight of 2 times gravity -10, so the pore pressure rises from -20 at the bottom to suction above. Inspect `gsat`; it is 1 at the bottom and drops where suction reduces the integration-point saturation, starting at the level where the pore pressure becomes positive.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of fixed length five in class `GROUNDFLOW`, with `group_type` required at the same index. `groundda.cc` `groundflow_data()` reads it with a fixed-length check and applies the formulas above at each integration point; `groundfl.cc` `groundflow()` recovers the nodal saturation. The input check requires the `groundflow_pressure` and `groundflow_saturation` unknowns. The default relative-permeability floor is `1.e-4` in this program and in the Professional; see [group_groundflow_nonsaturated_eps_permeability](group_groundflow_nonsaturated_eps_permeability.md). The non-linear law can be difficult to converge; check the residual ratio output and consider inertia, or run saturated only with `groundflow_nonsaturated_apply -no`.

## Differences with the Professional version
- [VG-KREL](../DIVERGENCES-PROFESSIONAL.md): under a real suction this program applies the Mualem formula shown above, as both manuals state. The Professional uses an exponential factor instead.
- [VG-GSAT-MIXED-GROUPS](../DIVERGENCES-PROFESSIONAL.md): at nodes shared with groundflow elements that have no van Genuchten law, this program recovers the nodal saturation only from the van Genuchten elements; the Professional smooths it in the other groundflow elements, making the result depend on the iteration count.
- [VG-POST-CALCUL](../DIVERGENCES-PROFESSIONAL.md): the law works here without `post_calcul -groundflow_pressure -total_pressure`; the Professional stops with an input error unless that post-calculation item is present.
