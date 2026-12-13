# post_calcul_static_pressure_height

Reference-height static pressure for the groundflow post-processing split
(manual Professional 6.921): when no groundwater level applies to a node, the
static pressure of `post_calcul -groundflow_pressure -static_pressure` is
determined relative to a reference height instead:
`p_static = rho * g * (height_ref - coord_vertical)`.

Record values: region triples `coord_min coord_max height_ref` along the
VERTICAL coordinate; several regions can be given. A node belongs to the first
region that contains its vertical coordinate; nodes outside every region keep
the phreatic-level behavior (static 0 when no level is defined).

The region ONLY gives the static pressure of the split; the total pressure
is always `p_total = pres - rho*g_vert*z` (the `pres` dof is the
Professional head in pressure units, K09) and the dynamic pressure is
`p_total - p_static`. Before K09 (2026-11-25) the GNU added the static to
the dof as total (a probe gave -90 where the Professional gives -40).

```
post_calcul -groundflow_pressure -total_pressure -groundflow_pressure -static_pressure
post_calcul_static_pressure_height 0. 1. 123.
post_calcul_static_pressure_height_element_group -all
```
Unlocks ground13 (st_pres = -1220 EXACT; the corpus test now passes fully
with the `bounda_dof -topres` total-pressure prescription, see bounda_dof).
