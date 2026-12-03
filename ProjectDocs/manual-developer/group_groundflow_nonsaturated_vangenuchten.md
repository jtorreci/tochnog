# group_groundflow_nonsaturated_vangenuchten

## Files and functions

- `groundda.cc`, `groundflow_data()`. The law is evaluated at the
  integration point when `GROUP_GROUNDFLOW_NONSATURATED_VANGENUCHTEN` is
  active and the `groundflow_nonsaturated_apply` /
  `control_groundflow_nonsaturated_apply` switches are `-yes`:
  ```c
  pres = new_unknowns[pres_indx] -
    dens * force_gravity[ndim-1] * coord_ip[ndim-1];   // total pore pressure
  head = -pres / ( dens * gravity );
  if ( pres > 0. ) {          // suction: van Genuchten, krel, extra capacity
    S = vg[0] + (vg[1]-vg[0]) * pow( 1. + pow( vg[2]*fabs(head), vg[4] ),
      (1.-vg[4])/vg[4] );
    ... pe[idim] *= krel;  C += por * dS;
  }
  else S = vg[1];             // water under pressure: saturated
  if ( saturation ) *saturation = S;
  ```
  `vg[0..4] = {Sresidu, Ssat, ga, gl, gn}`. `por` comes from
  `GROUP_GROUNDFLOW_POROSITY`, `dens` from `GROUNDFLOW_DENSITY`, and
  `gravity` is the sum of the absolute components of
  `force_gravity_calculate()`.
  The new optional argument `double *saturation` (default `NULL`) returns
  the point saturation. It stays unset when the law is not applied.
- `groundfl.cc`, `groundflow()`. It passes `&saturation_ip` and assembles
  the nodal recovery of the `groundflow_saturation` dof:
  `element_rhside += volume * h_lump * (S_ip - S_node_old) / dtime`.
  `S_node_old` is the `VERSION_NORMAL` nodal value of that node. It is
  not the old value interpolated to the point.
- `general.cc`. It gives `GROUNDFLOW_SATURATION` the unit lumped inertia
  (`-volume*h*(new_node - old_node)/dtime` on the right-hand side,
  `volume*h/dtime` on the diagonal). With the numerator above, the
  increment that `dof.cc` applies is exactly the weighted average minus the
  current nodal value. The node therefore ends at
  `sum(volume*h*S_ip) / sum(volume*h)`.
- `database.cc`. Keyword registration: type `DOUBLE_PRECISION`,
  `data_length = 5`, `data_class = GROUNDFLOW`.
- `check.cc`. It requires `groundflow_pressure` and `groundflow_saturation`.

## Implementation details

- The `pres` dof is the hydraulic head in pressure units (K09). The total
  pore pressure is `p = h - rho*g_vert*z`, as in
  `groundflow_phreatic_coord()`. Here it is not capped by
  `groundflow_total_pressure_limit`: the Professional desaturates above the
  water table, where the capped pressure would be 0.
- With the compression-negative convention, `p <= 0` is saturated (the
  Professional prints exactly 1 at the bottom of a hydrostatic column; with
  `|phi_p|` of a negative p it would be below 1).
- The saturation recovery was measured against the Professional 02-08-2026
  (VG-SUCTION-DOF, 2026-12-03). In a 3- or 4-element hydrostatic column the
  nodal values agree to 12 digits, which fixes both the point rule and the
  `volume*h` weights.
- An earlier draft used the IP-interpolated old value in the numerator. That
  value does not match the nodal old value of the `general.cc` inertia
  term, so the dof drifted over the time steps (S = 1.00087 at a bottom
  node after 10 steps).
- Edge cases: `S`, `Se` and `krel` are clamped to `[0,1]`;
  `eps_permeability` from `group_groundflow_nonsaturated_eps_permeability`
  floors `krel`; nothing is evaluated when `dens*gravity==0`.

## Verification

- `test-2026/groundflow_vangenuchten_column1`: hydrostatic column over 3
  time steps. The targets are the Professional nodal saturations. It fails
  on the base binary and passes with the change.
- `test-2014/groundflow_vangenuchten`: p <= 0 everywhere, so S = 1 and the
  head is linear (node 3 pres -5), the same as the Professional. The former
  target 0.7364 read the head as the pressure.
- `test-2014/groundflow_nonsaturated_off`: unchanged, gsat 0 as in the
  Professional.

## Pending

- VG-KREL: the Professional relative permeability under suction does not
  follow the manual Mualem formula. Python model:
  `krel = Se^gl (1-(1-Se^(gn/(gn-1)))^((gn-1)/gn))^2` with the 2x2 Gauss
  average reproduces GNU exactly. The Professional values are not
  reproduced by k^2, the element centre, the nodal saturation, Se or S.
  Next step: one-element k(p) probes.
- VG-SUCTION-DOF residual: `group_groundflow_permeability_vertical_stress`
  (`sig - pres`) and the interface crack term still read the head dof.
- `gravity` as the sum of absolute components is a simplification for
  rotated gravity vectors.
