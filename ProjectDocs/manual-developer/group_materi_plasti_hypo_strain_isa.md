# group_materi_plasti_hypo_strain_isa (developer)

ISA extension of the intergranular strain for the von Wolffersdorff kernel
(`hypo.c`). Feature document: `odd/tasks/isa-hypo.md`.

## Equations

Source: the numgeo theory manual, "Hypoplasticity + ISA"
(j-machacek.github.io/numgeo). The papers (Fuentes & Triantafyllidis 2015,
IJNAMG 39:1235; Poblete et al. 2016, Acta Geotech 11:1263; Fuentes et al.
2020, Acta Geotech 15:1513) were not accessible. No reference code was used.

```
F_H = |h - c| - R/2,   N = (h - c)/|h - c|
elastic (F_H < 0, or N:de <= 0):  dh = de
plastic: c_b = R/2 de/|de|,  cbar = b_h (c_b - c)/R
         dlambda = N:de/(1 + N:cbar),  dh = de - dlambda N,  dc = dlambda cbar
rho = 1 - |R N - h|/(2R),  chi = chi_0 + eacc (chi_max - chi_0)
y_h = rho^chi <N:de>/|de|,  deacc = Ca/R (1 - y_h - eacc) |de|
M = m (L + rho^chi Nhyp N) plastic,  m_R L elastic,  m = m_R + (1 - m_R) y_h
```

Parameters: `R`, `m_R`, `beta_r` (= `b_h`) and `chi` (= `chi_0`) come from
`group_materi_plasti_hypo_strain_intergranular`; `chi_max` and `Ca` from
this record. `m_T` and `theta` are not used (no effect in the Professional
either, measured).

## Integration scheme (Professional 02-08-2026, decoded 2026-12-13)

Feature `hypo-step-doubling` T3, decoded from the Professional binary
(`calculate_materi_strain_intergranular`); `hypo.c` `hypo_isa_substep`:

1. Once per time step, over the whole strain increment: nsub = 1, 2, 4, ...
   sub-increments (at least `HYPO_ISA_NMIN` 10, at most `HYPO_ISA_NMAX`
   1999), doubled while the change of h or c in the last sub-increment
   exceeds `HYPO_ISA_TOL` 1e-3 of their norm (floor `HYPO_ISA_FLOOR` 1e-9).
2. Each sub-increment: elastic trial over the whole sub-increment; when
   plastic, a semi-implicit update L = N:D/(1+N:cbar),
   c += L dt cbar/(1+k), h += (D dt - g(h-c))/(1+g), k = L dt b_h/R,
   g = L dt/(R/2).
3. When the last sub-increment is plastic: c is put back on the surface
   (c = h - R/2 N), rho is computed, and chi, y_h and eacc are updated
   `HYPO_ISA_NITER` times.
4. Every stress substep uses the end state: plastic when the last
   sub-increment was plastic, otherwise `m_R L`.

The Professional repeats the update of step 3 ten times with substepping
(one time with `-no`), so its eacc grows about ten times faster than the
published rate. The GNU keeps one update (owner 2026-12-13, "Tasa
publicada"; `HYPO_ISA_NITER` 1).

Measured against the Professional `other/hypo10` (max relative difference,
sig / disp / epi / hyhis):
| GNU | sig | disp | epi | hyhis |
|---|---|---|---|---|
| former scheme | 1.2e-5 | 4.2e-4 | 0.90 | 2.0e-3 |
| new scheme, 10 updates | 1.2e-10 | 5.7e-9 | 1.1e-8 | 1.2e-8 |
| new scheme, 1 update (default) | 1.3e-5 | 4.7e-4 | 0.90 | 2.3e-3 |

So the whole remaining difference is the eacc rate.

Without step doubling (`materi_plasti_hypo_substepping -no`, nonlocal
search; feature task T9, 2026-12-13): the ISA state is integrated in one
sub-increment with one eacc update (as the Professional, which also does
one update with `-no`), and the stress in ONE substep of the whole time
step, as every other route (`hyhis1` = dtime, as the Professional). Until
T9 `hypo_` took two stress substeps dtime/2 for ISA under `-no`; that was
the whole 1.5e-4 difference. Relative difference to the Professional with
`-no` (sigyy / eacc), before -> after:
| input | sigyy | eacc |
|---|---|---|
| `_isa1` (= `other/hypo10`) | 8.2e-6 -> 1.2e-10 | 1.1e-3 -> 1.1e-8 |
| `_isa2` (elastic) | 1.6e-5 -> 2.6e-10 | 0 -> 0 |
| `_isa3` (cycle) | 1.5e-4 -> 1.8e-7 | 1.2e-8 |

Test `hypo_step_doubling_isa_no1` pins the Professional `_isa1` values.

The `_isa3` cycle with `-no` had a 1.8e-7 residual from the one step whose
start stress is almost isotropic (tr(dev(T/trT)^2) = 2.6e-10): `sigma_` set
cos3theta = 1 only below 1e-10, the Professional below 1e-9 (bracketed by
probes between 9.8e-10 and 1.07e-9). Since feature task T11 (2026-12-13,
owner decision) the GNU uses 1e-9 on every von Wolffersdorff route and
`_isa3` with `-no` agrees to 7.6e-10 (test `hypo_step_doubling_isa_no2`).
Under `-no` `hyhis2` and `hyhis6` follow the Professional rules since
2026-12-13 (not ISA specific, see `materi_plasti_hypo_substepping`).

## Data path

- Dofs: `materi_strain_isa_c` (6, `isac_indx`) and `materi_strain_isa_eacc`
  (1, `isaeacc_indx`), set in `input.cc`, defaults in `initia.cc`; element
  integration-point dofs (`input.cc` dof_element_dof list, `elem.cc` slot
  ranges); MATERI dof class in `general.cc`.
- `materi.cc` copies the old values into `new_unknowns` before
  `set_stress` (a group without ISA keeps them) and assembles
  `new - old` into the nodal right-hand side, like `epi`.
- `hypoplas.cc` reads `c` and `eacc` from `old_unknowns`, sets the
  thread-local `hypo_isa_*` globals for `hypo.c`, and writes the new values
  into `new_unknowns`. It stops with an error for ISA without von
  Wolffersdorff or without the three state records.
- `his[8]` (`hyhis7`) = `rho` of the last plastic state.

## Differences with the Professional (class D, owner 2026-11-30, 2026-12-13)

- ISA-EACC-RATE: the Professional updates chi, y_h and eacc ten times per
  step (decoded 2026-12-13), so eacc grows about ten times faster. With
  ten updates the GNU equals the Professional `hypo10` to 1e-10; the GNU
  keeps one update, the published rate.
- ISA-REYIELD: explained by the integration scheme (elastic trial over a
  whole sub-increment, c projected back onto the surface). The GNU now
  uses that scheme; the remaining re-yield difference comes from the eacc
  rate only.
## Open

- `incremental_driver` keeps the syntax-only exit
  ([incremental_driver_isa_parse_only](incremental_driver_isa_parse_only.md)):
  the driver has no hypoplastic dispatch.

## Tests

`validation-suite/test-2026/group_materi_plasti_hypo_strain_isa1` (monotonic),
(targets moved to the new scheme 2026-12-13),
`_isa2` (elastic, = Professional), `_isa3` (one cycle), `_isa_error1`
(no ISA dofs), `_isa_error2` (Masin law).
