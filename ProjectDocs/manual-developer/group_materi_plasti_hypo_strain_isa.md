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

## Integration scheme (= Professional 02-08-2026, measured)

1. `hypo_isa_substep` integrates `h`, `c` and `eacc` over the strain
   increment of the whole time step, in sub-increments of at most
   `1e-3 R` (`hypo_isa_increment`). A sub-increment that starts inside the
   locus and leaves it is split at the surface.
2. The stiffness state (`N`, `rho^chi`, `y_h`, elastic fraction) is taken
   from the end state.
3. `hypo_` integrates the stress in at least two substeps (then the usual
   2 % halving) with that state; `sigma_` applies `m_R L` to the elastic
   fraction and `m (L + rho^chi Nhyp N)` to the plastic rest.

Measured alternatives (scratch probes on the Professional `hypo10` test and
own variants): start-of-substep stiffness gave lateral strain 0.26 % off,
one stress substep 0.19 % off in the elastic case; the scheme above gives
lateral strain within 0.1 % (elastic case exact) when the Professional eacc
rate is used.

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

## Differences with the Professional (class D, owner 2026-11-30)

- ISA-EACC-RATE: the Professional eacc grows about ten times faster
  (fitted 9.84-9.97); with a factor 10 the GNU matches its lateral strain
  within 0.1 % and the `hypo10` target. The GNU keeps the published rate.
- ISA-REYIELD: at the re-yield after a reversal the Professional moves `c`
  against the published rate and accumulates more `eacc`. The difference
  remains with the Professional eacc factor, so it is not explained by
  the eacc rate alone.
## Open

- `incremental_driver` keeps the syntax-only exit
  ([incremental_driver_isa_parse_only](incremental_driver_isa_parse_only.md)):
  the driver has no hypoplastic dispatch.

## Tests

`validation-suite/test-2026/group_materi_plasti_hypo_strain_isa1` (monotonic),
`_isa2` (elastic, = Professional), `_isa3` (one cycle), `_isa_error1`
(no ISA dofs), `_isa_error2` (Masin law).
