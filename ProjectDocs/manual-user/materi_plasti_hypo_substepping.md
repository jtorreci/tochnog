# materi_plasti_hypo_substepping

## Description

The von Wolffersdorff hypoplasticity integrates each timestep in substeps,
with the same scheme as the Professional. It uses step doubling:
- one explicit step of the substep size is compared with two steps of half
  that size;
- the two-step result is kept when the two results differ by at most 0.1 %
  of the stress;
- otherwise the substep size is halved;
- a substep smaller than 0.2 % of the timestep is accepted without this
  check.

The intergranular strain (with or without ISA) is integrated once per
timestep, over the whole strain increment, and every substep uses its
end-of-step state.

The first trial is the whole timestep, so a timestep always takes at least
two half steps. The void ratio is updated once per timestep, from the
volumetric strain of the whole timestep. `hyhis1` reports the accepted
substep size. `materi_plasti_hypo_substepping -no` (manual Professional 6.803)
switches this accuracy substepping off, which is faster but less
accurate. `control_materi_plasti_hypo_substepping index switch` (6.149)
does the same for the timesteps of one `control_timestep` index and wins
over the global record. The default is `-yes`.

A substep in which the hypoplastic stress update fails is still halved
with `-no`.

With `-no` every route, ISA included (since 2026-12-13), takes one stress
substep of the whole timestep (`hyhis1` = timestep), as the Professional.

## Syntax

```
materi_plasti_hypo_substepping  switch
control_materi_plasti_hypo_substepping  index  switch
```

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default) or `-no`. |
| `index` | `control_timestep` index (control record only). |

## Example

```
materi_plasti_hypo_substepping -no
control_materi_plasti_hypo_substepping 20 -yes
```

Tests: `validation-suite/test-2026/materi_plasti_hypo_substepping1`
(biaxial test of the Professional `other/hypo1`: sigyy -863.716 instead of
-862.926), `materi_plasti_hypo_substepping2` (the control record wins) and
`hypo_step_doubling1` (the substepping scheme, equal to the Professional).

## Differences with the Professional version

- The intergranular strain (without ISA) is integrated once per time step
  with the Professional scheme since 2026-12-13 (`other/hypo2`-`4` equal to
  5e-9). The guard `hypo_wolff_igs_oedometer1` therefore follows the
  Professional at dt 1e-3 (-0.16291) instead of the converged -0.10466.

- The manual header shows `materi_plasti_hypo_substepping index switch`;
  the Professional 02-08-2026 rejects the index and accepts
  `materi_plasti_hypo_substepping switch`, as the GNU.
- The Masin routes follow the same scheme and the switch since 2026-12-13
  (`other/hypo7` with `-no` equal to the Professional to 1e-12), the clay
  law with structure included (since T10); `visco_jm`, a GNU extension
  without a Professional record, keeps its own integration.
- ISA with `-no` equals the Professional `other/hypo10` with `-no` to
  1e-10 in stress since 2026-12-13 (test `hypo_step_doubling_isa_no1`).
- With `-no`, `hyhis2` is the angle of the start-of-step stress and
  `hyhis6` the end-of-step density index, as the Professional (since
  2026-12-13), except a step that starts in tension, where the
  Professional leaves a stale `hyhis2` (DIVERGENCES
  HYPO-NO-HYHIS2-TENSION).
- A stress whose deviator is almost zero (tr(dev(T/trT)^2) below 1e-9) is
  treated as isotropic, as the Professional, since 2026-12-13 (the ISA
  cycle with `-no` equals it to 1e-9, test `hypo_step_doubling_isa_no2`).
