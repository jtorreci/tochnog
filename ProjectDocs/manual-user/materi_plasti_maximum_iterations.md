# materi_plasti_maximum_iterations

## Description

Plasticity iterates at integration point level until the stress is back on
the yield surface. `materi_plasti_maximum_iterations` (manual Professional
6.804) caps the number of those iterations for all element groups.
`group_materi_plasti_maximum_iterations` sets the cap for one element group
and wins over the global record for that group.

Raise the cap when results of a calculation with very heavy plasticity look
inaccurate. Lower it to stop slow or non-converging plasticity loops early:
when the cap is reached, the last iterate is used and the calculation goes on.

## Warning at the end of the calculation

When integration points still were at the cap in the accepted state of a time
step, the calculation prints at its end:

```
Warning: the plastic iterations reached the maximum of 20000 in 2 time step(s).
Warning: at most 1 integration point(s) in one step; last at time 0.54, element 5.
Warning: the stress of these points can be off the yield surface.
```

Check the results near that element; smaller time steps usually help. Points
that reach the cap only in an earlier equilibrium iteration of a step are not
counted. `check_warning -no` hides the message. Nonlocal viscoplastic groups
(two iterations by design) and the incremental laws (`camclay_incremental`,
`tskh`, `aitskh`) are not counted.

## Convergence tolerance

The yield value must come below 1e-6, in the units of the calculation. For the
laws written in principal stresses (`mohr_coul`, `mohr_coul_hardening_softening`,
`mohrcoul`, `tension`, `compression`, `stress` and the apex of `druckprag` and
`matsuokanakai`) the tolerance is at least 1e-9 times the size of the stress,
so a calculation in Pa converges as one in kPa. In a group with several laws
each law is checked with its own tolerance. Units in which the strengths are
close to 1e-6 give inaccurate results, also in the Professional.

## Syntax

```
materi_plasti_maximum_iterations  maximum_iterations
group_materi_plasti_maximum_iterations  index  maximum_iterations
```

| Parameter | Meaning |
|---|---|
| `maximum_iterations` | Maximum number of plastic iterations per integration point; at least 1. |
| `index` | Element group (`group_materi_plasti_maximum_iterations` only). |

Without either record the cap is 20000 (manual default), 30 for
viscoplastic groups and 2 for nonlocal viscoplastic groups. A loop that
converges earlier never reaches the cap.

## Example

Mohr-Coulomb square in compression, capped at one iteration: the return
to the yield surface is not reached and sigyy stays elastic.

```
group_materi_plasti_mohr_coul 0 0.5 1. 0.
materi_plasti_maximum_iterations 1
```

Tests: `validation-suite/test-2026/materi_plasti_maximum_iterations1`
(cap 1, sigyy -21.978), `materi_plasti_maximum_iterations2` (group 1000
wins over global 1, sigyy -3.3935) and
`materi_plasti_maximum_iterations_error1` (0 is an error);
`materi_plasti_maximum_iterations_default1` (the warning with the default
cap 20000 on the sfnet examp16 foundation); `plasti_tolerance_relative1`
(Mohr-Coulomb in Pa, no warning); `plasti_tolerance_multi_law1` (hardsoil
and compression in Pa); `plasti_cap_warning_incremental1`.

## Differences with the Professional version

- Default 20000 as the manual since 2026-11-06 (owner decision, BACKLOG
  C112; before: 1000).
- The Professional accepts 0 and runs as with 1; the GNU stops with an
  error (out-of-domain value).
- With the cap at 1 the Professional gives sigyy -21.9773 against the GNU
  -21.978: the iteration schemes differ in detail.
- `group_materi_plasti_maximum_iterations` is a GNU record; the
  Professional has only the global one.
