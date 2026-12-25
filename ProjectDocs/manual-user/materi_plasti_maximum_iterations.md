# materi_plasti_maximum_iterations

Caps the number of plasticity iterations at each integration point.

**Status:** complete

## Description

The plasticity return of an integration point repeats until the stress
is back on the yield surface or the number of iterations reaches the
cap. `materi_plasti_maximum_iterations` sets that cap for all element
groups; `group_materi_plasti_maximum_iterations` sets it for one group
and wins over the global record for that group.

Raise the cap for calculations with strong plasticity where the default
may stop before the stress reaches the yield surface. Lower it to stop a
slow or non-converging plasticity loop early: when the cap is reached
the last iterate is kept and the calculation continues.

When integration points of the accepted state of a time step ended at
the cap, the program writes a warning at the end of the calculation:

```
Warning: the plastic iterations reached the maximum of 20000 in 2 time step(s).
Warning: at most 1 integration point(s) in one step; last at time 0.54, element 5.
Warning: the stress of these points can be off the yield surface.
```

The warning names the cap, the number of time steps, the largest number
of such points in one step and the last element and time. `check_warning
-no` hides the message. Points that reach the cap only in an earlier
global iteration of a step are not counted, and neither are the
incremental laws (`camclay_incremental`, `tskh`, `aitskh`) and the
nonlocal viscoplastic groups, which take two iterations by design.

The return counts as converged when the value of the yield function
falls below 1e-6, in the units of the calculation. A viscoplastic return
is accepted when its multiplier solves the rate law of the step,
`|lambda - rate| <= 1e-10 (|lambda| + |rate|)`; its stress may then stay
outside the yield surface. For the laws written
in principal stresses (`mohr_coul`, `mohr_coul_hardening_softening`,
`mohrcoul`, `tension`, `compression`, `stress`, and the apex of
`druckprag` and `matsuokanakai`) the tolerance is at least 1e-9 times
the size of the stress, so a calculation in Pa converges as one in kPa.
In a group with several laws each law is checked with its own tolerance.
Units in which the strengths lie close to 1e-6 give inaccurate results
in the Professional as well.

## Syntax

```
materi_plasti_maximum_iterations  maximum_iterations
group_materi_plasti_maximum_iterations  index  maximum_iterations
```

Without either record the cap is 20000, against 30 for viscoplastic
groups and 2 for nonlocal viscoplastic groups. A return that converges
earlier never reaches the cap.

## Parameters

| Parameter | Meaning |
|---|---|
| `maximum_iterations` | Maximum number of plasticity iterations at one integration point; at least 1. |
| `index` | Element group index (group record only). |

## Example

A Mohr-Coulomb square in compression with the cap set to one
iteration: the return cannot leave the elastic trial stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_plasti_mohr_coul 0 0.5 1. 0.
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.02 100 -0.02
control_timestep 0 0.1 1.
materi_plasti_maximum_iterations 1
target_item 0 -node_dof 4 -sigyy
target_value 0 -21.978 1.e-3
end_data
```

The axial stress at node 4 stays elastic at -21.978, and the run ends
with the three warning lines shown above.

## Notes

- The group cap is read first; only when the group has none does the
  global record apply. A value below 1 in either record stops the run
  with `Error: group_materi_plasti_maximum_iterations /`
  `materi_plasti_maximum_iterations must be at least 1.`.
- The warning counts the accepted state of a time step only, and keeps
  the lowest element number for the "last" line so the message does not
  depend on the thread order.
- Viscoplastic groups default to 30 iterations and nonlocal viscoplastic
  groups to 2; setting the record overrides both.

## Differences with the Professional version

- The default cap is 20000 as the manual states; the GNU had 1000
  before the owner decision recorded in row `PLASTI-MAX-ITER` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The Professional accepts a value of 0 and behaves as with 1; the GNU
  stops with an error.
- With the cap at 1 on this model the Professional gives sigyy -21.9773
  against the GNU -21.978: the iteration schemes differ in detail.
- `group_materi_plasti_maximum_iterations` is a GNU record; the
  Professional only has the global record.

## See also

- [check_warning](check_warning.md)
- `group_materi_plasti_maximum_iterations`
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [control_timestep](control_timestep.md)

## History

- 2026-11-06: default cap 20000 as the manual (owner decision, BACKLOG
  `C112`); before 1000.
- 2026-12-19: warning at the end of the calculation with the cap, the
  step count and the last element (BACKLOG `C187`); stress-relative
  tolerance for the principal-stress laws.
- Tests: `test-2026/materi_plasti_maximum_iterations1`,
  `materi_plasti_maximum_iterations2`,
  `materi_plasti_maximum_iterations_error1`,
  `materi_plasti_maximum_iterations_default1`,
  `plasti_tolerance_relative1`, `plasti_tolerance_multi_law1`,
  `plasti_cap_warning_incremental1`.
