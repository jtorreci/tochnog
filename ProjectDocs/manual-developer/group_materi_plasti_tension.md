# group_materi_plasti_tension (developer)

## Where

- Yield and flow value: `plasti_rule()` in `plasti.cc` (Rankine, or the norm
  with `group_materi_plasti_tension_norm -yes`, C116).
- Corner return: `multi_surface_dir()` in `stress.cc`, called by
  `set_stress()` in the first plastic iteration (C200, 2026-12-17).
- Shared helpers in `stress.cc`: `mohr_coul_law_data()` (phi, c, psi with the
  wall factor) and `mohr_coul_principal()` (sorted principal stresses, axes,
  elastic stiffness in these axes). `mohr_coul_edge_dir()` uses them too.

## The defect (C200)

The driver returns to the law with the largest f along one fixed direction,
then evaluates all laws again and restarts. At a tension corner:

1. The return of one principal stress lowers the others by D12/D11, so the
   next restart ends below the corner. The end state is admissible but is not
   the solution.
2. For nearly equal principal stresses the round-off selects the first plane.
   Integration points with the same strain got different stresses. The node
   stress is extrapolated from them, so it could leave the surface without a
   warning. This is what C200 reported as "ends off the surface"; every
   integration point was admissible.

The Professional 02-08-2026 has defect 1.

## The return

In the sorted principal space the planes are the 6 of Mohr-Coulomb (if the
group has one such law) and the 3 of the tension law. Sets of 1, 2 and 3
planes are tried in that order. For a set, `A g = f` with
`A_ij = a_i . D b_j` (Cramer's rule) gives the multipliers. The first set with
non-negative multipliers and no violated plane is the solution.

| Return value | Meaning |
|---|---|
| 0 | not applicable, or the one-plane return of the governing law is right |
| 1 | `dir` is the plastic strain increment of the solution |
| 2 | one plane, or only Mohr-Coulomb planes: `plasti_type` is changed to that law and its usual return applies |

For 1 the driver starts with `lambda = |dir|/deps_size`, the exact value for a
constant elastic stiffness `C`, and converges in the next iteration.
`plasti_type` must be a law with an active plane, because the driver checks
its f.

When the next iteration is not on the surface, or another plane of the corner
is violated, the return is dropped (`corner_off`) and the stress update starts
again with one plane at a time. This happens when the stress change is not
`C` times the plastic strain: hyperelasticity, kinematic hardening. The result is then admissible as before C200, and in most
cases the same; return value 2 can still select another first plane.

`C` here is the stiffness of the return, `C_return` in `set_stress()`: the
elastic stiffness plus `1/compressibility`, and condensed for zero normal
stress with a membrane (C206, see
[group_materi_membrane](group_materi_membrane.md)). Drucker-Prager in the same
group joins as a nonlinear surface (C205, see
[group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)).

The return is not tried with Lade elasticity (`C` follows the previous
iterate, so a failed try would spoil the restart) and with viscosity by name
(one of the corner laws can be viscoplastic).

## Principal stresses in the yield check

`yield_principal_stresses()` (`plasti.cc`) gives the principal stresses of the
Mohr-Coulomb and tension laws. `matrix_eigenvalues()` has an error of about
1e-7 of the stress at a double eigenvalue, which is where edges, apexes and
corners end, against a yield tolerance of 1e-9. For stresses that are large
numbers (Pa) a correct state was iterated up to the cap of 20000 and reported
as unconverged. When two values are closer than `EPS_EQUAL_PRINCIPAL` the
Jacobi rotation is used; otherwise the result is unchanged. This also closed
C201.

If the tensile apex `c cot(phi)` is at or below `sig_t`, the tension law can
never act and the Mohr-Coulomb law governs.

## Hardcoded parameters

- `EPS_CORNER_DET` 1e-10: relative limit of a singular set.
- `EPS_CORNER_F` 1e-10: violation accepted on the other planes, relative to
  the trial stress.
- `EPS_EQUAL_PRINCIPAL` 1e-3 (`plasti.cc`): relative distance below which the
  principal stresses are computed with Jacobi.

## Pending

- Sets with only Mohr-Coulomb planes keep the return of C188 / C199, which is
  approximate in the outer half of the edge zone.
- Lade elasticity (BACKLOG C203, closed 2026-12-19 as a known limitation):
  `multi_surface_dir()` is skipped when `lade_active` (`set_stress`,
  `stress.cc`), because C follows the stress. Restarting the corner return
  with the stiffness of the returned stress, as the C119 loop does for di
  Prisco, diverged (46 of 63 probe paths, stresses around 1e5). A fix needs an
  implicit return that solves the stress, the multipliers and C(sigma)
  together. Not done (owner): the shared driver matches the Professional for
  every other law. Points left off the surface are reported by the C187
  iteration-cap warning.
- Norm criterion, viscoplasticity and other laws (von Mises, cap) are not in the plane set.

## Verification

Independent Python Koiter return (all sets of at most 3 planes). Random strain
paths of one hex8, also in rotated axes, 1 / 4 / 10 steps.

| Cases | Error above 1e-3 c, before | now |
|---|---|---|
| 400, classic Mohr-Coulomb + tension | 258 | 30 |
| 115, hardening-softening + tension | 76 | 12 |

All remaining cases pass through a stage with two Mohr-Coulomb planes (see
Pending). Node stresses outside a surface: 19 of 400 before, 0 now (one
homogeneous element; on a mesh the extrapolation to the nodes can still leave
the surface). Free
lateral face, 1 and 10 steps, 10 iterations per step: error below 1e-10.

Existing inputs (133 with a tension or Mohr-Coulomb record, 36 with tension):
two change beyond round-off; about 40 change by up to 1e-8 of the stress
(principal stresses near equal values). `group_materi_plasti_tension_rankine1` by 6e-5
(sigzz -5.7e-5 before, exactly 0 now). `group_materi_plasti_tension_small_stress1`
had the Professional value sigxx 3.33e-5 as target, below the strength although
its plastic strain grows; the target is now the analytic 5e-5.
