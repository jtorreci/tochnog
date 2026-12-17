# matrix_eigenvalues

## Files and functions

`math.cc`, `matrix_eigenvalues( mat[9], eigenvalues[3] )`: eigenvalues of a
symmetric 3x3 matrix, unsorted. Used by the yield laws in principal stresses
(`plasti.cc`), the hardsoil stiffness (`stress.cc`), `materi.cc`,
`incremental.cc` and the `-phimob` post calculation (`calcul.cc`).
`post_calcul -prival` does not use it.

## Implementation details

Trigonometric solution of the characteristic cubic in the invariants, with
`p = (3 I2 - I1^2)/3` and `q` the reduced constant term. The only special case
is `p` 0 (three equal eigenvalues).

C186 (2026-12-14): until then `|q| < 1e-10` (`EPS_Q`, code of 2016) was taken
as q 0. q has the units of the matrix cubed, so the test was an absolute limit
on the size of the matrix: a uniaxial stress s below 1.1e-3 gave 0.911 s,
0.333 s, -0.244 s. A calculation in GPa, or a plastic strain, is in that range.
`group_materi_plasti_tension` with a strength of 5e-5 limited sigyy to 3.63e-5;
the Professional 02-08-2026 gives 5e-5. The test was not needed: q 0 gives
phi = pi/2 in the general formula.

`plasti.cc` (hardsoil) still scales the plastic strain to entries of order 1
before the call. It was the workaround for this defect and is now only kept
because removing it moves round-off.

## Verification

`test-2026/group_materi_plasti_tension_small_stress1` (Professional; analytic
since C200, 2026-12-17).

## Pending

`acos` loses digits near equal eigenvalues: round-off up to ~1e-8 of the matrix
size at a double root and ~1e-5 close to a hydrostatic state. The yield
tolerance (1e-9 of the stress, see
[materi_plasti_maximum_iterations](materi_plasti_maximum_iterations.md)) covers
the usual error, not these extremes. The Mohr-Coulomb and tension laws use
`yield_principal_stresses()` instead since C200 (2026-12-17), see
[group_materi_plasti_tension](group_materi_plasti_tension.md). For the
other laws a point that cannot converge is reported at the end of the run.
