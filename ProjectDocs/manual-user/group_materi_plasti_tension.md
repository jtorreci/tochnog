# group_materi_plasti_tension

## Description

`group_materi_plasti_tension index sig_t`: tension cut-off plasticity of
the material group `index`, with tension limit `sig_t`. Since C116
(2026-11-27) the default criterion is the one of the Professional
02-08-2026: a Rankine cut-off on every principal stress. The GNU-only
record `group_materi_plasti_tension_norm index -yes` selects the former
GNU norm criterion instead.

## Usage

```
group_materi_plasti_tension index sig_t
group_materi_plasti_tension_norm index -yes|-no
```

| Parameter | Meaning |
|-----------|---------|
| `index` | the material group |
| `sig_t` | the tension limit (stress units) |
| `-yes` / `-no` | norm criterion / Rankine criterion (default `-no`) |

`group_materi_plasti_tension_norm` is a GNU extension. It needs
`group_materi_plasti_tension` for the same group. The Professional
02-08-2026 stops on it with `I do not know : group_materi_plasti_tension_norm`.

## Rankine criterion (default)

Yield function, with sigma_1 >= sigma_2 >= sigma_3 the principal stresses:

    f = max(sigma_1, sigma_2, sigma_3) - sig_t

- The admissible domain is a cube corner in principal-stress space: every
  principal stress at most `sig_t`. Compression is unlimited, so the
  hydrostatic compression axis never yields.
- Flow is associated and follows only the principal stresses that are above
  the limit. A principal stress below the limit gets no plastic strain. In a
  uniaxial strain bar with Poisson 0.25, the lateral tension 0.333 stays
  elastic.
- At a corner, all the planes that are active at the solution are returned
  to at the same time (C200, 2026-12-17). With biaxial tension above the
  limit both principal stresses end at `sig_t`, equal or not; with triaxial
  tension all three do. See "Corners" below.
- The plastic strain is stored in `materi_strain_plasti` and, with
  `materi_strain_plasti_tension`, in its own tension record.

This is the classical tension cut-off of soil and rock mechanics. It is
not a fracture criterion for concrete or brittle materials. It has no
biaxial interaction and no compression limit, and it does not soften. For
those materials, combine it with another surface (for example
`group_materi_plasti_vonmises` or a Mohr-Coulomb record) or use a damage
model.

## Corners (C200, 2026-12-17)

Two or three principal stresses can be at the limit together, and with
`group_materi_plasti_mohr_coul` (or its `_hardening_softening` variants) the
limit can be active together with the Mohr-Coulomb surface. The stress update
finds the planes that are active at the end of the step and returns to all of
them at once. The result is the analytic one for associated tension flow and
does not depend on the number of steps for a proportional path inside one
corner.

Before, and in the Professional 02-08-2026, the update returned to one plane
at a time. Each return also lowers the other principal stresses (Poisson's
ratio), so the result was admissible but could be far from the right stress.
One element, E 1000, nu 0.2, `sig_t` 0.4, lateral face free, strains 2e-3 and
1.5e-3 in one step:

| | in-plane stresses |
|---|---|
| now (analytic) | 0.4 / 0.4 |
| before, and Professional | up to 5.9 off |

Models in which only one principal stress reaches the limit do not change.
Expect a different answer from the Professional when two or more do.

Since C205 and C206 (2026-12-17) this also holds with
`group_materi_plasti_druckprag` in the same group, in plane stress and bars
(`group_materi_membrane -yes`), and with
`group_materi_elasti_compressibility`.

Not covered; these keep the one-surface-at-a-time update described under
"Several surfaces in one group":

- the norm criterion and the viscoplastic records, also by name;
- elasticity that is not linear in the step (Lade, hyperelasticity) and
  kinematic hardening;
- a group with both the classic and a hardening-softening Mohr-Coulomb record.

In these cases two or three principal stresses near the limit can still give
stresses that depend on round-off and on the number of steps.

With Lade elasticity (`group_materi_elasti_lade`) this is a known limitation
(BACKLOG C203): in a test of 40 random strain paths at a corner, 15 ended with
nodal stresses above the limit, some far above it. An integration point whose
stress stays off the yield surface makes the calculation print, at its end,
"the plastic iterations reached the maximum" and "the stress of these points
can be off the yield surface". Treat the results of such a run as unreliable.
Without that warning the points are on or inside the limit, but the nodal
values, extrapolated from points with very different states, can still exceed
it. The Professional is also off the limit in these cases.

When only Mohr-Coulomb is active at the end of the step, its own return
applies, with the limits described in
[group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md).

## Norm criterion (`group_materi_plasti_tension_norm -yes`)

The GNU criterion before C116 (2026-11-27), the norm of the positive
principal stresses:

    f = sqrt( <sigma_1>^2 + <sigma_2>^2 + <sigma_3>^2 ) - sig_t

`<x>` means max(x, 0). The admissible domain is a spherical cap in the
tension octant, so the principal stresses interact: equal biaxial tension
yields at `sig_t/sqrt(2)`. The flow is associated with the norm, so every
positive principal stress flows, also one below the limit. In the
plane-strain Poisson bar of the tests the lateral tension 0.333 becomes
the compression -0.0909. With `-yes` the results are the GNU results
before C116 (checked on the 19 suite inputs with this record).

## Which criterion to use

| Material | Criterion | Why |
|---|---|---|
| Soils, rock, granular materials, masonry joints | Rankine (default) | The classical tension cut-off of soil mechanics: each principal direction opens on its own, with no interaction between directions. It is also the Professional behaviour. |
| Ductile materials, metals, plastic-like solids (for example with `group_materi_plasti_vonmises` or a damage model) | norm (`-yes`) | Biaxial tension is more critical than uniaxial tension, and the tension surface stays smooth in the tension octant. |

Neither criterion limits compression. Outside soils and rock, a
maximum-principal-stress criterion such as Rankine can depart from
multiaxial test data, and it has a corner on every axis. The norm
criterion is a GNU modelling choice, not a fitted fracture criterion.
Check either one against the data of the material.

## Several surfaces in one group

When a group has several plasticity records (for example `_tension` and
`_vonmises`; for `_tension` with Mohr-Coulomb see "Corners"), the stress update first returns to the surface with the
largest yield value. It then evaluates all surfaces again and restarts from
the new state while any of them is still violated. The final state is
admissible for every surface. It is not always the closest-point
(multi-surface) projection: in the 1D bar with `_tension` 1 + `_vonmises`
0.8 below, the state is the von Mises state followed by the Rankine cut of
sigxx, as in the Professional.

With `group_materi_plasti_visco_power` or `_visco_exponential` the two
codes differ when a group has more than one surface: see DIVERGENCES
C116-VISCO-MULTI-SURFACE.

## Example

```
group_materi_elasti_young 0  2.0
group_materi_plasti_tension 0  1.
group_materi_plasti_vonmises 0  0.8
```

Self-checking inputs in `validation-suite/test-2026/` (the Rankine ones
equal to the Professional 02-08-2026):

- `group_materi_plasti_tension_rankine1.dat`: equal biaxial plane strain,
  sigxx = sigyy = 1, eppxx = eppyy = 0.5.
- `group_materi_plasti_tension_rankine2.dat`: uniaxial stretch with Poisson
  0.25. The lateral sigyy is 0.333 and eppyy is 0.
- `group_materi_plasti_tension_vonmises1.dat`: tension 1 + von Mises 0.8 in
  the 1D bar, sigxx 1, sigyy 0.7333, eppxx 1, eppyy -0.3667.
- `tension_corner_biaxial1.dat`, `tension_corner_mohr_coul1/2/3.dat`,
  `tension_corner_mohr_coul_hs1.dat`, `tension_corner_scale1.dat`: the corners, analytic; the Professional
  differs (C200).
- `group_materi_plasti_tension_norm1.dat`: the equal biaxial case with
  `_norm -yes`, sigxx = sigyy = 0.7071, eppxx = eppyy = 0.6464.
- `group_materi_plasti_tension_norm2.dat`: the Poisson bar with `_norm
  -yes`, sigxx 1, sigyy -0.0909, eppxx 0.4773, eppyy 0.1591.

## Units

Until 2026-12-14 (C186) stresses below about 1e-3 (for example in GPa) were
cut at about 73 % of the strength; test
`group_materi_plasti_tension_small_stress1`.

The yield tolerance is at least 1e-6 in the units of the calculation, as in the
Professional. Choose units in which the strength is well above 1e-6: in the
same test with a strength of 5e-7 nothing is cut, in both programs. (With 5e-6
the result is exact since C200; the Professional 02-08-2026 gives sigyy
5.42e-6.)

## See also

[materi_plasti_tension_apply](materi_plasti_tension_apply.md),
[materi_strain_plasti_tension](materi_strain_plasti_tension.md),
[group_materi_plasti_visco_power](group_materi_plasti_visco_power.md).
