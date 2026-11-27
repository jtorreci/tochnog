# group_materi_plasti_tension

## Description

`group_materi_plasti_tension index sig_t`: tension cut-off plasticity of
the material group `index`, with tension limit `sig_t`. Since C116
(2026-11-27) the criterion is the one of the Professional 02-08-2026: a
Rankine cut-off on every principal stress.

## Usage

```
group_materi_plasti_tension index sig_t
```

| Parameter | Meaning |
|-----------|---------|
| `index` | the material group |
| `sig_t` | the tension limit (stress units) |

## Criterion

Yield function, with sigma_1 >= sigma_2 >= sigma_3 the principal stresses:

    f = max(sigma_1, sigma_2, sigma_3) - sig_t

- The admissible domain is a cube corner in principal-stress space: every
  principal stress at most `sig_t`. Compression is unlimited, so the
  hydrostatic compression axis never yields.
- Flow is associated and follows only the principal stresses that are above
  the limit. A principal stress below the limit gets no plastic strain. In a
  uniaxial strain bar with Poisson 0.25, the lateral tension 0.333 stays
  elastic.
- At a corner, the return is along each principal stress above the limit.
  With equal biaxial tension both principal stresses are cut to `sig_t`.
- The plastic strain is stored in `materi_strain_plasti` and, with
  `materi_strain_plasti_tension`, in its own tension record.

This is the classical tension cut-off of soil and rock mechanics. It is
not a fracture criterion for concrete or brittle materials. It has no
biaxial interaction and no compression limit, and it does not soften. For
those materials, combine it with another surface (for example
`group_materi_plasti_vonmises` or a Mohr-Coulomb record) or use a damage
model.

### Former GNU criterion (before C116)

Before 2026-11-27 the GNU used the norm of the positive principal stresses:

    f = sqrt( <sigma_1>^2 + <sigma_2>^2 + <sigma_3>^2 ) - sig_t

`<x>` means max(x, 0). In this circular cap the principal stresses interact:
equal biaxial tension yields at `sig_t/sqrt(2)`. The flow of the norm also
acts on a lateral tension below the limit, and in the Poisson bar above it
turned the lateral stress into compression (sigyy -0.413). This criterion
was replaced to follow the Professional. A combination that relies on
biaxial interaction (for example a von Mises surface with damage) has to
model that interaction with its own surface.

## Several surfaces in one group

When a group has several plasticity records (for example `_tension` and
`_vonmises`), the stress update first returns to the surface with the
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

Self-checking inputs in `validation-suite/test-2026/` (all equal to the
Professional 02-08-2026):

- `group_materi_plasti_tension_rankine1.dat`: equal biaxial plane strain,
  sigxx = sigyy = 1, eppxx = eppyy = 0.5.
- `group_materi_plasti_tension_rankine2.dat`: uniaxial stretch with Poisson
  0.25. The lateral sigyy is 0.333 and eppyy is 0.
- `group_materi_plasti_tension_vonmises1.dat`: tension 1 + von Mises 0.8 in
  the 1D bar, sigxx 1, sigyy 0.7333, eppxx 1, eppyy -0.3667.

## See also

[materi_plasti_tension_apply](materi_plasti_tension_apply.md),
[materi_strain_plasti_tension](materi_strain_plasti_tension.md),
[group_materi_plasti_visco_power](group_materi_plasti_visco_power.md).
