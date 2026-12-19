# group_materi_elasti_lade

## Description

Stress-dependent (hypoelastic) elasticity of Lade (manual 6.650), mostly
used with the di Prisco plasticity of sands. The elastic stiffness depends
on the mean stress and on the deviatoric stress, with the parameters B, R
and λ. B and λ come from an isotropic unloading test, R from an
unloading standard triaxial compression test (loose sand: B 1028, R 0.25,
λ 0.28).

The stiffness of a time step is evaluated with the stress at the END of
the step: the elastic trial stress `sig = sig_old + C(sig) : d_eps` is
solved by a local fixed point. A stiffness taken at the start of the step
gives a time integration error proportional to the time step. At a
plastic integration point the stiffness belongs to the stress after the
plastic return, `sig = sig_old + C(sig) : d_eps_e` with the elastic part
`d_eps_e = d_eps - d_eps_p` (since 2026-12-10, C119; test
`diprisco_lade_return1`). The elastic trial stress that gives the
direction of the plastic flow also uses the stiffness of the stress after
the return: the return is repeated until that direction no longer
changes (since 2026-12-13, C119; tests `diprisco_plain_pro1`,
`diprisco_plain_pro2`). This repetition applies to the di Prisco law
only; with other plastic laws (Mohr-Coulomb, von Mises, Drucker-Prager)
the flow direction comes from the elastic trial of the step, as before
(test `group_materi_elasti_lade_mohr_coul1`).

## Input syntax

```
group_materi_elasti_lade  index  B  R  lambda
```

- `index`: the element group.
- `B`, `R`, `lambda`: the Lade parameters.

It cannot be combined with `group_materi_elasti_poisson`, and it is not
available for a membrane stress state.

## Example

```
group_type               0  -materi
group_axisymmetric       0  -yes
group_materi_memory      0  -total_linear
group_materi_elasti_lade 0  1028. 0.25 0.28
```

Test `group_materi_elasti_lade_step1` (the rig of the Professional
`other/diprisc1` without plasticity).

## Differences with the Professional version

None measured: since C119 (2026-12-09), node 1 of
`group_materi_elasti_lade_step1` gives the Professional 02-08-2026
values (sigxx 16.37057389, sigyy -606.41072125). Before that, the GNU
evaluated the stiffness at the start of the step (15.76053 / -603.45130).
With di Prisco plasticity on the same rig (t 0.004) the GNU equals the
Professional to about 1e-5 (the tolerance of the plastic return) since
2026-12-13 (C119).

With a tension cut-off at a corner (two or three principal stresses at the
limit) both programs can leave the admissible region; see the known
limitation in [group_materi_plasti_tension](group_materi_plasti_tension.md)
(DIVERGENCES LADE-TENSION-CORNER).
