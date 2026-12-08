# materi_strain_plasti_diprisco

## Description

`materi_strain_plasti_diprisco` (manual Professional 4.37) adds the
plastic strain `eps_kl_plas` **specifically for the di Prisco model**
(`group_materi_plasti_diprisco`) to the `node_dof` records. It is the
same 6-component tensor layout as
[`materi_strain_plasti`](materi_strain_plasti.md) but with its own
dedicated dof (basenames `eppdixx eppdixy eppdixz eppdiyy eppdiyz
eppdizz`). The dof accumulates the plastic strain increment of the
di Prisco law (the same integration as `materi_strain_plasti`).

## Uso

In the initialization part (with the di Prisco history variables, see
[`materi_plasti_diprisco_history`](materi_plasti_diprisco_history.md)):

```
materi_plasti_diprisco_history 11
materi_strain_plasti_diprisco
```

## Parámetros

None (switch-only initialization; the 6 components follow the standard
stress/strain ordering: xx xy xz yy yz zz).

## Validation

- `mstrain_diprisco` (undrained axisymmetric triaxial, diprisc1 rig):
  the dedicated dof fills `eppdiyy = -0.0105714` (axial compression)
  and `eppdixx = eppdizz = +0.00350735` (radial = hoop); the
  di Prisco history target `hisv10 = -152.795` matches diprisc1. The
  elastic twin `mstrain_diprisco_elast` gives exactly 0. A/B: without
  the initia the dof does not exist.

## Groups without the model (C107, 2026-11-04)

The dof is filled only in element groups with `group_materi_plasti_diprisco`. In every other
group it stays 0, as in the Professional 02-08-2026. Where it is filled it
uses the nodal recovery of `materi_strain_plasti`, so with a single model
it equals `epp*` at every node. Test `materi_strain_plasti_model5`
(test-2026: druckprag on tria3, `eppdr*` = `epp*`, `eppca*` and
`eppha*` 0).

## Differences with the Professional version

- Plain di Prisco plasticity (Professional `other/diprisc1.dat` shortened
  to t 0.004, isochoric axisymmetric triaxial test) differs by about
  0.2 %: loose data sigxx -27.941 / sigyy -60.450 in the GNU, -28.006 /
  -60.553 in the Professional; dense data -22.449 / -70.314 against
  -22.511 / -70.445. Pre-existing, cause not identified (di Prisco return
  or history update) (DIVERGENCES `C119-DIPRISCO-PLAIN`, class B;
  BACKLOG C119).
