# materi_strain_plasti_vonmises

## Description

`materi_strain_plasti_vonmises` (manual Professional 4.43) adds the plastic
strain `eps_kl_plas` **specifically for the von Mises model** to the
`node_dof` records. It uses the 6-component tensor layout of
[`materi_strain_plasti`](materi_strain_plasti.md) with its own dof
(labels `eppvoxx eppvoxy eppvoxz eppvoyy eppvoyz eppvozz`).

The dof is filled only in element groups that use the von Mises model
(`group_materi_plasti_vonmises`). In those groups it equals `materi_strain_plasti`; in all
other groups it stays 0.

## Usage

In the initialization part:

```
materi_strain_plasti_vonmises
```

## Parameters

None.

## Example

`validation-suite/test-2026/materi_strain_plasti_model1.dat`: a von Mises model with
`materi_strain_plasti` and the four per-model dofs. The vonmises dof equals the
`epp` columns at every node, and the other three stay 0.

## Differences with the Professional version

The Professional 02-08-2026 adds the same dofs for `materi_strain_plasti_vonmises`,
`_mohr_coul` and `_tension`, with the same labels and the same values (0
under another model), and it rejects `materi_strain_plasti_camclay`
("Error in initialisation part"). GNU keeps the camclay dof as the manual
says (DIVERGENCES STRAIN-PLASTI-MODEL-DOFS; the V7 reading "adds no dof"
was wrong, BACKLOG C108).
When a group combines several models (for example Mohr-Coulomb with a
tension cut-off), every active model's dof receives the total plastic
strain of the point. GNU does not split the strain per yield surface.

The flow direction of the plasticity laws is computed numerically. The
Professional 02-08-2026 uses a larger difference step, so its von Mises
plastic strain is not exactly volume-preserving: under high mean stress
(confined compression) its stresses differ from the GNU by about 0.2 %
(BACKLOG C181, DIVERGENCES FLOW-DERIVATIVE-STEP). This is a known
difference kept on purpose for now (class B, 2026-12-11): the GNU
keeps the smaller step, which gives an exactly deviatoric von Mises flow.
