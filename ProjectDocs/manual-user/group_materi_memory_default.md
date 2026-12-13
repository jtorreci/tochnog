# group_materi_memory — default (no record)

## Description

When a material group has NO `group_materi_memory` record, the GNU now
uses `-updated_linear`, the default of the Professional version: the
stress is the previous stress plus the stress of the linear incremental
strain, without rotation. Until 2026-10-04 the GNU used `-updated`
(rotated stress, rate-of-deformation strains), which gives a nonlinear,
Jaumann-like response in large shear where the Professional stays linear.

With `materi_displacement` initialised the default is `-total_linear`
instead (manual Professional 6.797, F3 2026-10-07): the stress follows
from the linear strain of the total displacement and the coordinates are
not updated (2-quad4 column sheared by 1: node 3 disx 0.5, as the
Professional; the old GNU default gave 0.472).

An explicit `group_materi_memory` record always wins over the default.

The default can be switched to `-updated` for selected timesteps with
`control_materi_updated_apply index -yes` (manual Professional 6.152;
see [control_materi_updated_apply](control_materi_updated_apply.md)).

## Usage

No input is needed: omit `group_materi_memory`. Example (single quad4,
simple shear gamma = 1, young 1, poisson 0):

```
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  1.0
group_materi_elasti_poisson 0  0.0
bounda_dof 0  -ra 1 2 -ra -velx
bounda_dof 1  -ra 3 4 -ra -velx
bounda_dof 2  -ra 1 2 3 4 -ra -vely
bounda_time 1  0. 1. 1. 1.
control_timestep 0  0.01 1.
control_timestep_iterations 0  20
end_data
```

Result: `sigxy` 0.5, `sigxx` = `sigyy` = 0 (as the Professional). With
`group_materi_memory 0 -updated` the result is sigxx 0.2311, sigxy
0.4207, sigyy -0.2286 in both versions.

## Notes

- On a `-follow_material` mesh the default uses the CURRENT-geometry
  gradient, as the Professional (uniaxial stretch to twice the length:
  sigxx 0.695653 in both); since F3 an explicit `-updated_linear` does
  the same.
- Self-checking inputs: `validation-suite/test-2026/materi_memory_default_shear1.dat`,
  `materi_memory_default_stretch1.dat`,
  `materi_memory_default_updated_apply1.dat`,
  `materi_memory_default_displacement1.dat` (F3, `materi_displacement`).

## Differences with the Professional version

- With `materi_displacement` kinematics and no memory record (C18):
  RESOLVED in F3 (2026-10-07), the default is `-total_linear` as in the
  Professional.
- `control_materi_updated_apply -yes`: the GNU follows the manual (an
  unspecified memory becomes `-updated`); the Professional 02-08-2026
  binary ignores `-yes` and stays linear.
- Corpus test `hypo12` (Professional distribution, no memory record)
  misses its sigyy target marginally since this change (off 1.1e-3 with
  tolerance 1e-3). The GNU is dt-converged: sigyy at t 0.1 -143.4945 / -143.4940 with dt 1e-4 / 1e-5;
  the Professional -143.4948 / -143.4030, and with dt 1e-5 it misses its
  own target by 0.093. The target is a dt 1e-4 value of the Professional
  (class D C22-HYPO12-DT, 2026-11-29; resolved 2026-12-13: with the Professional Masin scheme the GNU meets the target, `hypo12` equal to 2e-13).

- **`update2` divergence** (BACKLOG C39): RESOLVED 2026-11-28 (= the
  Professional). Not a robustness problem of `-updated`: the run uses
  `mesh -follow_material` and an end moment written as
  `force_edge_normal_factor 0.5 0. -0.1`; the factor is now evaluated at
  the reference coordinates as in the Professional (see
  [force_edge_volume_aliases](force_edge_volume_aliases.md)). veliy
  12.2290 (Professional 12.2428, target 12.24 +- 0.1); the residual is
  first order in the step (class A FOLLOW-MATERIAL-ITERATION; BACKLOG
  C154 closed 2026-11-29). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **`group_materi_memory -updated_without_rotation`** (GNU extension / input
  dialect; AUDIT 1.1). GNU: GNU-only memory (legacy). Professional
  02-08-2026: Not in manual 6.686; the Pro's own copies of these tests use
  `-updated_linear` or `-total_linear`. Status: GNU extension; kept. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **`group_materi_memory -total_piola`** (GNU extension / input dialect;
  manual pages only). GNU: Accepted (2014 source; total formulation).
  Professional 02-08-2026: Not listed in manual 6.686; binary behaviour NOT
  measured. Status: GNU extension; Pro behaviour undetermined. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
