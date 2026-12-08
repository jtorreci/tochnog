# group_beam_memory

## Description

`group_beam_memory <group> -option` chooses how a beam follows the
deformation (manual Professional 6.591):

- `-total_linear` (default): geometrically linear beam. The local beam
  axes stay those of the initial geometry. This gives the classical
  strength-of-materials results: a cantilever of length 1 with tip
  displacement 0.01 gets the force `12 E I v / L^3` exactly.
- `-updated`: the local beam axes and the beam length are those of the
  deformed beam at the start of each time step (the chord from the first
  to the second node), and the forces of the previous steps are kept in
  the local axes. Useful for large rotations of a beam over many steps; a
  single step gives the `-total_linear` result (the cantilever above gets
  0.24). Requires `materi_velocity_integrated` in the Professional.
- `-updated_linear`: accepted, the same behaviour as `-total_linear`
  (Professional 02-08-2026).
- `-updated_without_rotation`: GNU name of the same behaviour as
  `-total_linear`.

The default was `-updated` in the GNU version until 2026-11-02 (F5 T2
V4d, owner decision, following the Professional). Inputs that relied on
the old default must now give `group_beam_memory <group> -updated`.

## Example

`group_beam_memory_default1.dat` (validation-suite/test-2026): 3D
cantilever, E 2, Izz 4, tip `vely` 0.01 prescribed, no
`group_beam_memory`:

```
element_beam_force_moment 1 0 -0.24 0 0 0 -0.24 0 0.24 0 0 0 0
```

`group_beam_memory_updated1.dat`: the same with
`group_beam_memory 0 -updated`, one step: -0.24.
`group_beam_memory_updated_steps1.dat`: tip `vely` 0.03 over 10 steps
with `-updated`: moment -3.46935 at the fixed end (linear -3.6), = the
Professional 02-08-2026.

## Differences with the Professional version

- The Professional 02-08-2026 stops with `materi_displacement should not
  be initialised.` for `-updated` / `-updated_linear` on these inputs;
  the GNU computes the updated beam (BEAM-MEMORY-UPDATED,
  [DIVERGENCES-PROFESSIONAL](../DIVERGENCES-PROFESSIONAL.md)).
- With `materi_velocity_integrated` the 3D `-updated` beam = the
  Professional 02-08-2026 (BEAM-UPDATED-LINEAR closed 2026-11-27, probes
  bul: cantilever over 10 steps with the tip axial dof restrained and
  free, `-updated_linear`). Before, the GNU took the axes from the
  end-of-step chord and the initial length (one step 0.2399880 instead of
  0.24; a free axial dof singular or with an arbitrary velocity).
- The 2D classic beam (`beam_2d`, no direction record) keeps its own
  updated scheme: the Professional 2D beam is singular on the probes
  (`Error with pardiso solver`), so it is not compared.
