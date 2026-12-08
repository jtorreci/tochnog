# force_edge / force_volume (Professional names) + control_materi gates

## Professional keyword names via prefix translation

The Professional manual names `force_edge_*` and `force_volume_*` are
accepted directly: the input parser resolves them inside `db_number` to
their GNU equivalents `force_element_edge_*` / `force_element_volume_*`
(same physics, same record layout). This works everywhere — keyword
detection AND the end-of-values detection of variable-length records
(both call db_number).

## New restriction variants

For the three edge families (`force_edge`, `force_edge_normal`,
`force_edge_water`) and `force_volume`:

- `_element index element_0 ...` — restrict to the listed elements.
- `_element_group index group_0 ...` — restrict to elements of the
  listed element groups.
- `_element_side index element side ...` — pairs element/side (edge
  families).
- `_node index node_0 ...` — only the listed global nodes of the edge.
- `_element_node index element node_0 ...` — element + local node
  numbers.
- `_node_factor index element f_0 f_1 ...` (edge/normal) — per-local-node
  multiplication factors (first value = element number).
- `force_edge_water_factor` — spatial polynomial factor for the water
  edge load (new; the GNU had none).

## control_materi_*_apply per-timestep gates

- `control_materi_viscosity_apply index -no` — ignore any viscosity in
  the input file for these timesteps.
- `control_materi_plasti_tension_apply index -no` — ignore any
  tension-plasticity data (the Mohr-Coulomb direct cutoff stays).
- `control_materi_plasti_visco_apply index -no` — ignore any
  visco-plasticity data.
- `control_materi_damage_apply index -no` — ignore any damage data (the
  damage stays at its old value); global form `materi_damage_apply`.
- `control_materi_failure_apply index -no` — ignore any failure data (no
  new element failure); global form `materi_failure_apply`. Since
  2026-09-27 it no longer freezes damage (Professional behaviour, see
  `materi_failure_apply.md`).
- `control_materi_updated_apply index -no` — any -updated material
  memory is set to -updated_linear for these timesteps. Since 2026-10-04
  the -yes direction (an UNSPECIFIED memory becomes -updated) is wired
  too; see `control_materi_updated_apply.md`.

Registered and parsed, behaviour NOT wired (documented partials):
`control_materi_dynamic`, `control_materi_elasti_k0`,
`control_materi_plasti_hardsoil_gammap_initial`,
`_hypo_niemunis_visco_ocr_apply`, `_hypo_pressure_dependent_void_ratio`,
`_hypo_substepping`, `control_materi_undrained_apply`.

## Spatial factors and a moving mesh

With `mesh -follow_material` (or `materi_displacement`) the mesh moves.
The spatial polynomial factors are evaluated as follows (measured on the
Professional 02-08-2026, 2026-11-28, C39-UPD2):

- `force_edge_factor` and `force_edge_normal_factor`: at the REFERENCE
  coordinates. The factor describes how the load is spread over the
  material, so it travels with the material (an end moment written as
  `0.5 - 0.1 y` over a section stays a moment). Tests
  `force_edge_factor_reference1`, `force_edge_normal_factor_reference1`,
  `follow_material_end_moment1`.
- `force_volume_factor`: at the current coordinates (both programs).
- `force_edge_water`: the water depth is taken at the current
  coordinates, so the pressure on a sinking edge grows. The Professional
  takes the reference depth (class D WATER-EDGE-REFERENCE; guard
  `force_edge_water_current_depth1`).

The load direction does not depend on the factor: `force_edge` keeps its
given direction (a dead load, like gravity) and `force_edge_normal`
follows the current edge normal (a pressure), in both programs. The point
of application always moves with the material.

## Differences with the Professional version

- **`force_edge_water` on a moving edge** (class D WATER-EDGE-REFERENCE):
  GNU current depth (sigxx -1.1e5 / -1.2e5 / -1.3e5 for a block sinking
  by 1 per step under a phreatic level 10); Professional reference depth
  (-1.0001e5 at every step). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **`force_edge_normal` on a curved quadratic side** (class D
  C135-EDGE-NORMAL): the GNU applies the consistent vector load
  p * integral( N_k n dA ) over the curved side, whose resultant is exactly
  p times the projected area. The Professional multiplies the nodal
  weight by a nodal normal and overestimates it (a curved `-hex27` dome:
  resultant 1.027 instead of 1). Tests `force_edge_normal_quad9_curved1`,
  `force_edge_normal_hex27_curved1`.

## Quadratic sides

A 3-node edge (2D) and the 9-node face of a `-hex27` are integrated
consistently on the curved geometry (4 Gauss points per direction), as in
the Professional: the nodal force of `force_edge` is q * integral( N_k dA ),
so a curved side receives its whole load (the ring of the Professional
example `other/map1` now meets its target, disz -1.9018e-05). Spatial
factors are evaluated at the side nodes. Linear sides keep the lumped
scheme (equal nodal shares). Tests `force_edge_quad9_curved1`,
`force_edge_hex27_curved1` (= Professional).

## Examples

```
force_edge_normal_geometry 0  -geometry_line 1
force_edge_normal 0  5.0
```
(test `fedge_alias`, Professional syntax only; sigxx = 5.0)

```
force_volume 0  1.0 0.
force_volume_element_group 0  1
```
(test `fvol_elem`: body force only in group 1; each fixed support takes
half -> sigxx 0.5, the unforced column 0)

```
control_materi_plasti_tension_apply 1  -no
```
(test `cmat_gate`: the tension cutoff is ignored during timestep 1 ->
linear sigxy -88.4 instead of the capped ~1)

## Record layout of `force_edge` (variable length)

`force_edge` (`force_element_edge`) accepts ONE value per space
direction (manual Professional 6.454: "specify a force term for each
direction") — e.g. `force_edge 10 1.0 0.0 0.0` in a 3D
velocity-pressure calculation, where the fourth principal dof (the pore
pressure) gets NO load. The record is variable length (1 up to the
number of principal dofs): the legacy layout, one value per principal
dof, still parses and loads the pore-pressure/temperature dof. The
legacy GNU required exactly one value per principal dof, which rejected
valid Professional input in coupled calculations (`large2`, `large3`).
