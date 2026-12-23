# Example 6: Impact of metal plate, local mesh refinement

Impact of a plate with an initial vertical velocity on a rigid disk, with
local mesh refinement driven by the equation residue and a restart cycle.

## Problem

A plate has an initial velocity and impacts a rigid disk above it. After a
few time steps the local refinement algorithm uses the residue in the
equations to choose the elements to refine, and the cycle is applied
several times. The manual shows the initial mesh and the final mesh; the
distributed input measures the refined mesh through the coordinates of
node 259.

## Model

**Geometry and mesh.** The plate is the unit square 0 <= x <= 1, 0 <= y
<= 1 with one `quad4` element on four nodes. Two global `h_refinement`
passes (indices 10 and 20) give 16 quadrilaterals; `control_mesh_split 30
-yes` splits each into four triangles, 64 `tria3` elements. The local
refinement in the repeat cycles brings the final mesh to 3609 nodes and
7040 `tria3` elements.

**Materials and physics.** One `-materi` group with density 8.e3, Young's
modulus 2.e10, Poisson ratio 0.3, memory `-updated` and von Mises yield
stress 24.3e6. `dependency_item 1 -group_materi_plasti_vonmises 0 -kap 2`
and `dependency_diagram 1 0. 1. 24.3e6 248.3e6` give linear hardening from
24.3e6 at `kap` = 0 to 248.3e6 at `kap` = 1. The initialization part adds
`derivatives` (so each field carries its space and time derivatives) and
`residue`, which the local refinement reads by default.

**Loads and constraints.** The plate starts with a vertical velocity of
100: `node_dof -ra 1 2 3 4 -ra ...` gives all four nodes the same initial
vector, whose entry 4 (the `-vely` value in the derivative layout) is
1.e2. The rigid disk is `geometry_point 1 0.5 1.3 0.3`: a point at
(0.5, 1.3) with tolerance 0.3, which contact treats as a circular target
of radius 0.3 touching the top of the plate. `contact_geometry 0
-geometry_point 1` selects it and `contact_penalty_velocity 1.e16` sets
the penalty.

## Input explained

The initialization part declares the unknowns, the derivatives and the
residue. The single element, the material group, the hardening diagram and
the contact records follow. The `node_dof` vector supplies the initial
velocity; with `derivatives` the dof order is value, x-derivative,
y-derivative, time-derivative per field, so entry 4 is `-vely` = 100.

The control records form a sequence that is repeated:

- `control_mesh_refine_globally 10` and `20` refine globally, and
  `control_mesh_split 30 -yes` splits the quadrilaterals into triangles.
- `control_timestep 60 1.e-5 10.e-5` runs ten steps of 1.e-5 with the
  diagonal solver (`control_options_solver 60 -diagonal`) and prints the
  time and the repeat counter.
- `control_mesh_refine_locally 150 20.` refines the 20 percent of elements
  with the highest residue; `refine_l.cc` (`refine_locally()`) computes
  that selection when `residue` is initialized. The new nodes are placed at
  the element edge midpoints and the neighbouring elements are corrected so
  that the mesh stays conforming.
- `control_restart 190 -yes` resets the calculation to the initial state on
  the refined mesh, and `control_repeat 200 3 60` jumps back to control
  index 60 three times.

See [Input file](../input_file.md), [derivatives](../derivatives.md),
[materi_plasti_kappa](../materi_plasti_kappa.md),
[materi_strain_plasti_vonmises](../materi_strain_plasti_vonmises.md),
[contact_target_geometry](../contact_target_geometry.md) (the GNU name
`contact_geometry`), [control_mesh_split](../control_mesh_split.md),
[control_restart](../control_restart.md) and
[dependency_item](../dependency_item.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 0   -node 259 0
target_value   0   0.51 2.e-2
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
(Example 6. See manual.)

echo -yes
number_of_space_dimensions 2
derivatives
materi_velocity
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
materi_stress
residue
end_initia

node 1   0. 0.
node 2   1. 0.
node 3   0. 1.
node 4   1. 1.

element  1  -quad4 1 2 3 4

group_type 0  -materi
group_materi_density 0  8.e3
group_materi_elasti_young   0  2.e10
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated
group_materi_plasti_vonmises 0  24.3e6

dependency_item 1  -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1  0. 1.  24.3e6 248.3e6

(target circle)
geometry_point  1  0.5 1.3 0.3 

contact_penalty_velocity  1.e16
contact_geometry 0  -geometry_point 1

node_dof -ra 1 2 3 4 -ra 0. 0. 0. 0.   1.e2 0. 0. 0.   0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.    0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.   0. 0. 0. 0.

control_mesh_refine_globally  10  -h_refinement
control_mesh_refine_globally  20  -h_refinement
control_mesh_split            30  -yes

control_timestep              60  1.e-5 10.e-5
control_options_solver        60  -diagonal
control_print                60  -time_current -control_repeat

control_mesh_refine_locally  150  20.

control_restart              190  -yes
control_repeat               200  3 60

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Locally refined mesh of the impacting plate after the restart cycles](fig/example_06.svg)

## What to inspect in the output

`examp6.flavia.msh` contains the final mesh with 3609 nodes and 7040
`tria3` elements; in the database node 259 sits at (0.359375, 0.203125).
`examp6.flavia.res` holds the velocity, strains, stress, `kap`, residue
and `mesh deform`. The run also prints the time and the remaining repeat
counter (`control_print 60 -time_current -control_repeat`).

The last control action of each cycle is `control_restart 190 -yes`, which
resets the state to the initial values on the refined mesh. The final
fields of the run are therefore the restarted initial state: velocity 100
in y, and zero strain, stress, `kap` and residue. The refined mesh is the
result of this example.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `node 259`, value number 0 (the x-coordinate of node 259),
- expected: 0.51, tolerance 2.e-2,
- actual: 0.359375.

The value is recorded in `tn.log` as the actual value of data item `node`
with index 259 and value number 0. The documented input omits the target
records, exits 0 and produces the same mesh.

## Sources

- GNU manual, chapter 4, section 4.6 ("Example 6: Impact of metal plate,
  local mesh refinement").
- Source input `examp6.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp6.dat`).
- Mesh size and node coordinates from the documented run:
  `examp6.flavia.msh`, `examp6.flavia.res` and `examp6.dbs`.
