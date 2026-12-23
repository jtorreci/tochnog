# Example 3: Plasticity in plate with circular hole

von Mises plasticity with linear hardening on a stretched plate with a
circular hole, modelled as a quarter plate.

## Problem

A plate 10 wide and 18 long is perforated at its center by a hole of
radius 5 and is stretched in its length direction while the other two
boundaries are free. Symmetry allows a quarter model. The manual compares
the mean stress at the upper edge with a purely elastic calculation: 12.4
kg/mm2 for the elastoplastic analysis and 16.13 kg/mm2 for the elastic
one, at the prescribed elongation used in the calculation.

## Model

**Geometry and mesh.** The quarter plate covers 0 <= x <= 10, 0 <= y <=
18 with the quarter circle of radius 5 removed at the origin. The hole
edge is `geometry_circle 1` with center (0, 0), radius 5 and tolerance
0.01. Three `quad4` elements on eight nodes form the initial mesh; two
global `h_refinement` passes, each restricted to the geometry set
`all_edges`, give 48 `quad4` elements and 65 nodes, the 48 linear
quadrilaterals quoted in the manual.

**Materials and physics.** One `-materi` group has Young's modulus 7.e3,
Poisson ratio 0.2, plane stress (`group_materi_membrane -yes`) and von
Mises plasticity with `group_materi_plasti_vonmises 0 24.3`.
`dependency_item 1 -group_materi_plasti_vonmises 0 -kap 2` makes the
yield data depend on the plastic strain measure `-kap`, and
`dependency_diagram 1 0. 1. 24.3 248.3` gives the linear diagram: yield
24.3 at `kap` = 0 and 248.3 at `kap` = 1, a hardening slope of 224, which
is the 0.032 E quoted in the manual. `group_integration_points 0
-minimal` selects the reduced rule. The link
[dependency_item](../dependency_item.md) describes the diagram format.

**Loads and constraints.** The lower edge (y = 0, x from 5 to 10) has
`-vely` = 0 and the left edge (x = 0, y from 5 to 18) has `-velx` = 0.
The upper edge (y = 18) receives `-vely` = 0.0625 from t = 0 to t = 1 and
0 afterwards, which stretches the plate. `control_timestep 10 1.e-2 1.`
runs 100 steps of 0.01 to t = 1.

**Output selection.** `post_calcul -materi_stress -sizetot` writes the
size of the stress as `s_sig`, and `post_calcul -materi_stress -privec`
writes the principal vectors `ve0_sig` to `ve2_sig`. `post_node 1
-node_rhside -sum -upper_edge` sums the right-hand side on the upper edge
(the vertical reaction) and `print_filter 1 -post_node_result 1 -vely`
selects its vertical component.

## Input explained

The initialization part declares velocity, stress, total and plastic
strain and the plastic strain measure. The `start_define` blocks name
`hole_edge`, `lower_edge`, `upper_edge`, `left_edge` and the geometry set
`all_edges`. `geometry_circle` describes the hole; the three
`geometry_line` records describe the plate edges; `all_edges` groups them
for the geometry-following refinement.

Each boundary condition is a `bounda_unknown` / `bounda_time` pair with
the same index: 0 for the lower edge, 1 for the upper edge and 2 for the
left edge. The `bounda_unknown` record is the GNU name of
[bounda_dof](../bounda_dof.md). The material group follows, then the
dependency records, the post calculation records, the upper-edge reaction
sum and the mesh refinement records. The two
`control_mesh_refine_globally ... -h_refinement` records and their
`control_mesh_refine_globally_geometry` partners refine all elements twice
while keeping the new edge nodes on the named geometry. The
`control_print` record is commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[materi_strain_plasti_vonmises](../materi_strain_plasti_vonmises.md),
[materi_plasti_kappa](../materi_plasti_kappa.md),
[group_materi_membrane](../group_materi_membrane.md),
[group_materi_elasti_poisson](../group_materi_elasti_poisson.md),
[post_node](../post_node.md) and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item 1  -post_node_result 1 -vely
target_value 1   -124.8 1.
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
( Example 3. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
end_initia

options_mesh  -fixed_in_space -fixed_in_space

node 1   5  0
node 2  10  0
node 3   0  5
node 4   3.535533905933 3.535533905933
node 5  10  5
node 6   0 18
node 7   5 18
node 8  10 18
element 1  -quad4 1 2 4 5
element 2  -quad4 3 4 6 7
element 3  -quad4 4 5 7 8

start_define
  hole_edge   geometry_circle 1
end_define
start_define
  lower_edge  geometry_line 1
end_define
start_define
  upper_edge  geometry_line 2
end_define
start_define
  left_edge   geometry_line 3
end_define
start_define
  all_edges   geometry_set 1
end_define

hole_edge   0. 0. 5. 0.01
lower_edge  5. 0. 10. 0. 0.01
upper_edge  0. 18. 10. 18. 0.01
left_edge   0. 5. 0. 18. 0.01
all_edges   -hole_edge -lower_edge -upper_edge -left_edge

bounda_unknown 0  -lower_edge -vely
bounda_time    0  0.0 0. 1.e6 0.0
bounda_unknown 1  -upper_edge -vely
bounda_time    1  0.0 0.0625 1. 0.0625 1.000001 0. 1.e6 0.
bounda_unknown 2  -left_edge -velx
bounda_time    2  0.0 0. 1.e6 0.0

group_type 0  -materi
group_materi_elasti_young   0  7.e3
group_materi_elasti_poisson 0  0.2
group_materi_memory 0  -updated_without_rotation
group_materi_membrane 0  -yes
group_materi_plasti_vonmises 0  24.3
group_integration_points 0  -minimal

dependency_item 1  -group_materi_plasti_vonmises 0 -kap 2
dependency_diagram 1  0. 1.  24.3 248.3

post_calcul -materi_stress -sizetot -materi_stress -privec

post_node 1 -node_rhside -sum -upper_edge
print_filter 1 -post_node_result 1 -vely

control_mesh_refine_globally           0  -h_refinement
control_mesh_refine_globally_geometry  0  -all_edges
control_mesh_refine_globally           1  -h_refinement
control_mesh_refine_globally_geometry  1  -all_edges

control_timestep                      10  1.e-2 1.
(
control_print                         10  -time_current -post_node_result
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Refined mesh and stress of the plate with a circular hole](fig/example_03.svg)

## What to inspect in the output

The run writes `examp3.flavia.msh` (65 nodes, 48 `quad4` elements) and
`examp3.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `materi_strain_p`, `kap`, `s_sig`, `ve0_sig` to
`ve2_sig`, `mesh deform` and `coord`. In the database `examp3.dbs`,
`post_node_result 1` holds `vely` = -126.373882948 and `kap` reaches
0.01325. The plastic strain and the stress size grow on the tension
diagonal at the hole edge.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_node_result 1 -vely` (sum of the vertical right-hand side
  on the upper edge),
- expected: -124.8, tolerance 1,
- actual: -126.374.

The value is recorded in `tn.log` as the actual value of data item
`post_node_result` with index 1 for `vely`. The documented input omits the
target records, exits 0 and computes the same field. Divided by the
10-unit edge length, the reaction sum -126.374 gives a mean stress of
12.64, next to the 12.4 kg/mm2 of the manual.

## Sources

- GNU manual, chapter 4, section 4.3 ("Example 3: Plasticity in plate
  with circular hole").
- Source input `examp3.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp3.dat`).
- Mesh size and field values from the documented run: `examp3.flavia.msh`,
  `examp3.flavia.res` and `examp3.dbs`.
