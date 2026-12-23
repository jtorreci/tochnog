# Example 16: Bearing capacity of a foundation

Plane-strain bearing capacity of a strip foundation on soil with the
Mohr-Coulomb plasticity law, using the symmetry of the problem.

## Problem

A foundation of width 1.52 m rests on a soil domain 6 m by 6 m. The
foundation is symmetric, so only half of the problem is analysed. The
manual compares the maximum average vertical pressure under the footing
with the classical solutions of Prandtl, Coulomb and Terzaghi, which give
values between 0.98e6 and 1.20e6 N/m2 for the maximal average pressure
`sigyy` at the foundation. The computed average is monitored along the
foundation line.

## Model

**Geometry and mesh.** The half domain covers 0 <= x <= 6 and -6 <= y <=
0, with the foundation on the top edge y = 0 from x = 0 to x = 1.52. Four
`quad4` elements on nine nodes form the initial mesh. One `p_refinement`
pass (index 1) turns them into `quad9`; one `h_refinement` pass (index 2)
gives 16 `quad9` elements and 81 nodes, the 16 quadratic elements quoted
in the manual.

**Materials and physics.** One `-materi` group with Young's modulus
207.e6, Poisson ratio 0.3, memory `-updated` and Mohr-Coulomb plasticity:
`group_materi_plasti_mohrcoul 0 0.349 0.069e6 0.349` gives a friction
angle of 0.349 rad (20 degrees), cohesion 0.069e6 and a flow angle of
0.349 rad; the record and its angle convention are described in
[group_materi_plasti_mohr_coul](../group_materi_plasti_mohr_coul.md). The
manual states that the elements are integrated fully; the input contains
no `group_integration_points` record.

**Loads and constraints.** `geometry_line 0` is the bottom edge y = -6,
`geometry_line 1` the left edge x = 0 (the symmetry axis), `geometry_line
2` the right edge x = 6 and `geometry_line 3` the foundation edge y = 0
from x = 0 to 1.52. The bottom edge has `-velx` and `-vely` = 0; the left
and right edges have `-velx` = 0; the foundation edge has `-vely` = -0.05,
a downward velocity of 0.05.

## Input explained

The initialization part declares velocity, total strain, plastic strain
and stress. The mesh and the four geometry lines follow. Four
`bounda_unknown` / `bounda_time` pairs apply the constraints: index 0 on
the bottom, index 1 on the left, index 2 on the right and index 3 on the
foundation. Each constraint stays constant for the whole calculation
because `bounda_time` repeats the same value at t = 0 and t = 100.
`bounda_unknown` is the GNU name of [bounda_dof](../bounda_dof.md).

`post_line 0 0.00 0.00 1.52 0.00` places a result line along the
foundation and `print_filter 0 -post_line_dof 0 -sigyy` selects its
vertical stress. The `p_refinement` and `h_refinement` records follow.
`control_timestep 10 1.e-2 0.6` takes 60 steps of 0.01 to t = 0.6; the
`control_print` and `control_print_history` records are commented out.
The target records at the end remain in the input and are checked at the
end of the calculation; see [check_target](../check_target.md).

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[materi_strain_plasti_mohr_coul](../materi_strain_plasti_mohr_coul.md)
and [control_timestep](../control_timestep.md).

## Complete input

The block below is the documented input; it is the original input and runs
as it is, including its target records.

```tochnog
( Example 16. See manual. )

echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_stress
end_initia

node 1  0.00   0.00
node 2  1.52   0.00
node 3  6.00   0.00
node 4  0.00  -1.52
node 5  1.52  -1.52
node 6  6.00  -1.52
node 7  0.00  -6.00
node 8  1.52  -6.00
node 9  6.00  -6.00

element 1  -quad4 1 2 4 5
element 2  -quad4 2 3 5 6
element 3  -quad4 4 5 7 8
element 4  -quad4 5 6 8 9

(bottom)
geometry_line 0  0.00 -6.00 6.00 -6.00  1.e-4
(left)
geometry_line 1  0.00 -6.00 0.00  0.00  1.e-4
(right)
geometry_line 2  6.00 -6.00 6.00  0.00  1.e-4
(foundation)
geometry_line 3  0.00  0.00 1.52  0.00  1.e-4

bounda_unknown 0  -geometry_line 0 -velx -vely
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_line 1 -velx
bounda_time    1  0. 0. 100. 0.
bounda_unknown 2  -geometry_line 2 -velx
bounda_time    2  0. 0. 100. 0.
bounda_unknown 3  -geometry_line 3 -vely
bounda_time    3  0.0 -0.05 100.0 -0.05

group_type 0  -materi
group_materi_elasti_young 0 207.e6
group_materi_elasti_poisson 0  0.3
group_materi_memory 0  -updated
group_materi_plasti_mohrcoul 0  0.349 0.069e6 0.349

post_line 0  0.00 0.00 1.52 0.00
print_filter 0  -post_line_dof 0 -sigyy

control_mesh_refine_globally  1  -p_refinement
control_mesh_refine_globally  2  -h_refinement

control_timestep              10  1.e-2 0.6
(
control_print                 10  -time_current -post_line_dof
control_print_history         10  -post_line_dof 0 -sigyy
)

target_item 1  -post_line_dof 0 -sigyy
target_value 1 -1.1e6 1.e5
end_data
```

![Deformed mesh and vertical stress under the foundation at the final time](fig/example_16.svg)

## What to inspect in the output

The run writes `examp16.flavia.msh` with 81 nodes and 16 `quad9` elements,
`examp16.flavia.res` with `materi_velocity`, `materi_stress`,
`materi_strain_t`, `materi_strain_p`, `mesh deform` and `coord` at t =
0.6, and `examp16.dbs`. The `post_line_dof 0` record of the database
holds the line averages of the dofs over the foundation; its `-sigyy`
entry (index 17 of the dof order) is -1137113.22235, an average pressure
of 1.137e6 N/m2. The run log also reports that the plastic iterations
reached the maximum of 20000 in three time steps, and that in one step at
most one integration point at time 0.6, element 5, can be off the yield
surface.

## Current result

The reference run of the input exits 0, including its target check:

- target: `post_line_dof 0 -sigyy` (the average vertical stress along the
  foundation),
- expected: -1.1e6, tolerance 1.e5,
- actual: -1.137e6 (the database value -1137113.22235).

The computed average pressure 1.137e6 lies inside the classical range
0.98e6 to 1.20e6 quoted in the manual.

The input does not agree with the manual text in the time stepping: the
manual says the solution is advanced to 0.6 s with time steps of 1e-3,
while the input uses `control_timestep 10 1.e-2 0.6`, steps of 0.01. The
manual also mentions a deformed mesh "at time 1 s", while the input ends
at t = 0.6.

## Sources

- GNU manual, chapter 4, section 4.16 ("Example 16: Bearing capacity of
  foundation").
- Source input `examp16.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp16.dat`).
- Mesh size, field values and warnings from the documented run:
  `examp16.flavia.msh`, `examp16.flavia.res`, `examp16.dbs` and
  `run.log`.
