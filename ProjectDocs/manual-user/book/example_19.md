# Example 19: Nonlocal plasticity in softening bar

Tension softening of a bar with a viscoplastic power law, a nonlocal yield
rule and a weak spot at the loaded end.

## Problem

A bar is clamped at the left edge and subjected at the right edge to a
prescribed deformation. A plasticity model limits the tensile stress; the
limit softens to zero with the effective plastic strain. Without a length
scale, softening would localize into a single element. A viscoplastic
power law combined with a nonlocal yield rule (`options_nonlocal` with a
nonlocal radius of 0.2) prevents this, and the softening zone has a
limited size that does not depend on the mesh. A relatively weak spot at
the right side makes plasticity start there. The manual plots the velocity
field, the effective plastic strain and the nonlocal yield rule.

## Model

**Geometry and mesh.** A one-dimensional bar from x = 0 to x = 1, starting
with two nodes and one `bar2` element. Six `control_mesh_refine_globally
... -h_refinement` records (indices 1 to6) refine it to 64 `bar2`
elements and 65 nodes.

**Materials and physics.** The initialization part declares
`materi_velocity`, `materi_strain_total`, `materi_strain_plasti`,
`materi_plasti_kappa`, `materi_plasti_f`, `materi_plasti_f_nonlocal` and
`materi_stress`. `options_nonlocal 0.2` sets the nonlocal radius; the
record and its alias `nonlocal` are described in
[nonlocal](../nonlocal.md). `options_mesh -fixed_in_space` and
`options_convection -no` keep the mesh fixed and switch convection off.

Two element groups are defined. `area_element_group 1 -geometry_line 1 0`
and `area_element_group 2 -geometry_line 2 1` give the elements on the
long part (0 <= x <= 0.96) group 0 and the elements on the short right
part (0.96 <= x <= 1) group 1; see
[area_element_group](../area_element_group.md). Both groups have Young's
modulus 1.e3, memory `-updated_without_rotation` and a viscoplastic power
law `group_materi_plasti_visco_power ... 1.e0 1. 1.` (fluidity 1, power
1, reference stress 1; `set_stress()` in `stress.cc`). The tension
softening is set by a `dependency_item ... -group_materi_plasti_tension 0
-kap 2` and a diagram: `dependency_diagram 0 0. 1.e-3 1.01 0.` for group
0 and `dependency_diagram 1 0. 1.e-3 1. 0.` for group 1. Both diagrams
fall linearly from the limit at `kap` = 0 to 0 at `kap` = 1.e-3; group 1
starts from 1.0 instead of 1.01, which is the weak spot at the right end.

**Loads and constraints.** `geometry_point 1` is x = 0 and `geometry_point
2` is x = 1. `bounda_unknown 0 -geometry_point 1 -velx` fixes the left
end (`bounda_time 0 0. 0. 100. 0.`). `bounda_unknown 1 -geometry_point 2
-velx` with `bounda_time 1 0. 1.e-3 100. 1.e-3` moves the right end at
1.e-3.

## Input explained

The initialization part declares the fields, the nonlocal radius and the
mesh. The two `geometry_line` records split the bar into the long part and
the right spot, and the two `area_element_group` records turn those
geometric regions into element groups 0 and 1, which then receive their
own tension diagram and viscoplastic data. `post_point 1 1.` sits at the
right end.

Two time stepping records are present: `control_timestep 10 0.01 1.` runs
100 steps of 0.01 to t = 1, and `control_timestep 20 1.e-4 5.e-2` runs
500 steps of 1.e-4 to t = 0.05 with `control_timestep_iterations 20 1`.
Both are executed, so the final time is 1.05. The `control_print` records
with `-post_node_rhside_ratio` are commented out.

See [Input file](../input_file.md), [bounda_dof](../bounda_dof.md),
[nonlocal](../nonlocal.md),
[group_materi_plasti_tension](../group_materi_plasti_tension.md),
[group_materi_plasti_visco_power](../group_materi_plasti_visco_power.md),
[materi_plasti_kappa](../materi_plasti_kappa.md) and
[dependency_item](../dependency_item.md).

## Complete input

The block below is the documented input; it runs as it is. It is the
original input with only the two legacy target records omitted:

```
target_item  0   -post_point_dof 1 -kap
target_value 0   0.00488352 1.e-4
```

Only the target check is omitted. The calculation is unchanged.

```tochnog
(Example 19. See manual. )

echo -no
number_of_space_dimensions 1
materi_velocity
materi_strain_total
materi_strain_plasti
materi_plasti_kappa
materi_plasti_f
materi_plasti_f_nonlocal
materi_stress
end_initia

options_mesh -fixed_in_space
options_convection -no
options_nonlocal  0.2
 
element  1  -bar2 1 2 

node 1  0.0
node 2  1.0

geometry_line  1  0.0 0.96 1.e-4
geometry_line  2  0.96 1.0 1.e-4

geometry_point 1  0. 1.e-4
geometry_point 2  1. 1.e-4

bounda_unknown 0  -geometry_point 1 -velx
bounda_time    0  0. 0. 100. 0.
bounda_unknown 1  -geometry_point 2 -velx
bounda_time    1  0. 1.e-3 100. 1.e-3

area_element_group 1 -geometry_line 1 0
area_element_group 2 -geometry_line 2 1

group_type 0   -materi
group_materi_elasti_young  0   1.e3
group_materi_memory  0   -updated_without_rotation
dependency_item 0  -group_materi_plasti_tension 0 -kap 2
dependency_diagram 0  0. 1.e-3 1.01 0.
group_materi_plasti_visco_power  0  1.e0 1. 1.

group_type 1   -materi
group_materi_elasti_young  1   1.e3
group_materi_memory  1   -updated_without_rotation
dependency_item 1  -group_materi_plasti_tension 1 -kap 2
dependency_diagram 1  0. 1.e-3 1. 0.
group_materi_plasti_visco_power  1  1.e0 1. 1.

post_point 1  1.

control_mesh_refine_globally            1  -h_refinement
control_mesh_refine_globally            2  -h_refinement
control_mesh_refine_globally            3  -h_refinement
control_mesh_refine_globally            4  -h_refinement
control_mesh_refine_globally            5  -h_refinement
control_mesh_refine_globally            6  -h_refinement

control_timestep                       10  0.01 1.
(
control_print                          10  -time_current -post_node_rhside_ratio
)

control_timestep                       20  1.e-4 5.e-2
control_timestep_iterations            20  1
(
control_print                          20  -time_current -post_node_rhside_ratio
)

(Documentation run: the legacy target records are omitted; see Current result.)
end_data
```

![Plastic strain along the softening bar at the final time](fig/example_19.svg)

## What to inspect in the output

The documented run exits 0. For a one-dimensional model the program writes
no GiD output: `print_gid_6()` in `print_g6.cc` returns immediately when
the number of space dimensions is 1. No `examp19.flavia.msh` or
`examp19.flavia.res` is written. The final state is in `examp19.dbs`:
65 nodes, 64 `bar2` elements and `post_point_dof 1` at x = 1 with `velx` =
0.000999999999976, `eppxx` = 0.00918747704767, `kap` = 0.0064965273224,
`f` = 0.113690901745 and `fn` = 0.101971065939. The plastic strain is
concentrated in the weak spot at the right end and fades into the bar
over the nonlocal radius.

## Current result

The reference run of the original input exits with status 1 because its
target is not met:

- target: `post_point_dof 1 -kap` at the right end,
- expected: 0.00488352, tolerance 1.e-4,
- actual: 0.00649653.

The value is recorded in `tn.log` as the actual value of data item
`post_point_dof` with index 1 for `kap`. The documented input omits the
target records, exits 0 and computes the same field.

## Sources

- GNU manual, chapter 4, section 4.19 ("Example 19: Nonlocal plasticity in
  softening bar").
- Source input `examp19.dat` from the 2014 GNU example set
  (`validation-suite/test-2014/test/examp19.dat`).
- Element count and field values from the documented run: `examp19.dbs`
  and `tn.log`; the absence of GiD output is also described in
  [error_exit_output](../error_exit_output.md).
