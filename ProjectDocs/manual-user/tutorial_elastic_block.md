# Tutorial: elastic block

Build and run a two-dimensional elastic block with four elements, supports and a downward load.

## Model

The block occupies `0 <= x <= 2` and `0 <= y <= 2`. Four `quad4` elements
form a 2 x 2 mesh with nine nodes. All elements belong to material group 0,
with Young's modulus 1000 and Poisson ratio 0.3. The left edge is restrained
in x, the bottom edge in y, and three point forces of magnitude 5 act downward
at the top nodes. One timestep computes the static response.

![Mesh, supports and loads of the elastic block](fig/tutorial_elastic_block.svg)

The example uses consistent arbitrary units. With the sign conventions in
[Conventions](conventions.md), the negative y force components point down and
the resulting vertical displacements are negative.

## Step 1: initialize the mechanical fields

`number_of_space_dimensions 2` selects a plane model. The initialization part
activates velocity unknowns, accumulated displacement and stress, then ends
with `end_initia`:

```text
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
```

## Step 2: define the mesh and material

The `node` records form a regular 3 x 3 grid. Each `quad4` connectivity list
uses tensor order: lower left, lower right, upper left, upper right. For
example, element 1 is `1 2 4 5`, not the cyclic list `1 2 5 4`.

`group_type 0 -materi` makes group 0 mechanical. Elements use group 0 by
default, so no separate `element_group` records are needed. The constitutive
records supply elasticity and the small-strain `-total_linear` formulation.

## Step 3: apply supports and loads

`bounda_dof 0` selects left-edge nodes 1, 4 and 7 and prescribes `-velx`;
`bounda_dof 1` selects bottom-edge nodes 1, 2 and 3 and prescribes `-vely`.
Their matching `bounda_time` records keep both values at zero throughout the
step.

Each `force_point` record contains an index, the x and y coordinates, and the
x and y force components. At a mesh node the shape-function distribution puts
the force on that node. The three records together apply total force
`(0, -15)`.

## Step 4: select the calculation and output

`control_timestep 0 1 1` performs one step of size 1. The VTK and history
records use the same control index 0. If this input is saved as
`elastic_block.dat`, the run writes:

- `elastic_block.dbs`, the final database;
- `elastic_block.vtk`, the mesh and selected results for ParaView;
- `node_dof_9_disy.his`, time and vertical displacement of the loaded upper
  right node;
- diagnostic messages on the console and in `tn.log`.

## Complete input

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
node 7 0 2
node 8 1 2
node 9 2 2
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 4 7 -ra -velx
bounda_dof 1 -ra 1 2 3 -ra -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
force_point 0 0 2 0 -5
force_point 1 1 2 0 -5
force_point 2 2 2 0 -5
control_timestep 0 1 1
control_print_vtk 0 -yes
control_print_history 0 -node_dof 9 -disy
end_data
```

Run it with `build/tochnog elastic_block.dat`. Check that the exit status is
0, inspect `node_dof_9_disy.his` for a negative `-disy` value, and open
`elastic_block.vtk` to compare the displacement field with the supports and
loads in the figure. For syntax details, see [Bounda dof](bounda_dof.md),
[Force point](force_point.md), [Control timestep](control_timestep.md),
[Control print VTK](control_print_vtk.md) and
[Control print history](control_print_history.md).
