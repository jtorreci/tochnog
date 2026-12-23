# Input file

A Tochnog input file has an initialization part followed by a data part, each closed by its own terminator.

## Overall layout

An input is plain text containing whitespace-separated words. A record starts
with a keyword and continues with its index, when required, and its values.
Indentation and line breaks improve readability but do not replace the record
structure. Text enclosed in parentheses is a comment.

```
( optional comment )
echo -no
number_of_space_dimensions 2
<other initialization records>
end_initia
<mesh, material, loading, control and output records>
end_data
```

- `echo -no` suppresses the echo of input words; `echo -yes` enables it for
  debugging.
- `number_of_space_dimensions` sets the model dimension to 1, 2 or 3.
- The **initialization part** selects the active physical fields and other
  run-wide settings. `end_initia` closes it.
- The **data part** defines nodes, elements, groups, boundary conditions,
  loads, control indices and output. `end_data` closes it and is required.

## Initialization records

The fields selected before `end_initia` determine the degrees of freedom that
the data part can use. A small elastic model with displacement output normally
declares:

```
materi_velocity
materi_displacement
materi_stress
```

`materi_velocity` activates the velocity unknowns used by the mechanical
system, `materi_displacement` adds accumulated displacement, and
`materi_stress` activates stress storage and output. Other physical models
have their own initialization records; do not copy nonexistent generic names
such as `materi_elasti_young`: elastic constants belong to `group_materi_*`
records in the data part.

## Data records

The complete example below contains one `quad4` element. Nodes 3 and 4 are the
upper left and upper right corners, respectively, because `quad4` uses tensor
order.
Material group 0 supplies the elastic constants. The left and bottom edges
are supported, the right edge receives a small prescribed x velocity, and
`control_timestep 0 1 1` performs one step of size 1.

## Complete minimal example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0.001
control_timestep 0 1 1
end_data
```

Save this as `minimal.dat` and run `build/tochnog minimal.dat`. The run exits
with status 0, writes `minimal.dbs`, and gives node 2 an accumulated
`-disx` value of 0.001. See [Conventions](conventions.md) for the record and
range syntax, and the [elastic-block tutorial](tutorial_elastic_block.md) for
a loaded multi-element model.
