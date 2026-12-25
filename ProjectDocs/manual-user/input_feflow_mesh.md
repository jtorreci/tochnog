# input_feflow_mesh

Imports the nodes and elements of a FEFLOW mesh file (`feflow.fem`) directly into the database.

**Status:** partial: `input_feflow_mesh_hydraulic_head` is registered but not read.

## Description

`input_feflow_mesh -yes` reads a finite element mesh written by FEFLOW from the ASCII file `feflow.fem` and puts its nodes and elements into the database at the place where the record stands in the data part. The input file then does not need its own `node` and `element` records for that mesh. The element type of each element is taken from its number of nodes.

`input_feflow_mesh` is a switch read by the input reader while the data part is parsed; it is not stored in the database. The companion record `input_feflow_fem -no` makes the reader open `feflow.dac` instead of `feflow.fem` with the same ASCII layout; it must come before the switch, because the file is read as soon as the switch is read.

The other record of the family, `input_feflow_mesh_hydraulic_head`, is parsed and stored but no routine reads it.

## Syntax

```
input_feflow_fem -yes
input_feflow_mesh -yes
```

## Parameters

| Record | Value | Meaning | Default |
|---|---|---|---|
| `input_feflow_mesh` | `-yes` or `-no` | `-yes` reads the mesh file at this point of the data part. The switch has no index. | `-no` |
| `input_feflow_fem` | `-yes` or `-no` | No index. `-yes`: read `feflow.fem`; `-no`: read `feflow.dac`. Must precede `input_feflow_mesh -yes`. | `-yes` |
| `input_feflow_mesh_hydraulic_head` | `-yes` or `-no` | Registered in `db_records.cc`; no routine reads it, so it has no effect. | none |

The element type is chosen by the number of node numbers on the element line:

| Node numbers | Tochnog element |
|---|---|
| 2 | `-bar2` |
| 3 | `-tria3` |
| 4 | `-quad4` |
| 6 | `-tria6` |
| 8 | `-quad9` |

An element line with any other number of node numbers (one, five, seven or nine) is skipped and no element is stored for it. The file format read is described in Notes.

Errors stopping the run with exit status 1:

- a missing mesh file: `Error: cannot open feflow file : feflow.fem` (or `: feflow.dac` when `input_feflow_fem` is `-no`);
- a switch value starting with `-` that is not a known keyword: `Error in data part.` followed by `I do not know : <word>`;
- an eight-node element written as `-quad9`: the element record has eight node numbers, and the run stops in the calculation with `Error detected for data item : element` and `Error detected for record : <element>`.

## Example

The example runner `scripts/docs/run_examples.py` creates only the `.dat` file in an empty temporary directory, so the runnable example cannot supply a `feflow.fem` file. It therefore keeps the import switched off with `input_feflow_mesh -no`, which is the default, and the model supplies its nodes, element and material records directly:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
input_feflow_mesh -no
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -updated_without_rotation
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
control_timestep 0 1 1
end_data
```

The run ends normally with `CPU time` and no error. To import a mesh instead, put `feflow.fem` in the working directory, replace the `input_feflow_mesh -no` line by `input_feflow_mesh -yes`, and remove the example's own `node` and `element` records; keep the `group_*`, `bounda_*` and `control_timestep` records. The documentation runner cannot create the companion mesh file.

## Output

- The imported nodes and elements in the database.
- The message `Input from feflow file feflow.fem read.`, or `Input from feflow file feflow.dac read.` when `input_feflow_fem` is `-no`.

## Notes

- `input_feflow_read()` in `input.cc` reads the file. The format read is ASCII and line based; the lines are converted to lower case and the leading blanks are skipped:
  - a line that contains `coordinates` or `nodes` starts the node block and ends the element block;
  - a line that contains `elements` starts the element block;
  - a line that contains `problem`, `dimension`, `version` or `feflow`, and a line that begins with `#`, `*` or `/`, is skipped, as are blank lines;
  - a line of the node block holds the node number followed by up to three coordinates, separated by blanks, commas or tabs; the node number becomes the Tochnog node number and the coordinates are stored for the number of space dimensions of the model;
  - a line of the element block holds the element number followed by its node numbers; the element number becomes the Tochnog element number and at most nine node numbers are read.
- `feflow.dac` is read with the same line format as `feflow.fem`; a native binary FEFLOW result file is not parsed.
- An element with eight node numbers is stored as `-quad9` with those eight nodes. Tochnog's `-quad9` element needs nine nodes, so the run stops with `Error detected for data item : element` when such an element is calculated; supply the centre node before calculating with it.
- A line of 100 characters or more ends the read loop: the line is not read and the rest of the file is ignored, because the line buffer holds `MCHAR` characters; keep the lines shorter.
- `input_feflow_fem` and `input_feflow_mesh_hydraulic_head` are ordinary records and are stored in the database; `input_feflow_mesh` is a switch of the input reader and is not stored.
- No input of `validation-suite/test-2026/` uses `input_feflow_mesh`.

## Differences with the Professional version

No known differences.

## See also

- [input_gmsh](input_gmsh.md)
- [input_abaqus](input_abaqus.md)
- [element_3d](element_3d.md)
