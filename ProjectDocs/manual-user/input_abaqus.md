# input_abaqus

Converts an Abaqus input file (`abaqus.inp`) into Tochnog records in `tochnog_abaqus.dat`.

**Status:** partial: `input_abaqus_mesh` is registered but not read.

## Description

`input_abaqus` reads a finite element mesh written for Abaqus from the file `abaqus.inp`, converts its nodes and elements into Tochnog records and writes them to `tochnog_abaqus.dat`. When the file has an `*Elastic` section with a positive Young's modulus, the program also writes a linear elastic material group. The generated file is then brought into the main input with `include tochnog_abaqus.dat`; its trailing `end_data` only closes the included file, so the records after the `include` are still read (see [include](include.md)).

The conversion runs while the data part is read, in two steps:

1. `input_abaqus -yes` arms the import and must come before the trigger.
2. `input_abaqus_continue -yes` runs the conversion at the point where it stands: it reads `abaqus.inp` and writes `tochnog_abaqus.dat`. The filter records (`input_abaqus_name`, `input_abaqus_set`) and the group switch (`input_abaqus_group`) must therefore precede it, and the `include tochnog_abaqus.dat` line must follow it.

`input_abaqus` and `input_abaqus_continue` are read as switches by the input reader and are not stored in the database; the other `input_abaqus_*` records are ordinary records, including `input_abaqus_mesh`, which no routine reads.

## Syntax

```
input_abaqus        -yes
input_abaqus_name   -quad4 -tria3
input_abaqus_set    10 11
input_abaqus_group  -yes
input_abaqus_continue -yes
include tochnog_abaqus.dat
```

The program writes the file `tochnog_abaqus.dat` with `node`, `element` and (optionally) `group_*` records in the usual Tochnog syntax.

## Parameters

| Record | Value | Meaning | Default |
|---|---|---|---|
| `input_abaqus` | `-yes` or `-no` | Arm the import. The switch has no index. | off |
| `input_abaqus_continue` | `-yes` or `-no` | With `input_abaqus -yes` before it, read `abaqus.inp` and write `tochnog_abaqus.dat` at this point of the data part. | `-no` |
| `input_abaqus_group` | `-yes` or `-no` | Write `group_type`, `group_materi_elasti_young`, `group_materi_elasti_poisson` and `group_materi_memory` for the `*Elastic` material. | `-yes` |
| `input_abaqus_name` | List of keyword element names, negated, for example `-quad4 -tria3` | No index. Only elements converted to the listed Tochnog element names are written. Absent or empty: all converted types. | all types |
| `input_abaqus_set` | List of element numbers | No index. Only elements with one of these Abaqus element numbers are written. Absent or empty: all elements. | all elements |
| `input_abaqus_mesh` | `-yes` or `-no` | Registered in `db_records.cc`; no routine reads it, so it has no effect. | none |

Element types read in an `*Element, type=...` section and the Tochnog element written for each:

| Abaqus type | Tochnog element | Node numbers written |
|---|---|---|
| T2D2, T3D2 | `-bar2` | 2 |
| T2D3, T3D3 | `-bar3` | 3 |
| CPS3, CPE3, CAX3, S3 | `-tria3` | 3 |
| CPS6, CPE6 | `-tria6` | 6 |
| CPS4, CPE4, CAX4, M3D4 | `-quad4` | 4 |
| CPS8, CPE8, CAX8, M3D8 | `-quad9` | 8 |

A type outside this table is skipped with the message `Warning: abaqus element type <type> not converted to tochnog.` and the run continues. The type name is compared in lower case and after the `type=` keyword of the `*Element` line.

Errors, all stopping the run with exit status 1:

- a missing `abaqus.inp`: `Error: cannot open abaqus file : abaqus.inp`;
- a switch value starting with `-` that is not a known keyword: `Error in data part.` followed by `I do not know : <word>`;
- a `-quad9` element whose record has only eight node numbers: the run stops in the calculation with `Error detected for data item : element` and `Error detected for record : <element>`;
- an initialized `materi_displacement` with the generated `-updated_without_rotation` memory: `Error: materi_displacement should not be initialized.`

## Example

The example runner `scripts/docs/run_examples.py` creates only the `.dat` file in an empty temporary directory, so the runnable example cannot supply an `abaqus.inp` file. It therefore keeps the import switched off with `input_abaqus -no`, which is the default, and the model supplies its nodes, element and material records directly:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
input_abaqus -no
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

The run ends normally with `CPU time` and no error. To import a mesh instead, put `abaqus.inp` in the working directory, replace the `input_abaqus -no` line by `input_abaqus -yes`, `input_abaqus_continue -yes` and `include tochnog_abaqus.dat`, and remove the example's own `node`, `element` and `group_*` records, which the generated file supplies. Note that `abaqus.inp` and the generated `tochnog_abaqus.dat` are read and written in the working directory; the documentation runner cannot create that companion file.

## Output

- The file `tochnog_abaqus.dat`: a `node` record per node, an `element` record per converted element, and the group records when `input_abaqus_group` is `-yes` and the `*Elastic` section gave a positive Young's modulus.
- The message `Generated tochnog_abaqus.dat from abaqus.inp.`

## Notes

- `input_abaqus_read()` in `input.cc` does the conversion. The file is cleaned of upper case before it is parsed, fields of a data line are separated by commas, and only the sections whose keyword line starts with `*Node`, `*Element` or `*Elastic` are read; every other keyword line, node sets and element sets included, is ignored.
- Node coordinates are written for the number of space dimensions of the model: x always, y in two or three dimensions and z in three dimensions.
- A node line gives the node number and then its coordinates; an element line gives the Abaqus element number, which becomes the Tochnog element number, and its node numbers. The written element keeps the element number of the Abaqus file.
- `*Elastic` gives the Young's modulus in the first comma-separated field and the Poisson ratio in the second. When the file has several `*Elastic` data lines, the last one read is used. The group records are appended at the end of `tochnog_abaqus.dat`, and only when that Young's modulus is larger than 0; the Poisson ratio is written only when it is larger than 0, so an `*Elastic` line with Poisson 0 produces no `group_materi_elasti_poisson` record.
- The generated material uses `group_materi_memory 0 -updated_without_rotation`. With that memory the initialization part must declare `materi_velocity` and `materi_stress` and must not declare `materi_displacement`, otherwise the run stops with `Error: materi_displacement should not be initialized.` (`stress.cc`).
- The `-quad9` record written for a CPS8, CPE8, CAX8 or M3D8 element lists the eight node numbers of the Abaqus card. Tochnog's `-quad9` element needs nine nodes, so the run stops with `Error detected for data item : element` when such an element is calculated; supply the centre node before calculating with it.
- A line of `abaqus.inp` of 100 characters or more ends the read loop: the line is not read and the rest of the file is ignored, because the line buffer holds `MCHAR` characters; keep the lines shorter.
- `input_abaqus` and `input_abaqus_continue` are read in the data part; a missing `input_abaqus -yes` before `input_abaqus_continue -yes` leaves the import off.
- No input of `validation-suite/test-2026/` uses `input_abaqus`.

## Differences with the Professional version

No known differences.

## See also

- [include](include.md)
- [input_gmsh](input_gmsh.md)
- [input_feflow_mesh](input_feflow_mesh.md)
- [element_3d](element_3d.md)
