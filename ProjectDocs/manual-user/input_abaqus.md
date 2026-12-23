# input_abaqus

Imports a mesh and elastic material from an Abaqus input file (`abaqus.inp`) and writes them as Tochnog records to `tochnog_abaqus.dat`.

**Status:** partial: `input_abaqus_mesh` is not implemented

## Description

`input_abaqus` reads a finite element mesh written by Abaqus from the file
`abaqus.inp`. It converts the nodes and elements into Tochnog records, writes
them to `tochnog_abaqus.dat`, and optionally writes group records for the
elastic material found in an `*Elastic` section. The generated file is then
included into the input with `include tochnog_abaqus.dat`; the trailing
`end_data` of the generated file only closes the included file, the records
after the `include` are still read.

The conversion runs in two steps:

1. `input_abaqus -yes` stores the switch; it must be followed by the
   `input_abaqus_*` sub-options.
2. `input_abaqus_continue -yes` triggers the read of `abaqus.inp` and the
   generation of `tochnog_abaqus.dat`. The other sub-options
   (`input_abaqus_group`, `input_abaqus_name`, `input_abaqus_set`) must come
   before it, because it runs the conversion as soon as it is read; the
   `include` of the generated file follows it.

Element conversions:

| Abaqus element type | Tochnog element | Nodes written |
| --- | --- | --- |
| T2D2, T3D2 | `-bar2` | 2 |
| T2D3, T3D3 | `-bar3` | 3 |
| CPS3, CPE3, CAX3, S3 | `-tria3` | 3 |
| CPS6, CPE6 | `-tria6` | 6 |
| CPS4, CPE4, CAX4, M3D4 | `-quad4` | 4 |
| CPS8, CPE8, CAX8, M3D8 | `-quad9` | the 8 nodes of the Abaqus card |

Element types outside this list are skipped with the warning
`Warning: abaqus element type <type> not converted to tochnog.`

## Syntax

```
input_abaqus -yes
input_abaqus_continue -yes
include tochnog_abaqus.dat
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `input_abaqus -yes` / `-no` | Enable or disable the Abaqus import (default `-no`). |
| `input_abaqus_continue -yes` / `-no` | `-yes` reads `abaqus.inp` and generates `tochnog_abaqus.dat`. The other sub-options must precede it. |
| `input_abaqus_group -yes` / `-no` | `-yes` (default) converts the Young's modulus and Poisson ratio of an `*Elastic` section into `group_type`, `group_materi_elasti_young`, `group_materi_elasti_poisson` and `group_materi_memory` records. |
| `input_abaqus_name <names>` | No index. A list of negated Tochnog element names (for example `-quad4 -tria3`): only those types are converted. Absent or empty means all types. |
| `input_abaqus_set <numbers>` | No index. A list of Abaqus element numbers: only those elements are written. Absent or empty means all elements. |
| `input_abaqus_mesh -yes` / `-no` | Registered but not implemented; the switch has no effect. |

## Example

A complete elastic model in which the import is switched off (`-no`, the
default), so the input runs without an `abaqus.inp` file:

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

The run completes with `CPU time` and no error. To import instead, provide
`abaqus.inp` in the working directory, replace the `input_abaqus -no` line by
`input_abaqus -yes`, `input_abaqus_continue -yes` and
`include tochnog_abaqus.dat`, and drop the example's own `node`, `element` and
`group_*` records, which the generated file supplies. The example runner
`scripts/docs/run_examples.py` creates only the `.dat` file, so the runnable
example keeps the import switched off.

## Output

- The file `tochnog_abaqus.dat`, holding `node` and `element` records and,
  when `input_abaqus_group` is `-yes` and an `*Elastic` section gave a Young's
  modulus, the elastic group records.
- The message `Generated tochnog_abaqus.dat from abaqus.inp.`

## Notes

- Only the sections `*Node`, `*Element` (with `type=...`) and `*Elastic` are
  read; node sets and element sets are skipped. Lines are compared in lower
  case, fields are separated by commas, and node coordinates are written for
  the number of space dimensions of the model (the third component only in
  3D).
- `*Elastic` gives the Young's modulus and the Poisson ratio. The Poisson
  ratio is written only when it is larger than 0, so an `*Elastic` line with
  Poisson 0 produces no `group_materi_elasti_poisson` record.
- The generated group records use `group_materi_memory 0
  -updated_without_rotation`. With that memory the initialization part must
  declare `materi_velocity` and `materi_stress` and must not declare
  `materi_displacement` (otherwise the run stops with `Error:
  materi_displacement should not be initialized.`).
- The `-quad9` line written for a CPS8/CPE8/CAX8/M3D8 element lists the eight
  nodes read from the Abaqus card; Tochnog's `-quad9` element takes nine
  nodes, so add the centre node before running such an element.
- A missing `abaqus.inp` stops the run with `Error: cannot open abaqus file
  abaqus.inp`.
- `input_abaqus_name` and `input_abaqus_set` take their values without an
  index.

## Differences with the Professional version

No known differences.

## See also

- [include](include.md)
- [input_gmsh](input_gmsh.md)
- [input_feflow_mesh](input_feflow_mesh.md)
- [element_3d](element_3d.md)
