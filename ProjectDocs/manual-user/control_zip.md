# control_zip

Compresses the output files at the end of a control index.

**Status:** complete

## Description

`control_zip` has the index of a control index. When the last time step of
that control index is closed, the output files of the working directory
are compressed with the gzip program: every file whose name holds
`flavia`, `msh`, starts with `vtk`, ends with `.plt` or ends with `.dbs`.
Only the files that exist are compressed.

The compression happens at the end of the control index, so a later control
index writes new output files that are compressed again by its own
`control_zip` record or by the global [zip](zip.md) record at the end of
the calculation.

The gzip program must be installed. When the compression fails, the
program writes a warning and the calculation continues.

## Syntax

```
control_zip <index> <switch>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<index>` | Index of the control index whose output files are compressed when it ends. |
| `<switch>` | `-yes` compresses the files at the end of that control index, `-no` (default) leaves them alone. |

## Example

A model that writes a database file and compresses it at the end of the
only control index:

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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_zip 0 -yes
end_data
```

After the run the working directory holds `t2.dbs.gz` instead of
`t2.dbs`.

## Output

The compressed files keep their name with the suffix `.gz` added.

## Notes

- The same set of files is compressed as with the global `zip` record.
- The compression runs in the shell, so it needs the gzip program on the
  path of the run.

## Differences with the Professional version

No known differences.

## See also

- [zip](zip.md)
