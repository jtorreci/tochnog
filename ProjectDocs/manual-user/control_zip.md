# control_zip

Compresses the output files at the end of a control index.

**Status:** complete

## Description

`control_zip` has the index of a control index. When that control index
ends, the files of the working directory whose name holds `flavia`, whose
name ends with `msh`, starts with `vtk`, ends with `.plt` or ends with
`.dbs` are compressed with the gzip program. Only the files that exist are
compressed.

The record is read in `top()` in `top.cc` after the control index closes,
and `zip_output_files()` in `miscel.cc` runs the shell loop that calls gzip.
The database file of the run is written when the program ends, after the
last control index, so `control_zip` normally does not compress it; the
global [zip](zip.md) record does.

The shell loop returns the status of its last test, so the program prints
`Warning: control_zip -yes but gzipping the output files failed (is the
gzip program installed?)` whenever the pattern `*.dbs` matches no file at
that moment. That is the normal case, because the `.dbs` file of the run
does not exist yet; the files that do exist are compressed and the
calculation continues.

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

A model that writes GiD result files during its only control index and
compresses them when the index ends:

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
control_print_gid 0 -yes
control_zip 0 -yes
end_data
```

The run leaves `example1.flavia.msh.gz` and `example1.flavia.res.gz`
instead of the two GiD files that `control_print_gid` wrote during the step.
Its database file `example1.dbs` is written
after the control index and stays uncompressed, and the warning line of the
Description appears in the output.

## Output

The compressed files keep their name with the suffix `.gz` added.

## Notes

- The same set of patterns is compressed as with the global `zip` record.
- The compression runs in the shell, so it needs the gzip program on the
  path of the run.
- A file that is written after the end of the control index, such as the
  database file of the run or the vtk file of `print_vtk_calculation`, is
  not compressed by this record.

## Differences with the Professional version

No known differences.

## See also

- [zip](zip.md)
