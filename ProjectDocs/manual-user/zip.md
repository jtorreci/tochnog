# zip

Compresses the output files at the end of the calculation.

**Status:** complete

## Description

`zip -yes` compresses the output files of the working directory with the
gzip program when the calculation ends. The record is read in `exit_tn()`
in `miscel.cc`, which calls `zip_output_files()`. The files are the ones
whose name holds `flavia`, the ones whose name ends with `msh`, the ones
that start with `vtk`, and the ones that end with `.plt` or `.dbs`. Only
the files that exist are compressed.

The record is useful in a long calculation that writes a lot of output:
the plain files are replaced by their compressed counterparts, which take
far less disk space. The results are read back with gunzip.

The gzip program must be installed. When the compression fails, the
program writes a warning and the calculation still ends normally.

The per control index record [control_zip](control_zip.md) compresses the
same files at the end of a control index instead.

## Syntax

```
zip -yes
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Compress the output files at the end of the calculation. |
| `-no` | Leave the output files alone (default). |

## Example

A model that writes a database file and compresses it at the end of the
run:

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
zip -yes
end_data
```

After the run the working directory holds `example1.dbs.gz`,
`example1.flavia.msh.gz` and `example1.flavia.res.gz` instead of the three
plain files.

## Output

The compressed files keep their name with the suffix `.gz` added. The
database file of the run is compressed as well, so it has to be unpacked
before it can be read.

## Notes

- The database file and the other end-of-run files are written earlier in
  `exit_tn()`, before the `zip` switch is applied, so the database file of
  the run is part of the set of compressed files.
- A successful compression prints `zip -yes: output files zipped with
  gzip`; the warning shown in the Description appears when the shell loop
  returns a non-zero status.
- The compression runs in the shell, so it needs the gzip program on the
  path of the run.

## Differences with the Professional version

No known differences.

## See also

- [control_zip](control_zip.md)
