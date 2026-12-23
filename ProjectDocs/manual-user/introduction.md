# Introduction

Tochnog GNU is a free finite-element program for mechanical, thermal, groundwater and coupled field analyses.

## About this manual

This manual documents the input records and workflows of Tochnog GNU. It is a
reference companion to the original Tochnog manual: the original document
explains the method and the established input language, while these pages
describe the currently implemented GNU records, aliases and extensions.
Feature pages also record known differences from Tochnog Professional, the
separate commercial version; they do not describe the Professional binaries
or claim that every Professional feature is available here.

Start with [Input file](input_file.md) and [Conventions](conventions.md), then
work through [Tutorial: elastic block](tutorial_elastic_block.md). The
[Glossary](glossary.md) defines recurring terms, and the [topic index](README.md)
links to every feature page.

## Running a calculation

Save the input as a text file with the `.dat` suffix and pass its name to the
program from the directory that contains it:

```
build/tochnog model.dat
```

The base name of the input file (`model` here, without the `.dat` suffix)
names the output files. Relative include files and imported meshes are read
from the working directory. A successful calculation returns exit status 0;
an input or calculation error returns a nonzero status. Console messages and
`tn.log` help diagnose the run.

## Output files

A normal run writes the final database to `<base>.dbs` and appends diagnostic
messages to `tn.log`. The database is a text representation of the model and
its calculated state. Additional records select other output:

- [control_print_database](control_print_database.md) writes database
  snapshots at control indices.
- [control_print_vtk](control_print_vtk.md) writes `.vtk` files for ParaView.
- [control_print_gmsh](control_print_gmsh.md) writes Gmsh 2.2 `.msh` files.
- GiD output uses `<base>.flavia.msh` and `<base>.flavia.res`; an error stop
  can also write `<base>_error_flavia.msh` and `<base>_error_flavia.res`.
- [control_print_history](control_print_history.md) writes `.his` time-series
  files for selected records.
- Tecplot, tabular, FRD and plain-text degree-of-freedom outputs are available
  through their corresponding `control_print_*` records.

Only the requested optional files are produced. See
[Error exit output](error_exit_output.md) for the files and status used when a
calculation stops on an error.

## Documentation conventions

Record names, file names and degree-of-freedom labels appear in code font.
Complete examples use `tochnog` fences and can be run as written. Known
compatibility differences are listed on each feature page and indexed in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
