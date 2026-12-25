# control_print_tabular

`control_print_tabular` writes the nodal results at each print step to a comma-separated file and, when the build includes SQLite, to a sibling SQLite database.

**Status:** complete

## Description
The record exports the nodal solution for programmatic post-processing with a spreadsheet, Python, R or SQL. At every time step of its control index it appends one row per node to `<base><index>.csv`, with the original node number, the current time, every primary unknown and, when a matrix dof is present, the derived stress magnitudes. The SQLite sibling holds the same information in normalised tables.

Only the value `-yes` performs the export. Every other value, including `-no`, is ignored silently.

## Syntax
```
control_print_tabular  index  switch
```
`index` is the integer control index of a `control_timestep` record; the export runs at the time steps of that index. `switch` is `-yes` to enable the export or any other token to disable it without a message. The record has no default and no required parent record.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index. Use the index of the [control_timestep](control_timestep.md) record that runs the calculation steps to export. |
| `-yes` | Enable the export. |
| any other value | Disable the export without an error or message. |

## Example
A two-step compression of a single `-quad4` element, exported at control index 20:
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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 20 0.1 0.2
control_print_tabular 20 -yes
end_data
```
The run writes `<base>20.csv`, that is `example120.csv` for the file `example1.dat`, with two appended result rows per node and, when SQLite is compiled in, the sibling `example120.sqlite`.

## Output
### CSV
The file name is the input file name without extension, followed by the control index in decimal without padding and `.csv`. When the file does not exist, the first print creates it and writes the header; if it already exists, also from an earlier run, the header is not repeated and the new rows are appended. Remove the file before a run to start a clean series.

The first two columns are `node` and `t`. The remaining columns follow the declared primary unknowns. The exporter walks the slots of the node dof vector one by one, and every slot contributes its own block of columns:

- a scalar slot contributes one column named with the label of the slot;
- a vector slot contributes `ndim` columns `<label>_0` to `<label>_<ndim-1>`, where `<label>` is the label of that slot;
- a matrix slot contributes nine columns `<label>_00` to `<label>_22`, in 3x3 order even in a two-dimensional model, where `<label>` is the label of that slot.

A dof declared as a vector or as a matrix therefore contributes one block per slot, not one block per dof. The velocity dof of the example has the slots `velx` and `vely`, and both are marked as vectors, so the columns are `velx_0`, `velx_1`, `vely_0` and `vely_1`. The stress dof has the slots `sigxx`, `sigxy`, `sigxz`, `sigyy`, `sigyz` and `sigzz`, and all six are marked as matrices, so the columns are `sigxx_00` to `sigxx_22`, `sigxy_00` to `sigxy_22`, `sigxz_00` to `sigxz_22`, `sigyy_00` to `sigyy_22`, `sigyz_00` to `sigyz_22` and `sigzz_00` to `sigzz_22`. The column `sigyy_11` is produced.

If at least one matrix dof exists, five more columns follow: `vmises`, `tresca`, `sig1`, `sig2`, `sig3`, computed from the first matrix slot by `calc_derived()` in `derived.cc`. Principal stresses are sorted in descending algebraic order, `tresca` is `sig1 - sig3`, and all five values are zero when the stress tensor is zero.

Each row carries the original input node number and the current time.

### SQLite
The sibling `<base><index>.sqlite` is written when the build has SQLite support. When SQLite is unavailable, the program prints `Warning: SQLite not available in this build; CSV written only.` and still writes the CSV.

The schema has these tables:

- `coords(node, x, y, z)`: nodal coordinates; `z` is 0 in 2D.
- `primary_data(node, dof, t, value)`: one long-format row per node, dof and time, using the same dof names as the CSV columns.
- `derived(node, t, vmises, tresca, sig1, sig2, sig3)`: derived stress magnitudes, one row per node and time.
- `user_data(node, variable, t, value)`: user variables added later by `tools/postprocess.py user`; the exporter itself does not fill this table.
- `meta(key, value)`: the entries `ndim`, `convention` (value `compression-negative`) and `file_base`.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, fixed-length flag off (`fixed_length = 0`), class `CONTROL`, no required parent. The reader is `print_tb.cc` `print_tabular()`, called from the step dispatch in `top.cc` only when the value equals `-yes`. It copies `VERSION_NORMAL` to `VERSION_PRINT` and uses `renumbering()` so that the output carries the original node numbers. Derived values come from `derived.cc` `calc_derived()`; the SQLite tables are created by `sqlite.cc` `SqliteDB::create_schema()` and opened through `sqlite_db_open()`. SQLite support is controlled at build time by `SQLITE_USE` in `tn_sqlite.h`.

The exporter always writes every declared primary dof; there is no dof filter. The frequency records [control_print_frequency_timeinterval](control_print_frequency_timeinterval.md) and [control_print_frequency_timestep](control_print_frequency_timestep.md) gate the print in the same way as the other `control_print_*` records.

## Differences with the Professional version
None known.

## See also
[control_timestep](control_timestep.md), [control_print_vtk](control_print_vtk.md), [control_print_tecplot](control_print_tecplot.md), [control_print_frequency_timeinterval](control_print_frequency_timeinterval.md), [control_print_frequency_timestep](control_print_frequency_timestep.md)
