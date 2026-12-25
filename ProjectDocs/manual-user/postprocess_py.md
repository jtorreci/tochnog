# postprocess_py

A command-line tool that inspects and post-processes the SQLite database written by `control_print_tabular`.

**Status:** GNU extension

## Description

`tools/postprocess.py` reads the SQLite database that
[control_print_tabular](control_print_tabular.md) writes next to its CSV
file, `<base><index>.sqlite`, and prints summaries, statistics and profiles
of the exported results. It saves the work of opening the tables by hand.
Only the `user` subcommand writes: it stores a computed variable in the
`user_data` table of the same database.

The tool needs Python 3 with `pandas`. The `line` subcommand also needs
`numpy`, and `plot` and `line --plot` need `matplotlib`.

## Syntax

```
tools/postprocess.py info  <file>.sqlite
tools/postprocess.py stats <file>.sqlite [--dof <dof> ...] [--csv <out.csv>]
tools/postprocess.py plot  <file>.sqlite --dof <dof> [--node <node> ...] [--out <file.png>]
tools/postprocess.py line  <file>.sqlite --dof <dof> --x1 <x> --y1 <y> --x2 <x> --y2 <y> [--t <time>] [--tol <dist>] [--csv <out.csv>] [--plot <file.png>]
tools/postprocess.py user  <file>.sqlite --name <variable> --expr <expression>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `info` | Print the metadata of the database, the row count of every table, the dof names of `primary_data`, the time range and the node numbers. |
| `stats` | Print count, mean, standard deviation, minimum, percentiles and maximum of the dof columns. `--dof` may be repeated and defaults to all dof columns. `--csv` also writes the table to a CSV file. |
| `plot` | Plot one dof against time, one curve per node, into a PNG file. `--dof` is required. `--node` may be repeated and defaults to all nodes. `--out` gives the file; the default is `<dof>.png`. |
| `line` | Print the dof at the nodes near a straight line, sorted by the distance `s` along the line. `--x1 --y1 --x2 --y2` are the two end points; only x and y are used. `--tol` is the perpendicular distance within which a node is selected (default 0.1). `--t` selects the time, by default the last one. `--csv` writes the profile to a CSV file and `--plot` also renders it to a PNG file. |
| `user` | Evaluate a Python expression over the dof columns and store the result in the `user_data` table. `--name` is the variable name and `--expr` the expression. Existing rows of the same variable are replaced. |

## Example

The input file `biax.dat` with `control_print_tabular 20 -yes` writes
`biax20.sqlite`. A summary of that database:

```
tools/postprocess.py info biax20.sqlite
```

The output lists the metadata, the row count of each table, the dof names
of `primary_data`, the time range and the node numbers.

## Output

The subcommands print their result to standard output. `stats --csv`,
`line --csv` and `plot --out` and `line --plot` write files. `user` writes
one row per node and time step to `user_data`.

## Notes

- The column name of a vector dof is `<dof>_<component>`, for example
  `velx_0` and `vely_1`. The column name of a tensor dof is `<dof>_<i><j>`,
  for example `sigyy_11`.
- The `derived` table adds the stress magnitudes `vmises`, `tresca`, `sig1`,
  `sig2` and `sig3`; they are available as dof columns wherever a stress
  tensor dof is present.
- `line` selects the nodes whose projection lies between the two end points
  and whose perpendicular distance to the segment is at most `--tol`. It
  stops with an error when no node is that close. A zero-length line is an
  error.
- `user` accepts only existing columns and the names `abs`, `sqrt`, `exp`,
  `log`, `sin`, `cos`, `tan`, `min`, `max`, `sum`, `mean` and `len` in the
  expression. An unknown column stops the tool with an error.
- In `stats`, a `--dof` that is not a column is reported with a warning;
  when none of the requested dofs is a column, the tool stops with an
  error.

## Differences with the Professional version

The tool is a GNU addition; the Professional version has no such script.

## See also

- [control_print_tabular](control_print_tabular.md)
