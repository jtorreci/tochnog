# error_exit_output

What Tochnog writes when it stops on an error.

## What it does

When the program stops on an error (an illegal input value, an element
check, a failed solve), it prints the error message, writes the database
file `<name>.dbs` with the current state and, when the mesh is already
initialised, the GiD files `<name>.flavia.msh` / `<name>.flavia.res`.
The exit status is 1.

An input check that stops before the initialisation (for example
`group_materi_elasti_poisson` 0.5, see
[group_materi_elasti_poisson](group_materi_elasti_poisson.md)) writes the
database file only: the GiD print needs the start geometry of the nodes,
which does not exist yet.

## Why it is useful

The message on the screen is the one of the error. Before (C197,
2026-12-15) an input check was followed by an unrelated "Error detected
for data item : node_start_refined", from the GiD print that failed on
the missing start geometry.

## Input syntax

No record: this is the behaviour of every error stop.

## Example

```
group_materi_elasti_poisson 0 0.5
```

Output:

```
Error, illegal poisson ratio detected.
group_materi_elasti_poisson index : 0
```

and nothing more (test `elasti_poisson_illegal1`).

## Differences with the Professional version

The Professional 02-08-2026 writes `<name>_error_flavia.msh` /
`<name>_error_flavia.res` on an error stop (also on an input check, with
the input coordinates) and exits with status 0.
