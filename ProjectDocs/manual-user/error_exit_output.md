# error_exit_output

What Tochnog writes when it stops on an error.

## What it does

When the program stops on an error (an illegal input value, an element
check, a failed solve), it prints the error message and exits with status
1. It writes:

- the GiD files `<name>_error_flavia.msh` / `<name>_error_flavia.res`
  with the mesh and the state at the stop, as the Professional
  (ERROR-EXIT-PRINT, 2026-12-19). An input check that stops before the
  initialisation prints the input coordinates and every dof 0, as the
  Professional does. The regular `<name>.flavia.*` files keep the prints
  of the calculation (before, the GNU appended the error state to them);
- for most error stops, the database file `<name>.dbs` with the current
  state (the Professional writes none).

No GiD error files are written:

- for 1D models (the GNU writes no GiD output for 1D at all; the
  Professional does);
- when the stop happens while the input data part is read, before the
  unknowns are known;
- when the stop happens inside the parallel element loop (other threads
  may still be changing the state).

## Why it is useful

GiD shows the mesh and the state where the calculation stopped, without
mixing it into the result files of the calculation. The exit status tells
scripts that the run failed.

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

exit status 1, and `<name>_error_flavia.msh` / `.res` (test
`elasti_poisson_illegal1`; a stop after the initialisation:
`extrude_error1`).

## Differences with the Professional version

- The Professional 02-08-2026 exits with status 0 after an error (class D
  row ERROR-EXIT-STATUS: the exit status must tell the truth; owner
  2026-12-19).
- The GNU also writes `<name>.dbs` on most error stops.
- The content of the GiD files follows the GNU GiD writer (the layout of
  every GNU GiD print), which differs from the Professional one.
- 1D models and stops in the data part or in the parallel element loop
  write no GiD error files.
