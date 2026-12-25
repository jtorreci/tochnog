# control_system_call

Runs your own program during the control index.

**Status:** complete

## Description

`control_system_call index value` runs the executable file `tochnog_system_call.sh` of the working directory in control index `index`, with `value` as its first argument. Use it to log the progress of a long run, to copy intermediate results at a consistent point, or to send a message when the calculation reaches a control index.

The routine `control_system_call()` in `top.cc` calls the program at the end of every converged time step of the index, before the prints of that step, and once more at the end of the control index. A control index without time steps gives one call.

Tochnog waits until the program has finished. What the program writes to its standard output goes to the output of the run; its standard error output is discarded, and its exit status is ignored. A program without a `#!` line is run by `/bin/sh`.

If `tochnog_system_call.sh` is missing or not executable, the call is skipped with one warning, and the calculation continues.

## Syntax

```
control_system_call index value
```

The program is the file `tochnog_system_call.sh` of the working directory, and must be executable, for example:

```
#!/bin/sh
echo "control value $1" >> system_call.out
```

`control_system_call` is an INTEGER record of one value, as `db_records_initialize()` in `db_records.cc` defines it.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index in which the program is run. |
| `value` | Integer, passed to the program as its first argument (`$1` in a shell script). No range check is made. |

## Example

```tochnog
(
Call an external script at every converged step of the control index.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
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
control_timestep 10 0.05 0.05
control_system_call 10 7
check_combination -no
end_data
```

Put the shell script shown under Syntax beside this input. Without the script the run prints one warning and still ends normally.

## Notes

- The call runs before the prints of the converged step, so a program that changes files of the working directory does so before the step writes its output.
- The program is looked up in the working directory, not on the search path.
- Only Unix-like systems are supported; the `tochnog_system_call.bat` of the batch version is not used.
- The warning is printed once per run, not once per call.

## Differences with the Professional version

- The GNU runs `./tochnog_system_call.sh` of the working directory and warns when it is missing or not executable. The Professional searches the program on the `PATH` and is silent when it is not found. With `.` in the `PATH` the calls, their order, the argument and the handling of output and exit status are equal. Id: `SYSCALL-PATH`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_timestep](control_timestep.md)
