# control_print_number_iterations

`control_print_number_iterations` writes the live equilibrium iteration counter to standard output when its switch is `-yes`.

**Status:** complete

## Description
With the value `-yes`, the program writes one line to standard output at every equilibrium iteration of a time step. This is useful in large calculations, where the progress of the iterations can be followed without opening result files.

The record is indexed like the other control records: the switch is read for the current control index just before the equilibrium loop, and the counter is printed inside the loop. The default, when the record is absent, is `-no`. Any value other than `-yes` prints nothing; no other value is rejected.

The output is a monitor only. No file is written and no data item is stored. It is not the `-inverse_iteration_number` data item, which stores the iteration count of a finished step.

## Syntax
```
control_print_number_iterations <index> <-yes|-no>
```
One switch value.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the time step control. |
| switch | `-yes` prints the iteration counter during the equilibrium iterations. `-no` (default) and any other non-`-yes` value are silent. |

## Example
A one-dimensional truss with eight allowed iterations per time step. With `-yes`, the run writes a monitor line for every equilibrium iteration on standard output.
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_velocity_integrated
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_unknown  0  1 -velx
control_print_number_iterations  20  -yes
control_timestep  20  0.1 0.2
control_timestep_iterations  20  8
element  1  -truss 1 2
element_truss_force  1  0.123
group_truss_area  0  1
group_truss_memory  0  -updated_without_rotation
group_truss_young  0  1
group_type  0  -truss
node  1  0
node  2  1
options_mesh   -follow_material
options_processors   1
options_stabilization   -static
end_data
```

## Output
One line per equilibrium iteration on standard output:

```
control_print_number_iterations: time <time> iteration <iteration>
```

`<time>` is the current time and `<iteration>` is the iteration counter, which starts at 1 for each step.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_number_iterations` is a single-value `INTEGER` record of class `CONTROL` with no required parent.

The record is read in `top.cc` `top()`, just before the equilibrium iteration loop of the time step: `db_get_if_exists( CONTROL_PRINT_NUMBER_ITERATIONS, icontrol, &print_number_iterations, ldum )` with a local default of `-NO`. The print itself is inside the loop and happens when the value is `-YES`. Because the loop condition does not validate other tokens, a value other than `-yes` produces no output and no error.

## Differences with the Professional version
None known.

## See also
[control_timestep](control_timestep.md)
