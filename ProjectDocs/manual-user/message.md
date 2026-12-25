# message

Prints or suppresses the introduction message at the start of a calculation.

**Status:** complete

## Description

`message` controls the introduction message that the program writes to standard output at the start of a run. With the default `-yes`, the message names the executable and its build date, tells the user how to suppress messages, and shows the GNU General Public License warranty notice. With `-no` the message is not printed.

The environment symbol `MESSAGE` or `message` set to `-no` suppresses the message for every run in the shell and overrules the input record.

## Syntax

```
message switch
```

`switch` is `-yes` or `-no`. The record takes no index. The environment symbol is set before the run, for example:

```
export MESSAGE=-no
```

The record is defined as `MESSAGE` in `db_records_initialize()` in `db_records.cc`: INTEGER, one value, no index. `top()` in `top.cc` reads the record and the environment symbol and prints the message.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default): print the introduction message. `-no`: suppress it. |
| `MESSAGE`, `message` (environment) | `-no` (also accepted as `-NO`): suppress the message for every run; overrules the input record. |

## Example

```tochnog
(
One quad4 pulled by its top edge; message -no suppresses the introduction message.
)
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
control_timestep 0 0.1 0.2
message -no
end_data
```

The run prints no introduction message, only the CPU time line.

## Notes

- The message is printed only when the switch is `-yes`.
- The switch is stored in the `.dbs` database under the name `message`.

## Differences with the Professional version

- The text names the GNU executable and the GPL warranty notice instead of the Professional disclaimer. Id: `OUTPUT-TEXT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## History

- The introduction message was added (`F5 W1 U2`, 2026-11-02). Before, the program printed none.
