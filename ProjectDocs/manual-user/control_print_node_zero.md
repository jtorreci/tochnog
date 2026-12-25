# control_print_node_zero

`control_print_node_zero` selects whether `control_print_node` at the same index writes lines whose value is zero.

**Status:** complete

## Description
The record controls the printing of zero-valued results by [control_print_node](control_print_node.md) at the same control index. The default, when the record is absent, is `-yes`: zero-valued results are printed. With `-no`, a line is omitted when its printed value equals zero. The comparison is exact, so the value must be exactly zero; no tolerance is applied.

The filter applies per file, so one file of a print can be empty while another keeps its lines. The files are still created for every selected part even when the filter removes all lines.

## Syntax
```
control_print_node_zero <index> <-yes|-no>
```
One switch value.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the parent `control_print_node`. |
| switch | `-yes` (default) writes zero-valued results; `-no` suppresses them. Any other value is an input error. |

## Example
A unit square with `velx = 0` everywhere and `vely = 0` at the bottom and `-0.01` at the top. Both print records use `-no`: `vely.0050` keeps only the two nodes with `vely = -0.01`, and `velx.0052` is created empty.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 4 -ra -velx
bounda_unknown  1  -ra 1 2 -ra -vely
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_node  50  -node_dof -vely
control_print_node  52  -node_dof -velx
control_print_node_zero  50  -no
control_print_node_zero  52  -no
control_timestep  50  1 1
control_timestep  52  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
With `-no`, any line whose printed value is exactly zero is omitted from the files of [control_print_node](control_print_node.md). The files themselves are still created and can be empty.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node_zero` is a single-value `INTEGER` record of class `CONTROL` whose required parent is `control_print_node` at the same index.

`print_node.cc` `print_node()` reads the switch with `db_get_if_exists()`, which leaves the local default `-yes` when the record is absent, and rejects values other than `-yes` and `-no`. The comparison against the value is done with `value == 0.`.

## Differences with the Professional version
The zero comparison is exact (`value == 0.0`), a GNU decision where the manual is silent; see [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_node](control_print_node.md)
