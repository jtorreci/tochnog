# control_print_dof

`control_print_dof` writes nodal coordinates and primary unknown values to separate text files.

**Status:** complete

## Description
Use it to obtain one file per degree-of-freedom component at a control index. Vector and matrix fields are split into their stored components. Node numbers are included by default and can be controlled with `control_print_dof_id`.

## Syntax
```
control_print_dof <control_index> <-yes|-no|-separate_index|-separate_sequential>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index at which nodal values are written. |
| `-yes` | Write files with the control index as suffix. |
| `-no` | Suppress output. |
| `-separate_index` | Write files with the control index as suffix. |
| `-separate_sequential` | Write files with a run-local sequential suffix. |

## Example
The example writes coordinate and dof files with suffix `20`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
element_group 1 0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_density 0 1
bounda_unknown 0 -ra 1 2 -ra -velx -vely
bounda_unknown 1 -ra 3 4 -ra -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
control_timestep 20 0.1 0.1
control_print_dof 20 -separate_index
end_data
```

## Output
Each dof file contains one line per active node: `ndim` coordinates, the component value, and normally the original node number. Coordinate files are named `coord_<direction>.<suffix>`. Files are replaced on every print. Real values use scientific notation with 12 digits after the decimal point.

## Notes
The reader only gives special treatment to `-no` and `-separate_sequential`; other accepted integer data values follow the indexed-file path.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. Output is implemented in `print_hi.cc` `print_dof()` after print-version renumbering.

## Differences with the Professional version
None known.

## See also
[control_print_dof_id](control_print_dof_id.md)
[control_print_dof_smooth_dof](control_print_dof_smooth_dof.md)
