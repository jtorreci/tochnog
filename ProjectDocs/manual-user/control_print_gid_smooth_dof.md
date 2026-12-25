# control_print_gid_smooth_dof

`control_print_gid_smooth_dof` smooths selected nodal dof results in the GiD output files.

**Status:** complete

## Description
The record selects which nodal dof fields of the GiD results are smoothed before they are written. Smoothing changes only the print copy of the nodal values, so the calculation and the stored database are not affected.

Write `-all` to smooth every dof, or list dof types and dof labels such as `-materi_stress` or `-sigxx` to smooth only those dofs. With no selection nothing is smoothed.

Each smoothing pass replaces the value of a node by `0.75` times its old value plus `0.25` times the mean of the other nodes of the elements around it. A bounded dof keeps its value; a displacement is also kept where its velocity is bounded, and the integrated velocity is kept where the velocity is bounded. The number of passes comes from `control_print_gid_smooth_n` (default 10, `0` disables smoothing). The smoothed displacement is also the one written in the `mesh deform` result.

## Syntax
```
control_print_gid_smooth_dof  <index>  -all
control_print_gid_smooth_dof  <index>  <dof_0> <dof_1> ...
control_print_gid_smooth_n    <index>  <number_of_smoothings>
print_gid_smooth_dof  -all
print_gid_smooth_dof  <dof_0> <dof_1> ...
print_gid_smooth_n    <number_of_smoothings>
```
`<index>` is the control index of the `control_print_gid` record that prints. The `print_gid_smooth_dof` and `print_gid_smooth_n` records are the global defaults; they have no index and a control record of the same name overrules them for its own index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of a `control_print_gid` record. |
| `dof_i` | Integer dof type or dof label (`-materi_stress`, `-sigxx`, ...), or `-all` for every dof. The default is no selection. |
| `number_of_smoothings` | Integer number of smoothing passes, default `10`. `0` disables smoothing; a negative value is an error at print time. |

## Example
The model has three `-quad4` elements and a fixed displacement at nodes 1 and 5. `-all` with the default ten passes smooths every nodal dof field in `example1.flavia.res`; the bounded displacement at nodes 1 and 5 stays at its fixed value.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 3 0
node 5 0 1
node 6 1 1.3
node 7 2 0.8
node 8 3 1
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx -vely
bounda_dof 2 5 -velx -vely
bounda_time 2 0.
bounda_time 0 0.
bounda_force 1 8 -vely
bounda_time 1 1.
control_timestep 10 1. 1.
control_print_gid 10 -yes
control_print_gid_smooth_dof 10 -all
end_data
```

## Output
The smoothed values appear in the nodal result blocks of the `<base>.flavia.res` file written by the `control_print_gid` records. The `<base>.flavia.msh` mesh is written once, at the first GiD print, and is not changed. Results are written at every print.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_gid_smooth_dof` is an `INTEGER` list of length `DATA_ITEM_SIZE` (variable length, class `CONTROL`, required parent `CONTROL_PRINT_GID`); `control_print_gid_smooth_n` is an `INTEGER` single value (class `CONTROL`, required parent `CONTROL_PRINT_GID`). The globals `print_gid_smooth_dof` and `print_gid_smooth_n` have no index.

`print_gi.cc` `print_gid_options_get()` reads both records with `print_option_list()` and `print_option()` from `miscel.cc`, and rejects a negative number of smoothings with `print_gid_option_error()`. `print_gi.cc` `print_gid_smooth()` performs the passes, called from `print_g6.cc` `print_gid_6()` before the results are written. The dof type and label names are the ones generated in `db_records.cc` `db_records_initialize()`.

The global record `print_gid_smooth_n` takes the number of smoothings without an index.

## Differences with the Professional version
Named dofs are smoothed by the GNU; the reference program smooths only with `-all` and leaves the output unchanged when dofs are named (row `GID-SMOOTH-NAMED` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also
[control_print_gid_dof](control_print_gid_dof.md), [control_print_gid_other](control_print_gid_other.md), [print_gid_options](../manual-developer/print_gid_options.md)

## History
Implemented 2026-11-24 with the GiD option family; the named-dof behaviour follows the manual by owner decision.
