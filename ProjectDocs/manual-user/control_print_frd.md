# control_print_frd

`control_print_frd` writes mesh and result data in CalculiX FRD format.

**Status:** complete

## Description
Use it for FRD-based post-processing. The writer emits supported elements, primary dof results, post-calculation fields, and applicable boundary/reaction blocks. The switch selects one accumulating file or separate files by control index or sequence.

## Syntax
```
control_print_frd <control_index> <-yes|-no|-separate_index|-separate_sequential>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index at which results are written. |
| `-yes` | Append results to `<base>.frd`; the mesh is written once. |
| `-no` | Suppress FRD output. |
| `-separate_index` | Write `<base>_<control_index, three digits>.frd`. |
| `-separate_sequential` | Write `<base>_<sequence, four digits>.frd`. |

## Example
The example writes one accumulating `example1.frd` file when the input is named `example1.dat`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
condif_temperature
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
group_type 0  -materi -condif
group_materi_elasti_young 0  1000.
group_materi_elasti_poisson 0  0.
group_materi_memory 0  -total_linear
group_condif_density 0  1.
group_condif_capacity 0  1.
group_condif_conductivity 0  1.
bounda_dof 0  -ra 1 3 -ra -velx
bounda_dof 1  -ra 1 -ra -vely
bounda_dof 2  -ra 2 4 -ra -velx
bounda_time 2  0. 0.01 1. 0.01
bounda_dof 3  -ra 1 3 -ra -temp
bounda_dof 4  -ra 2 4 -ra -temp
bounda_time 4  0. 1. 1. 1.
control_timestep 0  1. 1.
control_print_frd 0  -yes
end_data
```

## Output
The base file contains one mesh followed by result blocks. Separate-index files are replaced on repeated prints at the same index; sequential files use a run-local counter. No FRD file is created when the model has no element type supported by the FRD writer.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. The record is dispatched by `top.cc` and implemented in `print_fr.cc` `print_frd()`; final file closure is handled by `miscel.cc` `exit_tn()`.

## Differences with the Professional version
Deliberate layout corrections relative to the Professional writer are listed as [`C27-FRD`](../DIVERGENCES-PROFESSIONAL.md).
