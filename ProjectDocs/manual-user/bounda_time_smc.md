# bounda_time_smc

Prescribes a boundary value from a Strong Motion CD file (`<index>.smc`).

**Status:** complete

## Description

`bounda_time_smc` makes the boundary record with the same index take its values over time from an accelerogram file in the USGS Strong Motion CD (SMC) format. The file is opened and read in every evaluation of the boundary, that is in every equilibrium iteration of every time step; the two samples around the current time are interpolated linearly and the result is applied to the dof named by `bounda_dof` or `bounda_unknown`, typically an acceleration `-accx`, `-accy` or `-accz` of a base. Before the first sample time and after the last one the dofs of the record are free.

The reader is `bounda_time_smc_read()` in `bounda.cc`, called from `bounda()`; the record definitions are `BOUNDA_TIME_SMC`, `BOUNDA_TIME_SMC_UNITS` and `BOUNDA_TIME_SMC_OFFSET` in `db_records.cc`. Two companion records belong to the switch: `bounda_time_smc_units` is mandatory, `bounda_time_smc_offset` is optional.

The samples are stored in centimetres and seconds. `bounda_time_smc_units` converts them to the units of the model.

## Syntax

```
bounda_time_smc         <index> -yes | -no
bounda_time_smc_units   <index> <factor_time> <factor_length>
bounda_time_smc_offset  <index> <time_offset>
```

- `<index>` is the boundary index. It selects the `bounda_dof` / `bounda_unknown` record that is driven, and it also names the file: index 10 reads `10.smc` from the working directory.
- With `-yes` the program reads the file. With `-no`, or any value other than `-yes`, the record is ignored and the boundary is treated as if no SMC record were given.
- `bounda_time_smc_units` is read only when the switch is `-yes`; without it the run stops with `Error detected for data item : bounda_time_smc_units` and the boundary index. Both factors must be positive.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; also the name of the file without the extension. |
| switch | `-yes` reads `<index>.smc`; `-no` ignores the record. |
| `factor_time` | Factor that converts the time of the file to the time unit of the model. |
| `factor_length` | Factor that converts the length unit of the file to the length unit of the model. |
| `time_offset` | Time in the model at which sample 0 of the file starts. Default 0. |

### Conversion of the samples

Sample `k` of the file is placed at

```text
time = time_offset + k / ( samples_per_second * factor_time )
```

and its value is multiplied as follows, where `ft` is `factor_time` and `fl` is `factor_length`:

| Data of the file | Multiplier of a sample |
|---|---|
| acceleration | `ft*ft / fl` |
| velocity | `ft / fl` |
| displacement | `1 / fl` |

For a file in centimetres and seconds and a model in metres and hours the units record is `3600. 100.`.

## Example

The model below has its switch at `-no`: it runs without an SMC file and the base keeps the value 0. Change the last switch to `-yes` and put the file in the working directory to read it.

```tochnog
echo -no
number_of_space_dimensions 1
materi_acceleration
materi_velocity
materi_displacement
end_initia
inertia_apply -yes
node 1 0
node 2 1
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.0
group_truss_elasti_young 0 1.0
group_truss_density 0 2.0
bounda_dof 41 1 -accx
bounda_time_smc 41 -no
bounda_time_smc_units 41 1. 1.
control_timestep 10 1.e-2 0.05
end_data
```

The `.dbs` file of this run shows `node_dof  1  0 0 0` and `node_dof  2  0 0 0`: with `-no` no value is imposed. For a run that reads the file, the records are:

```
bounda_dof 41 1 -accx
bounda_time_smc 41 -yes
bounda_time_smc_units 41 1. 1.
```

With the file `41.smc` of the suite (a file of 2 samples per second, constant acceleration 1.234 in free format) the node 1 reaches `disx` 61.7617 at time 10.

## Notes

### The file

- The file starts with 11 text lines. The first one must name the data: a line containing `ACCELEROGRAM`, `VELOCITY` or `DISPLACEMENT`. Any other content stops the run with `Error, dof format SMC file.`
- After the text lines come 48 integers and then 50 reals in free format. The 16th integer is the number of header comment lines, and the 2nd real is the number of samples per second. A negative comment count or a rate that is not positive stops the run with `Error: the SMC file has no valid number of comment lines or samples per second; file <name>`.
- After that header block come the comment lines and then the samples up to the end of the file. The sample count of the integer header is not used.
- The samples may be separated by white space or glued in fields of 10 columns (`-3.1556E+0-5.6333E+0`). A word of more than 10 columns is cut at the columns 10, 20, ... of the line, so a packed line without spaces is read sample by sample. A piece that is not a complete number stops the run with `Error: the SMC file holds a sample that is not a number; file <name>`, and fewer than two samples stop it with `Error: the SMC file holds less than two samples; file <name>`.
- A missing file stops the run with `Error opening : <index>.smc`.

### The dofs of the record

- Every dof named by the `bounda_dof` / `bounda_unknown` record of the same index must belong to the data of the file: an acceleration file needs `-accx`, `-accy` or `-accz` of an `materi_acceleration` model, a velocity file the velocity dofs, and so on. A mismatch prints `Error, the SMC file is for type: <type>`, `The BOUNDA_DOF is for: <type>` and `That is not consistent.` and stops the run.
- The interpolation is linear between the two samples that surround the current time. Above the time of the last sample and below the time of the first one the record prescribes nothing: those dofs are free.
- When the same index also has a `bounda_time` record, the SMC file is used and the table is not.

### Relation to the other records

- The record sets the boundary load in the same place as the other load records, so the modifiers that act on the load still apply: [bounda_time_on_off](bounda_time_on_off.md), [bounda_time_until_data](bounda_time_until_data.md) and [bounda_time_until_force](bounda_time_until_force.md).
- The records that scale or shift the `bounda_time` table, [bounda_time_units](bounda_time_units.md), [bounda_time_factor](bounda_time_factor.md), [bounda_time_increment](bounda_time_increment.md) and [bounda_time_offset](bounda_time_offset.md), have no effect on an SMC file. The units and the time shift of the file are `bounda_time_smc_units` and `bounda_time_smc_offset`.
- [bounda_baseline_correction](bounda_baseline_correction.md) applies the polynomial correction to the whole SMC signal, not only to the two samples around the current time.

## Differences with the Professional version

- With a file of packed 10-column samples and LF line ends the Professional binary inserts a zero sample after each line of 80 columns; with CRLF line ends it does not. This program reads the samples of the file the same way for both line ends (row `SMC-GLUED-LINE-END` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_baseline_correction](bounda_baseline_correction.md)
- [bounda_time_units](bounda_time_units.md)
- [materi_acceleration](materi_acceleration.md)
- [control_timestep](control_timestep.md)
