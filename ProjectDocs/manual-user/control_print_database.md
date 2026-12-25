# control_print_database

`control_print_database` writes the model database during a control step.

**Status:** complete

## Description
Use it for restart data or for a complete snapshot of the current state. The switch selects the file name and whether earlier control records are removed for a restart snapshot.

## Syntax
```
control_print_database <control_index> <-yes|-no|-separate_index|-separate_sequential|-restart>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index at which the snapshot is written. |
| `-yes` | Write `<base><control_index>.dbs`. |
| `-no` | Do not write a snapshot. |
| `-separate_index` | Write `<base>_<control_index>.dbs`, replacing it on each print at that index. |
| `-separate_sequential` | Write `<base>_<sequence, four digits>.dbs`. |
| `-restart` | Remove control records up to the current index and write `<base><control_index>.dbs`. |

## Example
Two snapshots are written, one for each control index. Inspect `example1_0.dbs` and `example1_12.dbs` after running the example as `example1.dat`.
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  1.
bounda_dof 10  1 -velx
bounda_dof 20  2 -velx
bounda_time 20  1.
control_timestep 0  0.5 1.
control_timestep 12  0.5 1.
control_print_database 0  -separate_index
control_print_database 12  -separate_index
end_data
```

## Output
The snapshot contains initialization records, external records, and post-calculation labels. The normal end-of-run database `<base>.dbs` is controlled separately by `print_database_calculation`.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. Dispatch occurs in `top.cc`; database and restart output are implemented in `print_db.cc` `print_database()` and `print_rs.cc` `print_restart()`.

## Differences with the Professional version
`-yes` is a GNU extension tracked as [PRINT-DATABASE-YES](../DIVERGENCES-PROFESSIONAL.md). `-restart` is a GNU extension tracked as [PRINT-DATABASE-RESTART](../DIVERGENCES-PROFESSIONAL.md).
