# control_print_database_method

`control_print_database_method` writes either a full database snapshot or database storage-size information.

**Status:** complete

## Description
Choose `-all` for a database file including external records. Choose a size method for a text report of record storage and the system-matrix size. Without this record, none of these outputs is produced by this route.

## Syntax
```
control_print_database_method <control_index> <-all|-sizetot|-size_tot_large>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index used in the output name `<base><control_index>.dbs`. |
| `-all` | Write the database, including external records. |
| `-sizetot` | Write the size of every record and the system matrix. `-size_tot` is accepted as an alias. |
| `-size_tot_large` | Report only records larger than 1 MB, followed by the matrix and total sizes. |

## Example
The example exercises all three methods at successive control indices.
```tochnog
echo -no
number_of_space_dimensions 2
derivatives
materi_velocity
materi_velocity_integrated
materi_displacement
materi_stress
end_initia

bounda_force  1  -geometry_line 1 -vely
bounda_time  0  0 0 100 0
bounda_time  1  0 1 100 1
bounda_unknown  0  -ra 1 2 -ra -velx -vely
control_print_database_method  20  -all
control_print_database_method  21  -sizetot
control_print_database_method  22  -size_tot_large
control_timestep  20  0.1 0.1
control_timestep  21  0.1 0.1
control_timestep  22  0.1 0.1
element  1  -quad4 1 2 3 4
element_group  1  0
geometry_line  1  0 1 1 1 1e-05
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total_linear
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
node_dof  1  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
end_data
```

## Output
`-all` writes database records. The size methods write `Size of ...` lines and a final `Total size is ...` line in the same `.dbs`-named text file.

## Notes
Any other method value is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The methods are dispatched by `top.cc` and implemented in `print_db.cc` `print_database()`.

## Differences with the Professional version
None known.
