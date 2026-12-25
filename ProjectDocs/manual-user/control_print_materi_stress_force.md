# control_print_materi_stress_force

`control_print_materi_stress_force` appends the per-node section forces and moments of a `post_calcul -materi_stress -force` block to `materi_stress_force.<index>`.

**Status:** complete

## Description
The record writes the nodal force and moment results of the `post_calcul -materi_stress -force` family to the ASCII file `materi_stress_force.<index>`, where `<index>` is the control index of the print record. It is used to export the section resultants of a structure modeled with a single element through its thickness for external post-processing.

The single record value selects the method. `-all` writes every node. `-primary` skips nodes whose values are averaged results of `post_calcul_materi_stress_force_average`, which are the middle-plane nodes of quad9 and hex27 elements. Any value other than `-all` or `-primary` is an input error.

The printed items are computed by the section integration in `calcul_force.cc` `post_calcul_materi_stress_force()` and stored in `node_dof_calcul`. The print routine itself only reads those stored items. A `post_calcul` record without a complete `-force` item block produces no file and no error.

The file is opened in append mode, so each allowed print adds a comment header and one line per node to the same file. The file name uses the bare integer index, without zero padding.

## Syntax
```
control_print_materi_stress_force <index> <-all|-primary>
```
`<index>` is the control index of the print and the suffix of the output file name.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the print. |
| `-all` / `-primary` | Required method. `-all` writes all results; `-primary` omits the averaged quad9 and hex27 middle-plane nodes. Any other value is an error. |

## Example
A unit square quad4 with prescribed velocities and one `-force` post_calcul block. After the step, `materi_stress_force.300` holds the `-all` output and `materi_stress_force.301` the `-primary` output.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 0.01 100 0.01
bounda_unknown  0  -ra 1 2 -ra -vely
bounda_unknown  1  -ra 1 2 -ra -velx
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_materi_stress_force  300  -all
control_print_materi_stress_force  301  -primary
control_timestep  3  0.05 0.05
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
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
post_calcul   -materi_stress -force
post_calcul_materi_stress_force_element_group   0
post_calcul_materi_stress_force_reference_point   0.5 0.5
end_data
```

## Output
Each print appends a header made of `#` comment lines followed by one line per node. The first column is the node number in the compacted print version (zero-based), followed by the force and moment items in `post_calcul_names` order.

- In 2D the nine items are `norx_sig`, `nory_sig`, `nors_sig`, `shex_sig`, `shey_sig`, `shes_sig`, `momx_sig`, `momy_sig`, `moms_sig`.
- In 3D the sixteen items are `norx_sig`, `nory_sig`, `norz_sig`, `nors_sig`, `shex_sig`, `shey_sig`, `shez_sig`, `shes_sig`, `mom1x_sig`, `mom1y_sig`, `mom1z_sig`, `mom1s_sig`, `mom2x_sig`, `mom2y_sig`, `mom2z_sig`, `mom2s_sig`.

The `x`, `y` and `z` components are global plot components: the vector is drawn in the structure thickness direction. The `s` component is the physical size of the vector, which is the value usable for design.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_materi_stress_force` is a single `INTEGER` value of class `CONTROL`, with no required parent record.

`top.cc` `step_close()` calls `print_materi_stress_force.cc` `print_materi_stress_force( icontrol, method )` when the record is active at the control index. The routine requires an active `post_calcul` record at index 0 with a `-force` block of at least the full item count returned by `calcul_force.cc` `post_calcul_materi_stress_force_items()` (9 in 2D, 16 in 3D); otherwise it returns without writing. The values are read from `NODE_DOF_CALCUL` in a compacted `VERSION_PRINT` copy of the database.

## Differences with the Professional version
None known.

## See also
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md), [post_calcul_materi_stress_force_average](post_calcul_materi_stress_force_average.md)
