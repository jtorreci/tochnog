# names_2026_aliases

Maps the record names of the 2026 Professional manual onto the GNU record names.

**Status:** complete

## Description

The Professional manual of 2026 uses other names for some records. The program accepts those names and stores the record under its GNU name, so the `.dbs` database and every record read use the GNU name. The two names of the initialization part are rewritten in `input.cc`; the data-part names are mapped in `db_number()` in `database.cc`.

| 2026 name | GNU record | Input part |
|---|---|---|
| `materi_history_variable n` | `materi_history_variables` | initialization |
| `materi_strain_energy` | `materi_strainenergy` | initialization |
| `control_print_dof_line_node_type` | `control_print_dof_line_method` | data |
| `control_print_gmsh_node_type` | `control_print_gmsh_node_method` | data |
| `control_print_vtk_node_type` | `control_print_vtk_node_method` | data |
| `element_contact_spring_direction` | `element_contactspring_direction` | data |
| `element_interface_intpnt_strain_average` | `element_interface_strain_average` | data |
| `element_interface_intpnt_stress_average` | `element_interface_stress_average` | data |
| `post_node_rhside_ratio_dof_type` | `post_node_rhside_ratio_unknowntypes` | data |
| `group_materi_hyper_reduced_polynomial` | `group_materi_hyper_reducedpolynomial` | data |
| `group_materi_hyper_volumetric_simo_taylor` | `group_materi_hyper_volumetric_simotaylor` | data |
| `group_materi_umat index switch` | `group_user_umat` | data |
| `group_materi_umat_parameters index p0 p1 ...` | `group_user_data` | data |
| `control_mesh_delete_geometry_element_group` | `control_mesh_delete_geometry_elementgroup` | data |
| `geometry_triangle_eps_iso` | `geometry_triangle_epsiso` | data |
| `mesh_interface_triangle_coordinates` | `mesh_interface_triangle_coordinate` | data |
| `group_contact_spring_plasti_cohesion` | `group_contactspring_cohesion` | data |
| `group_contact_spring_plasti_friction_automatic` | `group_contactspring_friction_automatic` | data |
| `groundflow_phreatic_level_n nx ny` | `groundflow_phreaticlevel_n` | data |
| `groundflow_phreatic_bounda -yes/-no` | `groundflow_phreaticlevel_bounda` | data |

## Syntax

Each 2026 name is written in place of the GNU name with the same index and the same values. For example:

```
materi_history_variable 2
materi_strain_energy
control_print_vtk_node_type 0 -node_deformed_mesh
```

are stored as `materi_history_variables 2`, `materi_strainenergy` and `control_print_vtk_node_method 0 -node_deformed_mesh`.

## Parameters

None. Each alias takes the same index and values as the GNU record it names.

## Example

```tochnog
(
2026 Professional names of GNU records: materi_strain_energy and
materi_history_variable in the initialization part, and
control_print_dof_line_node_type in the data part.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
materi_strain_energy
materi_history_variable 2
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
control_timestep 0 0.1 0.5
control_print_dof_line_node_type 0 -node_start_refined
check_combination -no
end_data
```

The `.dbs` file stores the records under their GNU names `materi_strainenergy`, `materi_history_variables` and `control_print_dof_line_method`.

## Notes

- The `.dbs` database stores the GNU names, not the 2026 names.
- `group_materi_umat_parameters` and the GNU `group_user_data` are one record: the GNU umat takes its properties from it, and the GNU user routines `user_sigma` and `user_plasti` also read it. If an input gives both for the same group, the last one wins.

## Differences with the Professional version

- The GNU accepts the plural spelling `mesh_interface_triangle_coordinates` as an alias. The Professional rejects it and accepts only the singular `mesh_interface_triangle_coordinate`. Id: `INTERFACE-TRIANGLE-PLURAL`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [groundflow_phreatic_level](groundflow_phreatic_level.md)
- [materi_history_variable](materi_history_variable.md)
- [materi_strain_energy](materi_strain_energy.md)
- [control_print_dof_line_node_type](control_print_dof_line_node_type.md)
- [control_print_vtk_node_type](control_print_vtk_node_type.md)

## History

- The alias names of the 2026 Professional manual were added to the parser (`F5`, 2026-11-08).
