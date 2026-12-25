# control_print_gmsh

`control_print_gmsh` writes the mesh and results of a control index in Gmsh 2.2 ASCII format.

**Status:** complete

## Description
The record exports the model as a Gmsh 2.2 ASCII `.msh` file that Gmsh and meshio-based programs can read. Put it in the data part with the control index of the `control_timestep` whose results you want to print. The writer writes the mesh once into a file and then appends the result blocks at later prints.

The main switch selects the file naming: a single `<base>.msh` file, one file per print, or one file per control index. Three companion records adjust the output: `control_print_gmsh_dummy` adds or suppresses the dummy point elements, `control_print_gmsh_element_data` selects `$ElementData` or `$ElementNodeData`, and `control_print_gmsh_node_method` selects the node coordinates. The global `print_gmsh_dummy` and `print_gmsh_node_type` provide the defaults of the dummy and node-method options; `print_gmsh_calculation -yes` appends the final state at the end of the run.

`<base>` is the data file name without `.dat`. Control prints are gated by the print-frequency records of the same index.

## Syntax
```
control_print_gmsh             <index>  <-yes|-separate|-separate_index|-separate_sequential|-no>
control_print_gmsh_dummy       <index>  <-yes|-no>
control_print_gmsh_element_data <index> <-yes|-no>
control_print_gmsh_node_method <index>  <-node|-node_start_refined|-node_deformed_mesh>
control_print_gmsh_node_type   <index>  <-node|-node_start_refined|-node_deformed_mesh>
print_gmsh_dummy   <-yes|-no>
print_gmsh_node_type  <-node|-node_start_refined|-node_deformed_mesh>
```
`<index>` is the control index of the record whose results print. The two `print_gmsh_*` records are the global defaults; a control record of the same meaning overrules them for its own index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the print. |
| main switch | `-yes` writes `<base>.msh` and appends at later prints. `-separate` acts as `-yes`. `-separate_index` writes `<base>_<index, 3 digits>.msh` (`%03d`), rewritten from the mesh at every print of that index. `-separate_sequential` writes a new `<base>_<counter, 4 digits>.msh` (`%04d`) per print, with one counter shared by all indices. `-no` writes nothing. Any other accepted value acts as `-yes`. |
| `control_print_gmsh_dummy` / `print_gmsh_dummy` | `-yes` (default) writes a dummy point element in every node; `-no` suppresses the dummy elements. Any other value acts as `-yes`. |
| `control_print_gmsh_element_data` | `-yes` (default) writes element blocks as `$ElementData` (one line per element). `-no` writes them as `$ElementNodeData`: the element id, the number of written element nodes, and the element value repeated for every node in Gmsh node order. |
| `control_print_gmsh_node_method` (alias `control_print_gmsh_node_type`) | Coordinates used in `$Nodes`: `-node` (default) uses the stored `node` coordinates; `-node_start_refined` uses the `node_start_refined` coordinates when the node has them and the stored coordinates otherwise; `-node_deformed_mesh` adds the displacement to the stored coordinates when `materi_displacement` is active and uses the stored coordinates otherwise. The control record overrules `print_gmsh_node_type`. |

## Example
The model is one `-quad4` element with a temperature and a uniaxial stress. `example1.msh` contains the four-node mesh, the dummy point elements and the result blocks.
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
control_print_gmsh 0  -yes
target_item 0  -node_dof 4 -sigxx
target_value 0  10. 1.e-6
target_item 1  -node_dof 4 -disx
target_value 1  0.01 1.e-8
target_item 2  -node_dof 4 -temp
target_value 2  1. 1.e-8
end_data
```

## Output
Every print starts with the comment block:
```
$Comments
tochnog gmsh file from calculation <data file>
$EndComments
```
When the file is created the mesh follows once:
- `$MeshFormat` with `2.2 0 8`.
- `$Nodes`: one line per active node with the Tochnog node number as id (gaps kept, no renumbering), and the three coordinates in `%.12e`; missing coordinates of a 1D or 2D model are written as `0.0`.
- `$Elements`: one line per written element `<id> <type> 2 <group> <group> <nodes>`, where `<group>` is the `element_group` value or 0 when absent. Element types are: bar2, truss, beam and truss_beam type 1; bar3 8; tria3 2; tria6 9; quad4 3; quad8 16; quad9 10; tet4 4; tet10 11; prism6 6; prism15 18; prism18 13; hex8 5; hex27 12. Other types, such as quad6, quad16 and bar4, are skipped. An interface element (its group has `group_interface`) is written as its side-1 entity: `-quad4` as a two-node line, `-quad6` as a three-node line, `-prism6` as a tria3, `-prism12` as a tria6, `-hex8` as a quad4 and `-hex18` as a quad9. When dummy elements are active, one point element of type 15 with the two tags `1234` and `1` is added in every active node with id `highest element number + node number`.
- `$PhysicalNames`: one `g g "group_g"` line for every group with a `group_type` record.

The result blocks follow. Each block header carries one string tag (the label in quotes), one real tag (the time in `%.12e`) and three integer tags: `step`, the number of components (1, 3 or 9) and the number of entities. `step` is the number of previous prints into the same file (0, 1, 2, ... for `<base>.msh`; 0 for the separate files). The blocks are, in order:

1. `node_bounda_dof_<dof>` (1 where the primary dof is bounded, else 0) for scalar principal dofs, or one `_x`/`_y`/`_z` block per component for vector principal dofs (3 components each, with 1 in that component where it is prescribed; `beam_rotation` always writes the three components); then `node_boundary` (1 on a mesh boundary node) when a `node_boundary` record exists or the mesh has side-bearing elements, `node_force_edge` (3 components: the sum of the `force_edge` values whose geometry or node list holds the node) when such records exist, and `node_force_gravity` (3 components: density times gravity averaged over the elements of the node) when `force_gravity` is present.
2. Element blocks: `element_beam_force_y`, `element_beam_force_z`, `element_beam_moment_x`, `element_beam_moment_y` and `element_beam_moment_z` (beams and truss-beams); `element_flux_temperature` (with `condif_temperature`, the mean over the integration points); `element_group`; then the interface views `element_interface_strain_n`, `element_interface_strain_t1` (and `element_interface_strain_t2` in 3D), `element_interface_strain_average_n`, `element_interface_strain_average_t1` (and `element_interface_strain_average_t2` in 3D), and the same four or six `element_interface_stress*` views, each with 3 components equal to the corresponding average component times the interface direction row; `element_truss_force` and `element_truss_strain` for trusses and truss-beams (the scalar value times the truss direction, 3 components).
3. `node_<dof>` for every dof: 1 component for scalars, 3 for vectors (the missing z component is 0 in 2D), and the full 3x3 tensor row by row for matrices.
4. `node_<principal dof>_rhside` for every principal dof.
5. `element_<dof>` for every dof whose `dof_element_dof` value is `-yes` (stresses, strains, kappa, damage, ...): the mean over the integration points, or the mean of the element node dofs when the element has no integration-point record.
6. `node_<unknown>_<operator>_<name>` for every `post_calcul` result, for example `node_groundflow_pressure_total_pressure_to_pres`; a `-privec` eigenvector is one 3-component block `node_<unknown>_privec_<x name>_<y name>_<z name>`, with the z value written as `0.0` in 2D.

With `print_gmsh_calculation -yes`, the final state is appended to `<base>.msh` at the end of the run, unless the last `-yes` print already holds that time (see [print_gmsh_calculation](print_gmsh_calculation.md)).

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_gmsh`, `control_print_gmsh_dummy`, `control_print_gmsh_element_data` and `control_print_gmsh_node_method` are `INTEGER` single values of class `CONTROL` with variable length; `print_gmsh_dummy` and `print_gmsh_node_type` are global records without index. `database.cc` `db_number()` accepts `control_print_gmsh_node_type` as an alias of `CONTROL_PRINT_GMSH_NODE_METHOD` and `print_gmsh_node_method` as an alias of `PRINT_GMSH_NODE_TYPE`. There is no global record for the element-data option.

`print_gm.cc` `print_gmsh()` reads all options with `print_option()` from `miscel.cc` (or directly for the element-data record) and writes the file. It is called from `top.cc` for a control print, gated by `control_print_frequency_allowed()`, and from `miscel.cc` `exit_tn()` for `print_gmsh_calculation`. The sequential file counter lives in `print_state.h`.

## Differences with the Professional version
- `C27-GMSH`: the layout follows the reference except four deliberate defects not copied: `node_<dof>_rhside` reads `node_rhside[ipuknwn]` for each principal dof when `derivatives` is active, quad8 is written in Gmsh node order, the 2D `node_bounda_dof_beam_rotation_z` flag is written, and `control_print_gmsh_element_data -no` writes one value set per element node in Gmsh node order (see `C27-GMSH` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- `C168-GMSH-VIEWS`: the `node_bounda_force` block is not written; the reference writes a block that stays zero (see `C168-GMSH-VIEWS` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- `C168-INTERFACE-VIEW-NODAL`: the non-average interface views repeat the average value times the interface direction; the reference reads its nodal interface records (see `C168-INTERFACE-VIEW-NODAL` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also
[control_print_gmsh_node_type](control_print_gmsh_node_type.md), [print_gmsh_dummy](print_gmsh_dummy.md), [print_gmsh_node_type](print_gmsh_node_type.md), [print_gmsh_calculation](print_gmsh_calculation.md), [control_print_frequency_timeinterval](control_print_frequency_timeinterval.md)

## History
Implemented 2026-08-12. The layout was aligned with the reference on 2026-11-25 (C27); interface elements as side 1, quadratic prisms, `node_force_edge` and the interface views were added on 2026-12-09 (C168).
