# force_edge_volume_aliases

The Professional names `force_edge_*` and `force_volume_*` are accepted as aliases of the records `force_element_edge_*` and `force_element_volume_*`.

**Status:** Professional alias

## Description

The input parser translates a keyword that starts with `force_edge` into `force_element_edge` and a keyword that starts with `force_volume` into `force_element_volume`, in `db_number()` in `database.cc`. The translation runs for the keyword itself and for the end of the values of a variable-length record, so an input file written with the Professional names runs unchanged and the database file shows the names of this program.

The translated names are the complete edge-load and volume-load families:

| Professional name | Record of this program |
|---|---|
| `force_edge` | `force_element_edge` (fixed-direction edge load) |
| `force_edge_normal` | `force_element_edge_normal` (edge pressure along the outward normal) |
| `force_edge_water` | `force_element_edge_water` (hydrostatic pressure below a phreatic level) |
| `force_edge_projected` | `force_element_edge_projected` (projected ground stress, see [force_edge_projected](force_edge_projected.md)) |
| `force_volume` | `force_element_volume` (body force per unit volume) |

Every companion record of these families follows the same rule, for example `force_edge_factor` is `force_element_edge_factor` and `force_volume_element_group` is `force_element_volume_element_group`. The definitions are in `db_records.cc`.

## Syntax

```
force_edge          <index> <f_x> <f_y> [<f_z>]
force_edge_normal   <index> <pressure>
force_edge_water    <index> -yes
force_edge_water    <index> <rho> <g> <dir_x> [<dir_y> <dir_z>]
force_volume        <index> <f_x> <f_y> [<f_z>]
```

- `force_edge` has a variable length: one value per space direction, or the legacy layout with one value per principal unknown of the model (at least one value and at most as many as there are principal unknowns). The value of the k-th principal unknown is applied to that unknown, so a shorter record leaves the higher principal unknowns unloaded; in a coupled velocity-pressure model the third value is the pore pressure load and a two-value record loads the velocity only.
- `force_edge_normal` has one value, the pressure per unit area, applied along the outward normal of the loaded side.
- `force_edge_water` accepts the Professional switch `-yes`, which computes the hydrostatic pressure as `rho * g * depth` with `groundflow_density` (default 1) and the vertical component of `force_gravity`, and the legacy layout `rho g dir_x [dir_y dir_z]`.
- `force_volume` has one value per principal unknown of the model, in the order of the principal unknowns.
- Every record of the edge families needs its `..._geometry` record, which selects the loaded sides: a side is loaded when all its nodes lie in the geometry, or in the node list given as a positive first value. `force_volume_geometry` is optional; without it every element gets the body force.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the load. Every companion record uses the same index. |
| `f_x`, `f_y`, `f_z` | Load per space direction, or per principal unknown for the edge and volume records. |
| `pressure` | Pressure per unit area of `force_edge_normal`. |
| `rho`, `g`, `dir_x`, `dir_y`, `dir_z` | Legacy water load: density, gravity magnitude and load direction. |
| `-yes` | Professional water load: the pressure is computed from the phreatic level, the density and the gravity. |

## Example

A unit square of one `-quad4` element, `E = 1000`, `nu = 0`, pressed on the left edge by the Professional name `force_edge` with the value 5 along x. The right edge is held in x and the bottom edge in y.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
geometry_line 1 0 0 0 1 1.e-6
bounda_dof 0 -ra 2 4 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
force_edge 0 5. 0.
force_edge_geometry 0 -geometry_line 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -5. 1.e-6
control_timestep 0 0.1 0.1
end_data
```

The `.dbs` file shows the translated names, `force_element_edge` and `force_element_edge_geometry`, and a uniform stress `sigxx = -5` in the `post_point_dof` line.

```
force_element_edge  0  5 0
force_element_edge_geometry  0  -geometry_line 1
post_point_dof  1  0.025 0 0.0025 0 -5 0 0 0 0 0
```

The body-force alias `force_volume` is translated in the same way: `force_volume 0 1. 0.` is read as `force_element_volume 0 1 0`.

## Notes

### Companion records of the families

All companion records have the same index as the main record and can only be used together with it (`check_combination` in `input.cc`; the option `check_combination -no` skips the test).

| Record (GNU name) | Meaning | Families |
|---|---|---|
| `..._geometry` | Geometry entity and index of the loaded sides, or a node list. | all |
| `..._element` | Element numbers that may be loaded. | all |
| `..._element_group` | Element groups that may be loaded. | all |
| `..._element_side` | Pairs of an element number and a 1-based local side number. | edges |
| `..._node` | Global node numbers; all nodes of a side must be listed. | edges |
| `..._element_node` | An element number followed by local node numbers (counted from 0). | edges |
| `..._node_factor` | An element number followed by a factor per local node (the first for local node 0). | `force_edge`, `_normal`, `_projected` |
| `..._factor` | Spatial polynomial factor. | all |
| `..._time` | Linear time factor. | all |
| `..._sine` | Harmonic time factor. | all except `force_edge_water` |
| `..._time_file` | Time factor read from the file `<index>.force`. | `force_edge` |

`force_edge_diagram` and `force_edge_multi_linear_factor_x` are additional records of the `force_edge` family; see [force_edge_diagram](force_edge_diagram.md) and [force_element_edge_multi_linear_factor_x](force_element_edge_multi_linear_factor_x.md).

### Factors and a moving mesh

- The edge loads are applied in `area()` in `area.cc`; the volume loads in `force_element_volume_set()` in `force.cc`, called from the element loop in `elem.cc`.
- `force_edge_factor` and `force_edge_normal_factor` are evaluated at the reference coordinates of the node (`node_start_refined`), so the distribution over the edge travels with the material when the mesh moves. When a node has no reference record, the current coordinates are used.
- `force_volume_factor` and `force_edge_projected_factor` are evaluated at the current coordinates.
- `force_edge_water` takes the water depth at the current coordinates, so the pressure on a sinking edge grows.
- `force_edge_water` needs a phreatic level at every node of a loaded side (`groundflow_phreaticleve`, also accepted as `groundflow_phreatic_level`, or a multiple phreatic level); when none is found the run stops with `Error: no valid phreatic level for FORCE_ELEMENT_EDGE_WATER`.
- The load direction of `force_edge` is the given direction: it does not turn with the material. `force_edge_normal` follows the current outward normal of the side, so it acts as a pressure. The point of application always moves with the material.

### Quadratic sides

A 3-node edge in 2D, the 9-node face of a `-hex27` and the quadratic prism faces are integrated consistently on the curved geometry: four Gauss points per direction (a 7-point Dunavant rule on the triangular end face of a prism). For `force_edge` this gives the nodal force `q` times the integral of the shape function over the side, so a curved side receives its whole load; for `force_edge_normal` it gives the consistent vector load `p` times the integral of the shape function times the normal. Linear sides keep the lumped scheme: equal nodal shares and the side length or area.

## Differences with the Professional version

- `force_edge_normal` on a curved quadratic side: this program applies the consistent vector load `p * integral(N_k n dA)`, whose resultant is exactly `p` times the projected area. The Professional multiplies the nodal weight by a nodal normal and overestimates the resultant on a curved side (row `C135-EDGE-NORMAL` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- `force_edge_water` on a moving edge: this program takes the water depth at the current coordinates, the Professional at the reference coordinates (row `WATER-EDGE-REFERENCE`).

## See also

- [force_edge_diagram](force_edge_diagram.md)
- [force_edge_projected](force_edge_projected.md)
- [force_element_edge_multi_linear_factor_x](force_element_edge_multi_linear_factor_x.md)
- [force_gravity_geometry](force_gravity_geometry.md)
- [sine_load_layout](sine_load_layout.md)
- [mesh](mesh.md)
