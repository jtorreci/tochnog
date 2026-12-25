# bounda_dof

Prescribes the value of a primary dof, such as a velocity, a displacement, a temperature or a pressure, on a set of nodes.

**Status:** complete

## Description

`bounda_dof` is the record that fixes degrees of freedom (a Dirichlet condition): the nodes it selects get the values you prescribe, and how those values change in time is given by a `bounda_time`, `bounda_sine` or other load record with the same boundary index. The dofs are named by their labels: `-velx`, `-vely`, `-velz`, `-temp`, `-pres`, `-disx`, `-accx`, ...

`bounda_unknown` is the older GNU spelling of the same record. Both names are read by the same code and a boundary can be written in either; if both exist at one index, the `bounda_dof` record is used. At a given boundary index you prescribe either the values (`bounda_dof` / `bounda_unknown`) or a nodal force (`bounda_force`): when both records exist at one index, the prescribed-value record is applied and the force is ignored.

The record also accepts three special dof tokens: `-veln` for a frictionless plane, `-topres` for a total pore pressure, and `-rotation_x_axis`, `-rotation_y_axis`, `-rotation_z_axis` for a prescribed rotation; they are described in Notes.

## Syntax

```
bounda_dof <index> <node selection> <dof_0> <dof_1> ...
bounda_time <index> <time_0> <load_0> <time_1> <load_1> ...
```

`index` is the boundary index; the load record with the same index supplies the values over time. The node selection is one of:

- a plain list of node numbers: `bounda_dof 1 4 5 6 -velx`;
- a `-ra ... -ra` range: `-ra 1 4 7 -ra` is the list of the three nodes 1, 4 and 7, and `-ra -from 1 -to 9 -step 2 -ra` is the range 1, 3, 5, 7, 9. `-ra a b -ra` is a list of the numbers `a` and `b`, never the range from `a` to `b`; write ranges with `-from` and `-to` (see [ranges](ranges.md));
- `-all`: every node of the mesh;
- `-node_set`: every node that has a `node_set` record;
- a geometry entity, that is any record of the geometry class: for example `-geometry_line 1`, `-geometry_point 2` or `-geometry_set 3`. The nodes on the entity get the prescribed values, multiplied by the weighting factor of the geometry (1 unless a `geometry_bounda_factor` record of that entity gives another one).

At least one dof label must follow the node selection.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; it is also the index of the load record (`bounda_time`, `bounda_sine`, ...). |
| node selection | Nodes that get the prescribed values. |
| `dof_i` | Primary dof to prescribe, for example `-velx`, `-vely`, `-velz`, `-temp`, `-pres`, `-disx`, `-accx`, or one of the special tokens `-veln`, `-topres`, `-rotation_x_axis`, `-rotation_y_axis`, `-rotation_z_axis`. |

## Example

A 2 x 2 mesh of `-quad4` elements: the left edge is fixed in x with a `-ra` list, the bottom edge in y with a `-from`/`-to` range, and the right edge moves with `-velx` = 1. The target checks that node 3 reaches a displacement of 1 in x.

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
node 4 0 1
node 5 1 1
node 6 2 1
node 7 0 2
node 8 1 2
node 9 2 2
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 4 7 -ra -velx
bounda_dof 1 -ra -from 1 -to 3 -ra -vely
bounda_dof 2 -ra 3 6 9 -ra -velx
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 1
control_timestep 0 1 1
target_item 0 -node_dof 3 -disx
target_value 0 1.0 1.e-6
end_data
```

Look at `node_dof  3  1 0 1 0 ...` in the `.dbs` file: node 3, on the bottom-right corner, has a velocity of 1 in x, no velocity in y, and has moved 1 in x, as its two records prescribe. The left edge keeps `-velx` = 0, the bottom edge keeps `-vely` = 0 and the right edge moves with `-velx` = 1; the run ends with `CPU time` and no error.

## Output

The prescribed values are written to `node_dof` of the `.dbs` database, and a target can read them, for example `target_item 0 -node_dof 3 -disx`. The boundary index that bounds each principal dof of a node is written to [node_bounded_index](node_bounded_index.md).

## Notes

`BOUNDA_DOF` is defined as a variable-length integer record in `db_records.cc`. `bounda()` in `bounda.cc` reads the node selection and dof labels; its `-veln` case is imposed by `bounda_veln_mpc()` in the same file.

### Load in time

- The load record of the same index gives the value at each step: `bounda_time` (a table of time and load pairs, or a single constant value), `bounda_sine`, `bounda_time_smc` or `bounda_time_file`. Without any of them the prescribed value is 0.
- The value of the load is multiplied by the selection factor (the geometry factor, and [bounda_factor](bounda_factor.md) or [bounda_factor_parabolic_x](bounda_factor_parabolic_x.md) if present). How the table is scaled and shifted is set by `bounda_time_factor`, `bounda_time_offset`, `bounda_time_units`, `bounda_time_increment`, `bounda_time_on_off` and `bounda_time_until_data`.
- A `bounda_unknown`/`bounda_dof` record without a load record prescribes the value 0, which is the ordinary way to hold a dof.

### Several records on the same node

The records are applied in ascending boundary index. When two prescribed-value records act on the same dof of a node, the record with the higher index is applied last and its value is the one that remains. Different dofs of the same node can be prescribed by different records.

### Prescribing a displacement or an acceleration

- A displacement dof (`-disx`, ...) is accepted: the dof is set to the prescribed value and the matching velocity dof is set to `(new - old)/time step`, bounded in the same way.
- An acceleration dof (`-accx`, `-accy`, `-accz`) prescribes the velocity bound `v_new = v_old + a*time step`, so the acceleration integrates into velocity and displacement. The acceleration dof itself derives to the prescribed value; see [materi_acceleration](materi_acceleration.md). A [bounda_baseline_correction](bounda_baseline_correction.md) record corrects a drifting acceleration signal.
- A radial or cylindrical frame for a velocity is set by [bounda_dof_radial](bounda_dof_radial.md) and [bounda_dof_cylindrical](bounda_dof_cylindrical.md), and a sliding plane by [bounda_normal](bounda_normal.md).

### Zero normal velocity: `-veln`

For velocity dofs, `-veln` prescribes that the selected nodes do not move in the direction normal to a plane (a frictionless wall: the normal velocity is zero and the tangential velocity stays free):

```
bounda_dof 2 -geometry_set 1 -veln
```

The normal direction comes from:

- the geometry entity through which the nodes are selected; for a `geometry_set`, each node takes the normal of the first entity of the set that contains it;
- a `bounda_normal` record of the same index, which is required whenever the nodes are selected in any other way (a node range, a plain node list, `-all` or `-node_set`). Without a geometry entity and without a non-zero `bounda_normal` the run stops with `Error: -veln in bounda record : <index>` / `requires a geometry entity or a bounda_normal.`

The load of the record is not used. Internally the condition is imposed with generated multi point constraint records (`mpc_node_number`, `mpc_node_factor` in [mpc_node_number](mpc_node_number.md), marked `mpc_from_bounda -yes`): on an axis-aligned wall the normal dof is bounded to zero, and on an oblique wall the velocity is tied along the wall. The model must have `materi_velocity` initialized.

### Total pore pressure: `-topres`

In a groundflow model (`groundflow_pressure` initialized) the dof `-pres` is the hydraulic head in pressure units, `pres = p_total + rho*g_vert*z`, with `g_vert` the signed vertical gravity component and `z` the vertical coordinate. A prescribed `-pres` value is that head. To prescribe directly the TOTAL pore pressure `p_total` (the pore pressure of the mechanical effective-stress split), use `-topres` (`-tpres` is accepted as the spelling of the same token):

```
bounda_dof 10 -geometry_line 10 -topres
bounda_time 10 -20.
```

The load is converted per node to the dof value the groundflow machinery needs:

- a [groundflow_phreatic_level](groundflow_phreatic_level.md) (or `groundflow_phreatic_level_multiple`) level covering the node: the head keeps the load, `pres = load`, and the total pressure follows `p_total = pres - rho*g_vert*z`;
- a [post_calcul_static_pressure_height](post_calcul_static_pressure_height.md) region covering the node, or no level at all: `pres = load + rho*g_vert*z`, so that `p_total = load`.

`groundflow_addtopressure`, when present, is subtracted in every case. The `-topres` token needs the `groundflow_pressure` dof; the Professional manual calls the same token `-total_pressure`, which this program does not accept.

### Rotation: `-rotation_x_axis`, `-rotation_y_axis`, `-rotation_z_axis`

As the last entry of the record, one of these three tokens prescribes a rotation of the selected nodes about the named coordinate axis through the coordinate origin. The load of the `bounda_time` table is the angular velocity in degrees per unit time; the node is rotated by `load*time step` degrees in every step and its velocity is set to the displacement of that rotation divided by the time step:

```
bounda_dof 1 6 -rotation_z_axis
bounda_time 1 0. 90. 1. 90.
```

A node of the example at `(2, 1)` with a step of 1 is moved to `(-1, 2)` and gets the velocity `(-3, 1)`. The rotation is about the origin, so a node that must turn about another point needs a translation first. Cannot be used without `materi_velocity`.

### Node selection and input errors

- `-ra` blocks and `-from`/`-to`/`-step` are read by the range reader; a `-from` larger than a `-to`, or a `-step` of zero or less, is an input error (see [ranges](ranges.md)).
- A dof label that is not a known dof stops the run with `Error detected for data item : bounda_unknown` and the record index, also when the input wrote `bounda_dof`.
- `-element_group` and `-element_geometry`, which the Professional manual offers as node selectors, are not selectors here: no node is selected and no error is reported. Select the nodes with `-ra`, `-node_set`, a geometry entity or a node list.
- In a 2D beam model the tokens `-rotx` and `-roty` are accepted and skipped: they name no dof there and impose no condition.
- With `group_time` groups, the nodes of elements that are not alive stay at rest unless `global_node_dof_empty -no` is set; see [group_time](group_time.md).

## Differences with the Professional version

- Input dialect: `bounda_unknown` is accepted as the older GNU spelling of this record, and `-tpres` as a spelling of `-topres`; the Professional accepts only the Professional spellings (row `DIALECT`).
- A decimal point in an integer value outside a `-ra` range (`bounda_dof 0 9.0 -velx`) is read with `atoi` here, while inside a range it is an input error (row `INT-DOT`).
- The total pore pressure token is `-topres`; the spelling `-total_pressure` of the Professional manual is refused with an error. No row in the divergence table.
- The Professional manual offers `-element_group` and `-element_geometry` as node selectors; here they select no node (see Notes). No row in the divergence table.

## See also

- [ranges](ranges.md)
- [bounda_normal](bounda_normal.md)
- [bounda_dof_radial](bounda_dof_radial.md)
- [bounda_dof_cylindrical](bounda_dof_cylindrical.md)
- [bounda_factor](bounda_factor.md)
- [bounda_sine](bounda_sine.md)
- [bounda_constant](bounda_constant.md)
- [bounda_alternate](bounda_alternate.md)
- [bounda_geometry_method](bounda_geometry_method.md)
- [bounda_baseline_correction](bounda_baseline_correction.md)
- [bounda_time_smc](bounda_time_smc.md)
- [node_bounded_index](node_bounded_index.md)
- [control_timestep](control_timestep.md)
- [conventions](conventions.md)
