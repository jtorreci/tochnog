# bounda_dof

Prescribes Dirichlet values to the primary dofs of selected nodes; it is the Professional name of `bounda_unknown`.

**Status:** Professional alias

## Description

`bounda_dof` prescribes values (a Dirichlet boundary condition) to the
primary degrees of freedom (`-velx`, `-vely`, `-velz`, `-temp`, `-pres`, ...)
of the nodes selected by its node selector. The value of each prescribed dof
over time comes from a matching `bounda_time` record with the same boundary
index.

`bounda_dof` and `bounda_unknown` are two names of the same mechanism in
Tochnog GNU; both are read the same way. For a given boundary index use
either the Dirichlet record (`bounda_dof` or `bounda_unknown`) or
`bounda_force` (Neumann, prescribed forces), never both.

Two special dof tokens are available in the record list: `-topres` prescribes
the total pore pressure of a groundflow model, and `-veln` prescribes zero
velocity normal to a plane (a frictionless wall); see "Notes".

## Syntax

```
bounda_dof <index> <node selection> <dof_0> <dof_1> ...
bounda_time <index> <time_0> <value_0> <time_1> <value_1> ...
```

The node selection is one of:

- a plain list of node numbers: `bounda_dof 1 1 4 7 -velx`;
- a `-ra ... -ra` list or range: `-ra 1 4 7 -ra` selects the three nodes
  1, 4 and 7, and `-ra -from 1 -to 9 -step 2 -ra` selects the range
  1, 3, 5, 7, 9. Note that `-ra a b -ra` is a list of the numbers `a` and
  `b`, never the range from `a` to `b`; spell consecutive numbers with
  `-from`/`-to` (see [ranges](ranges.md));
- `-all`: every node of the mesh;
- a geometry entity: `-geometry_line <n>`, `-geometry_point <n>`,
  `-geometry_set <n>` (any record of the geometry class): every node lying
  on that entity, with the entity's weighting factor.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; must match the index of the `bounda_time` record. |
| node selection | Nodes to apply the boundary to: a node list, `-ra ... -ra`, `-all` or a geometry entity. |
| `dof_0 ...` | Primary dofs to prescribe, for example `-velx`, `-vely`, `-velz`, `-temp`, `-pres`, `-topres`, `-veln`. |

## Example

A 2 x 2 mesh of `-quad4` elements stretched along x: the left edge is fixed
with a `-ra` list, the bottom edge with a `-from`/`-to` range, and the right
edge moves with `-velx` = 1:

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

The left edge keeps `-velx` = 0 (nodes 1 4 7), the bottom edge keeps
`-vely` = 0 (nodes 1 2 3) and the right edge moves with `-velx` = 1 (nodes
3 6 9). The target checks that node 3 reaches `-disx` = 1; the run ends with
`CPU time` and no error.

## Notes

### Prescribing the total pore pressure: `-topres`

In a groundflow model (`groundflow_pressure` initialized), the dof `-pres`
is the hydraulic head in pressure units solved by the storage equation,
`pres = p_total + rho*g_vert*z`, where `g_vert` is the signed vertical
gravity component (for example -10) and `z` the vertical coordinate. A
prescribed `bounda_dof ... -pres` value is that head. To prescribe directly
the TOTAL pore pressure `p_total` (the pore pressure of the mechanical
effective-stress split), use `-topres` (manual Professional 2.4.1; the
spelling `-tpres` is accepted as an alias):

```
bounda_dof 10 -geometry_line 10 -topres
bounda_time 10 -20.
```

The value of `bounda_time` (the load) is converted per node to the dof value
the groundflow machinery needs:

- a `groundflow_phreaticlevel` (or `groundflow_phreatic_level_multiple`)
  level covering the node: the head keeps the load, `pres = load`; the total
  pressure then follows `p_total = pres - rho*g_vert*z`.
- a `post_calcul_static_pressure_height` region covering the node, or no
  level at all: `pres = load + rho*g_vert*z`, so that `p_total = load`.

`groundflow_addtopressure`, when present, is subtracted in every case.

### Zero velocity normal to a plane: `-veln`

For velocity dofs, `-veln` prescribes that the selected nodes do not move in
the direction normal to a plane (frictionless wall: the normal velocity is
zero, the tangential velocity stays free; manual Professional 6.22):

```
bounda_dof 2 -geometry_set 1 -veln
```

The normal direction comes from:

- the geometry entity through which the nodes are selected; for a
  `geometry_set`, each node takes the normal of the first entity of the set
  that contains it;
- a `bounda_normal <index> ...` record of the same index when the nodes are
  selected through a node range.

The model must have `materi_velocity` initialized (`-veln` acts on the
velocity dofs). The `bounda_time` of the record is not used. Internally the
condition is imposed with generated multi point constraint records
(`mpc_node_number` / `mpc_node_factor`, marked `mpc_from_bounda -yes`): on
an axis-aligned wall the normal dof is bounded to zero, and on an oblique
wall the velocity is tied along the wall.

## Differences with the Professional version

No known differences. The GNU also accepts `bounda_unknown` and `-tpres` as
alternative spellings of the same records.

## See also

- [ranges](ranges.md)
- [bounda_normal](bounda_normal.md)
- [control_timestep](control_timestep.md)
