# bounda_water

Prescribes the pore pressure dof from the height of the water column above the node.

**Status:** partial: the load of `bounda_time` is not used as a multiplication factor

## Description

With `bounda_water` the pore pressure dof of the selected nodes is not taken from the `bounda_time` value but computed from the water table: the pressure grows with the depth below the phreatic level, from the water density and the vertical component of gravity. It is used for a model whose phreatic level lies above the mesh or outside it, where the pore pressure along a boundary follows the water column instead of a written value.

The record acts on the `-pres` dof of a `groundflow_pressure` analysis. The `-pres` dof of this program is the hydraulic head in pressure units; the total pore pressure is `p_total = pres - rho*g_vert*z`. The record sets, for a node at the vertical coordinate `y`,

```text
p_total = sel * rho * g_vert * (water_level - y)
pres    = p_total + rho * g_vert * y
```

where `sel` is the selection factor of the node: 1 for a node list, a `-ra` range, `-all` or `-node_set`, and the weight of the geometry entity when the nodes are selected through a geometry. For a node selection `sel` is 1 and the two terms above give `pres = rho*g_vert*water_level`, the same head on every node; the total pressure of the node then follows the water column.

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_WATER` in `db_records.cc`.

## Syntax

```
bounda_water <index> <switch>
```

`index` is the boundary index of the record that prescribes `-pres`. The record definition requires a `bounda_unknown` record at that index; with `bounda_dof` the combination check in `input_check_required()` (`input.cc`) stops the run:

```
Error in data part
Data item : bounda_water
can only be used in combination with : bounda_unknown
```

`check_combination -no` in the data part switches that check off.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the record that prescribes the `-pres` dof. |
| switch | `-yes` computes the pressure from the water column; `-no` leaves the ordinary reading of the load record. Default `-no`. |

The computation reads these records from the database:

| Record | Use |
|---|---|
| `groundflow_density` | Density of the water; its first value. Without it the pressure is 0. |
| `force_gravity` | Gravity vector, through `force_gravity_calculate()` in `force.cc`; only its last component, the vertical one, is used. Without it the gravity is 0 and so is the pressure. |
| `groundflow_phreaticlevel` | Phreatic level; its first value. `groundflow_phreatic_level` is accepted as the same record. Without it the level is 0. |

## Example

A column of two `-quad4` elements from `y = 0` to `y = 2`, the phreatic level at `y = 1.5`, the water density 1000 and the vertical gravity -10. The two top nodes get their pore pressure from `bounda_water`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi -groundflow
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.2
group_materi_density 0 2.
group_groundflow_permeability 0 0.1 0.1
force_gravity 0. -10.
groundflow_density 1000.
groundflow_phreatic_level 1.5
bounda_dof 0 -ra 1 2 -ra -velx -vely
bounda_time 0 0.
bounda_unknown 1 -ra 3 4 -ra -pres
bounda_time 1 0.
bounda_water 1 -yes
control_timestep 0 1. 1.
end_data
```

The `.dbs` file shows the head of the top nodes: `node_dof  3  -3.76280597015 8.05029850746 -3.76280597015 8.05029850746 10597.9850746 -1567.83582089 0 11035.2238806 0 4326.64179104 -15000`. The last value of the node record is `-pres` = `1000*(-10)*1.5 = -15000`, the head of the water column at the level 1.5. The total pressure at `y = 1` is `-15000 - (-10000)*1 = -5000`. With `-no` the same run prescribes the table value 0 on those nodes.

## Output

The computed head is written to the `-pres` slot of `node_dof` of the `.dbs` database, for every node that the record selects. The water column of the interior nodes follows from the flow equation, not from this record.

## Notes

- The record acts only on the `-pres` dof. It reads the three records of the table above; a model that uses another level record, such as `groundflow_phreatic_level_multiple`, still gets its pressure from the first value of `groundflow_phreaticlevel` (0 when that record is absent).
- [bounda_constant](bounda_constant.md) takes precedence: with `bounda_constant -yes` the prescribed value of the previous step is kept instead of the water pressure.
- The `-topres` token of [bounda_dof](bounda_dof.md) converts a written total pore pressure to the dof value; `bounda_water` acts before that conversion and takes precedence when both are given.
- The atmospheric pressure `groundflow_pressure_atmospheric` ([groundflow_pressure_atmospheric](groundflow_pressure_atmospheric.md)) is not applied here: the pressure of `bounda_water` is not capped at it and that record is not read in this branch.
- The record is not applied when `-pres` is not a dof of the model. In the Professional manual the load record gives a multiplication factor for the water pressure; here the load of `bounda_time` is not read in this branch, so the table value of that index has no influence on the water pressure.

## Differences with the Professional version

- The Professional manual describes the record for the total pore pressure dof (`-total_pressure`) and states that `bounda_time` carries a multiplication factor of the static water pressure. In this program the record acts on the `-pres` dof, which is the head, and the load of `bounda_time` is not used: the pressure is the full water column of the node. No row in the divergence table.
- The water density is read from `groundflow_density` and the level from the first value of `groundflow_phreaticlevel`, without the interpolation of the level tables that the groundflow machinery uses. No row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_constant](bounda_constant.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
- [groundflow_pressure_atmospheric](groundflow_pressure_atmospheric.md)
