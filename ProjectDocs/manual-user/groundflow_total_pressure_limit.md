# groundflow_total_pressure_limit

Caps the calculated total pore pressure and treats soil at that cap as dry for the Darcy velocity.

**Status:** complete

## Description
Sets the largest total pore pressure that the program reports and applies to the soil skeleton. The total pressure follows from the hydraulic head dof and the water weight: `pres - density * g_vert * z`, where `g_vert` is the last component of `force_gravity`. At every node, prescribed nodes included, a higher value is cut to the limit. The `pres` dof itself is never changed. The capped nodal values feed the skeleton pore pressure, the `post_calcul` total-pressure output and the dry test below.

When the total pressure interpolated to an integration point from the capped nodal values reaches the limit, the groundflow velocity at that point is driven to zero instead of the permeability times the head gradient. With the default limit `0`, points at and above the phreatic level therefore get no Darcy velocity.

Tension is positive. A compressed point has a negative total pressure and passes through a limit of zero. Set a large value such as `1.e10` to keep positive total pressures and the velocity everywhere; set a negative value to cap total pressure below zero.

The cap is applied in `groundflow_phreatic_coord()`. The non-saturated van Genuchten law in `groundda.cc` builds its pore pressure directly from the head and is not capped by this record.

## Syntax
```
groundflow_total_pressure_limit <limit>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `limit` | Maximum calculated total pressure, double precision. Default `0` when the record is absent. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow -materi
group_groundflow_capacity 0 1
group_groundflow_permeability 0 0.1 0.1
group_materi_elasti_young 0 1
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 2 4 -ra -velx
bounda_dof 2 -ra 1 2 3 4 -ra -vely
bounda_dof 3 -ra 1 2 -ra -pres
bounda_time 0 0 -1 1 -1
bounda_time 1 0 1 1 1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
groundflow_consolidation_apply -yes
groundflow_total_pressure_limit 0.5
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
post_calcul -groundflow_pressure -total_pressure
control_timestep 0 1 1
options_processors 1
end_data
```
The free top nodes still solve `pres` while the total-pressure post-calculation output is capped at `0.5`. The velocity equation turns off only at integration points whose interpolated capped pressure reaches the limit.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of length one with no index, class `GROUNDFLOW`. `groundfl.cc` `groundflow_total_pressure_limit()` reads it and supplies the default `0`. `groundflow_phreatic_coord()` applies the cap; `groundflow()` interpolates the capped nodal values and switches the velocity equation to zero within a relative tolerance of `1.e-10` at the limit. The input check requires the `groundflow_pressure` unknown.

## Differences with the Professional version
None known. The dry rule of manual 2.4.3, which would skip the consolidation term when the limit is 0 and the pressure is 0, is deliberately not applied; the Professional does not apply it either. See [DRY-RULE](../DIVERGENCES-PROFESSIONAL.md).

## History
The limit and its default `0` were aligned with the Professional: the calculated total pressure is now capped at every node, the `pres` dof is left untouched, and the consolidation term is no longer switched off at zero pressure.
