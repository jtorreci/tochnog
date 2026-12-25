# group_groundflow_expansion

Stores a thermal expansion coefficient per element group; the value is not consumed yet.

**Status:** partial: the record is parsed and stored, but no calculation routine reads it

## Description
Stores one thermal expansion coefficient for the elements of an element group. The record is registered and parsed, and the value is kept in the database, but no element, material or post-processing routine reads it. Adding this record to an input file therefore does not change any result in the current program. Consumption is reserved for the coupled thermo-groundflow analysis.

`group_type` must exist at the same group index. The input check requires no unknown for this record.

## Syntax
```
group_groundflow_expansion <element_group> <alpha>
```
`<element_group>` is the element-group index. `<alpha>` is the stored expansion coefficient (double precision).

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `alpha` | Double-precision thermal expansion coefficient. Default none; the value is stored only and has no effect on the calculation. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow
group_groundflow_capacity 0 1
group_groundflow_permeability 0 1 1
group_groundflow_expansion 0 1.e-5
geometry_line 1 0 0 0 1 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_time 0 0 0 1 0
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The input parses and runs; the expansion coefficient `1.e-5` is stored but does not alter the pressure solution.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of length one in class `GROUNDFLOW`, with `group_type` required at the same index. No reading routine exists in the source; the record is parse-only and its consumption is pending.

## Differences with the Professional version
None known.
