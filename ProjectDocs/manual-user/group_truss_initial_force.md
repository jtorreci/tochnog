# group_truss_initial_force

Gives the trusses of an element group an initial axial force.

**Status:** complete

## Description

`group_truss_initial_force` sets the axial force of a truss when the element starts its life. If the element has no stored force yet, the force at the start of the step is this value instead of zero; later steps continue from the stored `element_truss_force` and add the elastic increment. A positive value is tension.

The record does not create an initial elastic strain. The output `element_truss_strain` is computed from the change of length, so a stationary truss with an initial force has strain 0.

The record is defined in `db_records.cc` (`GROUP_TRUSS_INITIAL_FORCE`) with item type `DOUBLE_PRECISION`, length 1, data class `TRUSS`, required record `GROUP_TYPE`, and one value per element group. It is read in `truss.cc` by `truss()`.

## Syntax

```
group_truss_initial_force <index> <initial_force>
```

`index` is the truss element group and `initial_force` is the axial force at the start of the element life.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Truss element group number. |
| `initial_force` | DOUBLE, axial force (force units, tension positive). Default 0 when the record is absent. |

## Example

A unit truss with both ends fixed and `group_truss_initial_force 0 1.`. The stored `element_truss_force` stays 1 and the strain stays 0.

```tochnog
(
A truss with an initial axial force and both ends fixed.
)
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
end_initia
node 1 0.
node 2 1.
element 1 -truss 1 2
group_type 0 -truss
group_truss_memory 0 -total_linear
group_truss_area 0 1.
group_truss_elasti_young 0 1.
group_truss_initial_force 0 1.
bounda_dof 0 -ra 1 2 -ra -velx
bounda_time 0 0.
control_timestep 0 1. 1.
target_item 0 -element_truss_force 1 0
target_value 0 1. 1.e-8
end_data
```

## Notes

The initial force is used only in the step in which the element starts: when `ELEMENT_TRUSS_FORCE` is not active for the element, `truss()` sets the old force from `group_truss_initial_force`. When `group_truss_elasti_elongation_force_diagram` is present it replaces the elastic force and the initial force is ignored.

## Differences with the Professional version

No known differences.

## See also

- [group_truss_memory](group_truss_memory.md)
- [group_truss_elasti_elongation_force_diagram](group_truss_elasti_elongation_force_diagram.md)
- [element_truss_strain](element_truss_strain.md)
