# group_truss_memory

Selects the kinematics of the truss elements in an element group.

**Status:** complete

## Description

`group_truss_memory` chooses how a truss computes its length change and its stiffness. With a linear value the axis and the stiffness stay in the initial geometry. With a nonlinear value the axis follows the current nodes and the iteration matrix gains a geometric stiffness along the truss.

Without the record, the default is `-total_linear` when `materi_displacement` is initialised and `-updated_linear` otherwise.

The record is defined in `db_records.cc` (`GROUP_TRUSS_MEMORY`) with item type `INTEGER`, length 1, data class `TRUSS`, required record `GROUP_TYPE`, and one value per element group. It is read in `truss.cc` by `truss()`.

## Syntax

```
group_truss_memory <index> <memory_type>
```

`index` is the truss element group. `memory_type` is one of `-updated_linear`, `-total_linear`, `-updated` or `-total`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Truss element group number. |
| `-updated_linear` | Geometrically linear: fixed initial axis, signed length projected on that axis, stiffness `EA/L0`. |
| `-total_linear` | Geometrically linear: same branch and stiffness `EA/L0` in `truss()`. |
| `-updated` | Geometrically nonlinear: the axis follows the current nodes; the increment stiffness is `EA/L` of the current length. |
| `-total` | Geometrically nonlinear in the reference configuration: the axis follows the current nodes and `N = N0 + EA (L - L0) / L0`, with stiffness `EA/L0`. |

## Example

A unit truss with `group_truss_memory 0 -total`, fixed at node 1 and pulled by a force 1 along its axis at node 2. Under the reference-length law `N = L - L0 = 1`, so node 2 reaches `disx = 1`.

```tochnog
(
A truss with the geometrically nonlinear -total memory.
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
group_truss_memory 0 -total
group_truss_area 0 1.
group_truss_elasti_young 0 1.
bounda_dof 1 1 -velx
bounda_time 1 0.
bounda_force 2 2 -velx
bounda_time 2 1.
control_timestep 10 1. 1.
target_item 0 -node_dof 2 -disx
target_value 0 1. 1.e-8
end_data
```

## Notes

An explicit record is checked against `materi_displacement` unless `check_error -no` is set:

- `-updated` or `-updated_linear` with `materi_displacement` initialised gives the error `group_truss_memory -updated or -updated_linear is not allowed when materi_displacement is initialised`;
- `-total` or `-total_linear` without `materi_displacement` gives the error `group_truss_memory -total or -total_linear needs materi_displacement to be initialised`.

For the nonlinear types `-updated` and `-total`, the iteration matrix holds the geometric stiffness `N/L (I - n n)` only when the axial force is positive (tension). A compression force is left out of the matrix; the force itself is not changed.

The linear types use the signed length projected on the initial axis, so an inverted truss keeps the sign of its elongation. When the displacement-primary dynamics holds the force in the reference configuration, `truss()` uses the linear branch for the nonlinear types too.

## Differences with the Professional version

No known differences.

## See also

- [group_truss_initial_force](group_truss_initial_force.md)
- [group_truss_elasti_elongation_force_diagram](group_truss_elasti_elongation_force_diagram.md)
- [element_truss_strain](element_truss_strain.md)

## History

- The default memory, the signed linear length and the input checks were aligned with the Professional version.
