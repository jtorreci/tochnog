# group_interface_groundflow_permeability

Sets the permeability across an interface group in a ground flow calculation.

**Status:** complete

## Description

In a ground flow calculation an interface can let water pass from one side to the other. `group_interface_groundflow_permeability` gives the interface group a permeability `pe`, and the element then carries the through flux

```
q = pe * (p_side1 - p_side2)
```

per unit interface length in 2D and per unit interface area in 3D, where `p_side1` and `p_side2` are the pore pressures of the two nodes of a facing pair.

The flux is assembled on the pressure dofs of the facing node pairs, so water flows across an interface that separates two flow domains: a barrier, a filter or a joint between two aquifers. Without the record the element couples nothing, and the pressures of the two sides are only connected through their volume elements.

The value `pe` is per unit interface length or area: the conductance of a facing pair is `pe` times its tributary measure, the weight of the pair times the length of side 1 in 2D or the area of side 1 in 3D. A joint of thickness `d` and material permeability `kappa` is therefore `pe = kappa / d`.

## Syntax

```
group_interface_groundflow_permeability <group> <pe>
```

`<group>` is the index, the number of the interface element group. `<pe>` is the permeability across the interface, per unit length or area.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number of the interface group; this is the index of the record. |
| `pe` | Permeability across the interface: flux per unit pressure difference, per unit interface length (2D) or per unit interface area (3D). No default; without the record no water crosses the interface through the element. |

## Example

Two `-quad4` elements of unit size, one above the other, with the pressure prescribed to 1 at the bottom and to 0 at the top. The lower element has the permeability 0.1 and the interface group has the permeability 0.1 as well; both link the two pressures with the same conductance, so the interface nodes 3 and 4 take the mean pressure 0.5.

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
element 1 -quad4 1 2 3 4
element_group 1 0
element 2 -quad4 3 4 5 6
element_group 2 1
bounda_dof 0 -ra 1 2 -ra -pres
bounda_time 0 0. 1. 100. 1.
bounda_dof 1 -ra 5 6 -ra -pres
bounda_time 1 0. 0. 100. 0.
group_type 0 -groundflow
group_groundflow_permeability 0 0.1 0.1
group_type 1 -groundflow
group_interface 1 -yes
group_interface_groundflow_permeability 1 0.1
print_filter 0 -node_dof -all -pres
control_timestep 0 1. 1.
end_data
```

The pressure of the interface nodes in the `.dbs` file; the three dofs of a ground flow node are `-gvelx`, `-gvely` and `-pres`:

```
node_dof  3  0 0 0.5
node_dof  4  0 0 0.5
```

## Notes

- `interface_element()` in `interface.cc` reads the record with `db_get_if_exists()` when the pressure field is active (`groundflow_pressure`). The record is defined in `db_records.cc` as a double value of length 1 in the `GROUNDFLOW` record class.
- The flux of a facing pair is `pe` times the tributary measure of the pair times the pressure difference. The measure is the weight of the pair times the length of side 1 (2D) or its area (3D), the same measure that the mechanical stiffness of the interface uses.
- The pair conductance is placed in the element matrix in the symmetric pattern `+pe` on the two diagonal terms and `-pe` on the two coupling terms of the pair, so the Newton tangent of the flux is consistent.
- The flux does not depend on the gap or on the opening of the interface: the coupling is assembled whether the interface is closed or open.
- The record adds a second, separate path for the water. The material permeability of the surrounding volume elements stays as it is set by `group_groundflow_permeability`.
- On a `-prism12` interface the flux is assembled consistently over the seven points of the triangle rule (`interface_pair_coupling()` in `interface.cc`): the pressure jump is interpolated with the `-tria6` shape functions and the point flux is distributed back to the pairs with the same functions.
- The `-groundflow` word of a `group_type` record is not what activates the coupling. That word makes the group carry the pore pressure on its faces and switches on the ground flow terms of the bulk material; the interface coupling follows from the record itself while a pressure calculation is active.

## Differences with the Professional version

No known differences.

## See also

- [group_interface](group_interface.md)
- [group_interface_groundflow_capacity](group_interface_groundflow_capacity.md)
- [group_interface_condif_conductivity](group_interface_condif_conductivity.md)
- [group_groundflow_permeability](group_groundflow_permeability.md)
- [groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md)

## History

On 2026-10-06 the conductance of a facing pair was made `pe` times the tributary measure of the pair. Before, each pair carried the bare `pe`, which gave a unit-length `-quad4` interface twice its intended conductance and a mean pressure of 1/3 where the linear profile gives 0.5.
