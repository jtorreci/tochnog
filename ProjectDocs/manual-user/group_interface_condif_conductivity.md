# group_interface_condif_conductivity

Sets the conduction conductivity of an interface group: heat crosses the interface in proportion to the temperature difference of its two sides.

**Status:** complete

## Description

In a temperature calculation an interface can conduct heat from side 1 to side 2. `group_interface_condif_conductivity` gives the interface group a conduction conductivity `k`, and the element then carries the heat flux

```
q = k * (T_side1 - T_side2)
```

per unit interface length in 2D and per unit interface area in 3D, where `T_side1` and `T_side2` are the temperatures of the two nodes of a facing pair.

The value `k` is the conductivity of the layer that the interface represents, with the thickness of that layer already in it. It is not the conductivity of the surrounding material, which is set by `group_condif_conductivity`. A thin joint of thickness `d` and conductivity `lambda` between two blocks is therefore `k = lambda / d`.

The flux is assembled on the temperature dofs of the facing node pairs. Each pair is a separate conduction link whose conductance is `k` times the tributary measure of the pair: the weight of the pair times the length of side 1 in 2D or the area of side 1 in 3D. The tangent matrix is symmetric. The interface has no other thermal term.

## Syntax

```
group_interface_condif_conductivity <group> <k>
```

`<group>` is the index, the number of the interface element group. `<k>` is the conductivity across the interface. The record belongs to the group: the group needs a `group_type` record and [group_interface](group_interface.md).

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number of the interface group; this is the index of the record. |
| `k` | Conduction conductivity across the interface: heat per unit time per unit temperature difference, per unit interface length (2D) or per unit interface area (3D). No default; without the record the interface conducts nothing. |

## Example

Two `-quad4` elements of unit size, one above the other, with the temperature prescribed to 1 at the bottom and to 0 at the top. Both the lower element and the interface group have the conductivity 0.1, so the two sides are equally conductive and the interface nodes 3 and 4 take the mean temperature 0.5.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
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
bounda_dof 0 -ra 1 2 -ra -temp
bounda_time 0 0. 1. 100. 1.
bounda_dof 1 -ra 5 6 -ra -temp
bounda_time 1 0. 0. 100. 0.
group_type 0 -condif
group_condif_conductivity 0 0.1
group_type 1 -condif
group_interface 1 -yes
group_interface_condif_conductivity 1 0.1
print_filter 0 -node_dof -all -temp
control_timestep 0 1. 1.
end_data
```

Look at the temperature of the two interface nodes in the `.dbs` file; the filter prints the temperature dof only:

```
node_dof  3  0.5
node_dof  4  0.5
```

## Notes

- `interface_element()` in `interface.cc` reads the record with `db_get_if_exists()` for every interface element while a temperature calculation is active. The record is defined in `db_records.cc` as a double value of length 1 in the `GROUP_INTERFACE` record class.
- `check()` in `check.cc` stops the run with the message "condif_temperature should be initialized." when `condif_temperature` is not active, so a temperature calculation is required.
- The measure of a pair is the weight of the pair times the length of side 1 (2D) or its area (3D), so a longer or wider interface conducts proportionally more. In 2D the weights of a `-quad4` interface are 0.5 and 0.5 and those of a `-quad6` interface are 1/6, 4/6 and 1/6. In 3D a `-hex8` and a `-prism6` spread the side evenly over their pairs and a `-hex18` uses the two-dimensional Lobatto weights 1/36, 4/36 and 16/36.
- On a `-prism12` interface the flux is assembled consistently over the seven points of the triangle rule (`interface_pair_coupling()` in `interface.cc`): the jump is interpolated with the `-tria6` shape functions and the point flux is distributed back to the pairs with the same functions.
- The flux is positive from side 1 to side 2 when side 1 is the warmer side. The direction does not change the result of a symmetric calculation.
- The conductivity acts across the interface only. Heat still flows through the volume elements of both groups, so an interface between two blocks does not block conduction unless `k` is small.
- The record is read for every element of the group; an interface group can carry this coupling together with a mechanical stiffness, or alone.

## Differences with the Professional version

No known differences.

## See also

- [group_interface](group_interface.md)
- [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md)
- [condif_heat_volume](condif_heat_volume.md)
- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)

## History

On 2026-10-06 the tributary measure of each facing pair (pair weight times side length or face area) was applied, so that the total conductance is `k` times the interface length or area. Before, each pair carried the full conductivity `k`, which doubled the conductance of a unit-length `-quad4` interface.
