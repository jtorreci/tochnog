# group_interface_groundflow_capacity

Sets the water storage capacity of an interface group in a ground flow calculation.

**Status:** complete

## Description

An interface element in a ground flow calculation can store water while the pore pressure on it changes. `group_interface_groundflow_capacity` gives the interface group a capacity `C`: the amount of water that the interface takes in or gives off per unit change of the pore pressure. Use it for a joint, a crack or a thin layer between two blocks that holds water, so that a pressure change in the blocks fills or empties the interface instead of passing through it instantly.

The storage is written on the pressure dofs of the interface nodes and it is integrated implicitly, as the capacity of a continuum element (`group_groundflow_capacity`): the capacity enters the diagonal of the element matrix with `C/dt` and the right-hand side with the pressure change of the step, which keeps the calculation stable for any time step size.

The capacity is given for a unit interface length (2D) and a unit interface area (3D). The storage of a facing pair is `C` times its tributary measure (the weight of the pair times the length of side 1 in 2D or its area in 3D), and it is lumped: half of it goes to each of the two nodes of the pair. On a `-prism12` interface the storage is assembled consistently over the seven points of the triangle rule instead, with the `-tria6` shape functions, as the flux of the same element.

The record sets the storage only. Water crosses the interface through [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md); define one or both records.

## Syntax

```
group_interface_groundflow_capacity <group> <C>
```

`<group>` is the index, the number of the interface element group. `<C>` is the capacity per unit interface length or area.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number of the interface group; this is the index of the record. |
| `C` | Storage capacity of the interface per unit length (2D) or per unit area (3D): water volume per unit pressure change. No default; without the record the interface stores nothing. |

## Example

One `-quad4` interface element of unit length with the capacity 1, the permeability 1 and the pressure prescribed to 2 on side 1 (nodes 1 and 2). Side 2 (nodes 3 and 4) fills through the interface and stores the water it takes; after three steps of 1 the pressure on side 2 is 1.9259.

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 0
node 4 1 0
element 1 -quad4 1 2 3 4
element_group 1 10
bounda_dof 0 -ra 1 2 -ra -pres
bounda_time 0 0. 2. 100. 2.
group_type 10 -groundflow
group_interface 10 -yes
group_interface_groundflow_capacity 10 1.
group_interface_groundflow_permeability 10 1.
print_filter 0 -node_dof -all -pres
control_timestep 0 1. 3.
end_data
```

The pressure of the interface nodes at the last step, from the `.dbs` file:

```
node_dof  3  0 0 1.92592592593
node_dof  4  0 0 1.92592592593
```

The three dofs of a ground flow node are the ground flow velocity components `-gvelx` and `-gvely` and the pressure `-pres`. Each step closes the remaining gap to the prescribed 2 by a factor of three: 1.3333 after the first step, 1.7778 after the second and 1.9259 after the third. Without the capacity record the pressure on side 2 is 2 after the first step.

## Notes

- `interface_element()` in `interface.cc` reads the record with `db_get_if_exists()` when the pressure field is active (`groundflow_pressure`). The record is defined in `db_records.cc` as a double value of length 1 in the `GROUNDFLOW` record class.
- The storage is assembled per node of the interface: `element_rhside` takes `-C_i` times the pressure change of the step and the matrix diagonal takes `C_i/dt`, with `C_i` half of the pair storage.
- The capacity is used together with, or without, the permeability record of the same group: the storage term is assembled as soon as one of the two records is present.
- The element matrix stays symmetric. The time step `control_timestep` sets `dt`, and a smaller step stores less water per step.
- Without a capacity record and without a permeability record the interface element adds nothing to the pressure equations.
- On a `-prism12` interface the consistent storage matrix is `(C/dt)` times `sum w N_a N_b` on each side, with the seven triangle points.

## Differences with the Professional version

- On a `-prism12` interface this program applies the capacity, with a consistent storage over the seven triangle points; the Professional accepts the record and assembles no storage for that element (row `PRISM12-INTERFACE-CAPACITY` in `DIVERGENCES-PROFESSIONAL.md`). On the other interface element types the storage and the transient response agree with the Professional.

## See also

- [group_interface](group_interface.md)
- [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md)
- [group_interface_condif_conductivity](group_interface_condif_conductivity.md)
- [interface_prism12](interface_prism12.md)

## History

On 2026-10-06 the storage of a facing pair was made proportional to its tributary measure (pair weight times interface length or area), split over the two nodes of the pair, and was assembled implicitly. Before, the term was explicit and unweighted, so the transient depended on the interface length.
