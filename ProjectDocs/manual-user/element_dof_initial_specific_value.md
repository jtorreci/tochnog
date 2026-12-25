# element_dof_initial_specific_value

Gives the linear past field of the one dof named by `element_dof_initial_specific_number`.

**Status:** complete

## Description

`element_dof_initial_specific_value` is the value record of [element_dof_initial_specific_number](element_dof_initial_specific_number.md). The pair gives one element a past value for one dof: the number names the dof, the value gives a field that is linear in space and is evaluated at the nodes of the element in its birth step. The transient inertia term of that step then integrates from the past value of each node, and the following steps continue from the regular state.

The field is

```
value(x) = value_0 + grad_x * x + grad_y * y + grad_z * z
```

where `x`, `y` and `z` are the coordinates of the node. With `value_0` alone the field is constant in space. Use it for an initial temperature, pore pressure or velocity field that changes over the element.

## Syntax

```
element_dof_initial_specific_value <element> <value_0> [<grad_x> <grad_y> <grad_z>]
```

The record is indexed by an element number and holds `value_0`, or `value_0` followed by one gradient per space dimension: three values in 2D and four in 3D.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of the record. |
| `value_0` | Value of the field at x = y = z = 0. Given alone, it is the constant field value. |
| `grad_x`, `grad_y`, `grad_z` | Gradient of the field along each space dimension. In 1D give `grad_x`; in 2D give `grad_x grad_y`; in 3D give all three. |

## Example

A `-quad4` conduction element on the unit square with the bottom nodes prescribed at temperature 1, lumped inertia and the past field `0.1 + 0.2 x + 0.8 y` for the temperature. At the four nodes the field is 0.1, 0.3, 0.9 and 1.1 (nodes 1 to 4), and the dynamic equilibrium of the free top nodes gives 0.9625 and 1.0375.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
end_initia
inertia_apply -yes
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
element_dof_initial_specific_number 1 -temp
element_dof_initial_specific_value 1 0.1 0.2 0.8
bounda_dof   0  1 -temp
bounda_time  0  1.
bounda_dof   1  2 -temp
bounda_time  1  1.
group_type 0  -condif
group_condif_density 0  1.0
group_condif_capacity 0  2.
group_condif_conductivity 0  1.
control_timestep   0  1. 1.0
end_data
```

Look at the `node_dof` lines of nodes 3 and 4 in the `.dbs` file: the field at those nodes (0.9 and 1.1) gives 0.9625 and 1.0375 after one step; the prescribed bottom nodes stay 1.

```
node_dof  3  0.9625
node_dof  4  1.0375
```

## Notes

- The value record is read in `general()` in `general.cc` together with the number record. The field is evaluated at the coordinates of the nodes of the element, so the nodes of the element start from the value of their own position.
- Give `value_0` alone for a constant field, or `value_0` and one gradient per space dimension. Any other count of values stops the run with `Error detected for data item : element_dof_initial_specific_value`. In 2D a fourth value is accepted and its z gradient is ignored.
- The record is used in the birth step only, in every iteration of that step; `step_close()` in `top.cc` marks the element as initialised when the step has converged.
- `ELEMENT_DOF_INITIAL_SPECIFIC_VALUE` in `db_records.cc` is a double precision record of the `ELEMENT` class with variable length up to `1+MDIM` values (4).
- The value record is ignored when the element also has [element_dof_initial](element_dof_initial.md); it wins over `group_dof_initial` and the group specific records. See the precedence list on [element_dof_initial](element_dof_initial.md).

## Differences with the Professional version

- `value_0` alone, a constant field, gives the constant value here; the Professional stops with a NaN in `node_dof` ("NAN error detected in database"), also with one gradient in 2D (row `DOF-INITIAL-SPECIFIC-CONSTANT`). The manual allows the constant field.
- A gradient count other than 0 or the number of space dimensions stops the run here with an input error naming this record; the Professional gives a NaN (row `DOF-INITIAL-SPECIFIC-CONSTANT`).

## See also

- [element_dof_initial_specific_number](element_dof_initial_specific_number.md)
- [element_dof_initial](element_dof_initial.md)
- [group_dof_initial](group_dof_initial.md)
- [inertia_apply](inertia_apply.md)
