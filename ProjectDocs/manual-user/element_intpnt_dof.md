# element_intpnt_dof

Holds the state of an element at its integration points: the unknowns, point by point.

**Status:** complete

## Description

A nonlinear or history-dependent material law keeps its state at the integration points of the element: strains, stresses, hardening variables, damage. Tochnog stores that state in `element_intpnt_dof`, one record per element, with the values of every integration point. The element reads the record back at the start of the next step, so a `.dbs` file that carries the record can be used to continue a calculation, and the record shows the stresses and strains where the material law is evaluated, without the averaging that a nodal record such as [element_dof](element_dof.md) applies.

The record is filled when `global_element_dof_apply` is `-yes`, which is the default. It is written into the database at the end of every time step.

## Syntax

```
element_intpnt_dof <element> <u_1(p1)> ... <u_n(p1)> <u_1(p2)> ... <u_n(p2)> ...
```

`element_intpnt_dof` is indexed by an element number and holds `n` values per integration point, point by point: all the values of the first point, then those of the second point, and so on. `n` is the number of unknowns of the calculation, in the order of `dof_label`: the velocity components, the displacement components, the strain and stress components, and the internal variables that the active material laws use. The number of points is the integration rule of the element, the same one that `element_intpnt_npoint` reports ([element_intpnt_records](element_intpnt_records.md)).

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `u_i(p_j)` | Value of unknown `i` at integration point `j`. The principal unknowns (velocity, rotation, temperature, pressure) are interpolated from the nodes to the point. The displacement components stay 0: the element does not store them point-wise. |

## Example

One unit `-quad4` element in plane elasticity with 10 unknowns (`velx`, `vely`, `disx`, `disy`, `sigxx`, `sigxy`, `sigxz`, `sigyy`, `sigyz`, `sigzz`), the default 2 by 2 Gauss rule, and one step of 1 second with the top edge moved 0.01 in x. The record holds 4 points times 10 unknowns, 40 values.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 -velx -vely
bounda_dof 2 2 -velx -vely
bounda_dof 3 3 -velx -vely
bounda_dof 1 4 -velx
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

Look at the `element_intpnt_dof` line of the `.dbs` file: 40 values, the first ten belonging to the first Gauss point.

```
element_intpnt_dof  1  0.000446581987384 -0.000186075828077 0 0 2.33676533861 0.474126300588 0 0.0338661643282 0 0.711189450882 ...
```

The two zeros at positions 3 and 4 are the displacement slots of the first point.

## Output

- The record is printed in the `.dbs` database at the end of every time step, with `npoint` times `n` values, where `npoint` is the number of integration points of that element.
- Before the first time step the record is present with zeros and the length `npointmax` times `n`, where `npointmax` is the largest number of integration points of the element types in the mesh. The first element pass shortens it to the length of the element.
- With `global_element_dof_apply -no` the record keeps its zeros: the element does not keep an integration-point state.
- Structural elements (springs, trusses, beams and contact springs) have no integration points and get no record. Elements of a `-empty` group (`group_type -empty`) get no record either.
- Interface elements ([group_interface](group_interface.md)) get one set of values per interface integration point: the interface stress and strain turned to the global axes, the principal unknowns as the mean of the two sides, and 0 in the other slots.

## Notes

- The record is defined as `ELEMENT_INTPNT_DOF` in `db_records.cc`: a double precision record of the `ELEMENT` class whose length is the number of unknowns of the calculation times the number of integration points. It is written by `elem()` in `elem.cc`, allocated in `top.cc` before the time loop, and trimmed by `element_dof_nodal_set()` and `element_dof_interface_set()` in `miscel.cc` at the end of every time step.
- The record can be given in the input file. A `.dbs` file of an earlier run holds it, so writing the database into an input file continues the calculation from the state of that run. Without an `element_intpnt_dof` record in the input, the integration points start at zero unless `global_element_dof_from_node_dof -yes` ([global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)) initialises them from `node_dof`.
- [element_dof](element_dof.md) is the companion record with the nodal values; `element_intpnt_dof_average` holds the plain mean over the points of this record ([element_intpnt_records](element_intpnt_records.md)).

## Differences with the Professional version

No known differences.

## See also

- [element_dof](element_dof.md)
- [element_intpnt_records](element_intpnt_records.md)
- [global_element_dof_apply](global_element_dof_apply.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)
- [group_interface](group_interface.md)
