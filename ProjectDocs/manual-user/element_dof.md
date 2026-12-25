# element_dof

Holds the unknowns of an element at its nodes, element by element.

**Status:** complete

## Description

`element_dof` is the per-element nodal record of the state. For every element it holds the value of every unknown at each node of that element, `nnol` times `nuknwn` values, where `nnol` is the number of nodes of the element and `nuknwn` the number of unknowns of the calculation.

The principal unknowns (velocities, temperature, pressure, ...) are the value of the node itself, the same as in `node_dof`. The other unknowns (strains, stresses, kappa, damage, history variables) are recovered from the integration points of that element alone, with a fit per element over the values of [element_intpnt_dof](element_intpnt_dof.md). So `element_dof` shows the state of one element: on a node shared by several elements you see how much the stress of each element differs, while `node_dof` shows their average.

The record is written at the end of every converged time step when `global_element_dof_apply` is `-yes`, the default, by `element_dof_nodal_set()` in `miscel.cc`. With `global_element_dof_apply -no` the elements use the nodal values and no `element_dof` record is written. With `-only`, which keeps the integration-point state without adding it to the nodes, the record is written as with `-yes`.

## Syntax

```
element_dof <element> <u_1(n1)> ... <u_n(n1)> <u_1(n2)> ... <u_n(n2)> ...
```

The record is indexed by an element number and holds `n` values per node, node by node: all values of the first node of the element, then those of the second node, and so on. `n` is the number of unknowns of the calculation, in the order of `dof_label`. For a 2D elasticity calculation for example `dof_label` is `-velx -vely -disx -disy -sigxx -sigxy -sigxz -sigyy -sigyz -sigzz`, so `n` is 10.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of the record. |
| `u_i(n_j)` | Value of unknown `i` at node `j` of the element. For the principal unknowns the value of the node (`node_dof`); for the others the value recovered for this element from its own integration points. |

## Example

Two `-quad4` elements side by side, 10 unknowns and the default 2 by 2 Gauss rule, one step of 1 second. The element record of element 1 begins with the ten values of its first node (node 1), then those of node 2.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 -ra 1 4 -ra -velx -vely
bounda_dof 2 2 -vely
bounda_dof 1 6 -velx
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

Look at the `element_dof` lines of the `.dbs` file: each has 40 values, ten per node. The stress `sigxx` is the fifth unknown of a node. At the shared node 2, element 1 gives `sigxx` -1.61778 and element 2 gives -3.0275, and `node_dof 2` gives their mean -2.3227.

```
element_dof  1  0 0 0 0 -0.817592138246 -2.22044604925e-16 0 -0.350396630677 0 -0.350396630677 -0.00060735415984 0 0 0 -1.61778396785 ...
element_dof  2  -0.00060735415984 0 0 0 -3.02752398981 -1.54931310475 0 -2.82168519487 0 -1.75476275541 ...
node_dof  2  -0.00060735415984 0 -0.00060735415984 0 -2.32265397883 0.176300890807 0 -2.51959804731 0 -1.45267560784
```

The first ten values of `element_dof 1` are node 1 and the next ten node 2, whose `sigxx` (the fifth value of that node) is -1.6178. The displacement slots `disx` and `disy` (the third and fourth value of each node) are 0: the integration-point record holds no displacement, while `node_dof` has the nodal displacements.

## Output

- `element_dof` is written into the `.dbs` database at the end of every converged time step, with `nnol` times `nuknwn` values per element that has an integration-point state.
- Elements without an integration-point state get no record: springs, trusses, beams and contact springs, and the elements of a `-empty` group (`group_type -empty`).
- An interface element ([group_interface](group_interface.md)) gets its own values: the principal dofs of its nodes, and in the other slots the value of the interface point of the node's pair, or a least-squares fit through the point values for a `-prism12` interface.
- Nothing in the equilibrium assembly reads the record. After the step the safety-slip calculation `safety_slip_evaluate()` in `safety_slip.cc` interpolates the values of this record to its surface points, so `element_dof` is the record the Mohr-Coulomb safety factor of these points is computed from.

## Notes

### Record definition and filling

- `ELEMENT_DOF` in `db_records.cc` is a double precision record of the `ELEMENT` class, variable in length (`MNOL` times the number of unknowns at most, one set of `nnol` nodes per element), and marked print-only.
- `element_dof_nodal_set()` in `miscel.cc` fills it serially at the end of every converged step, called from `top()` in `top.cc` after the new state has become the normal state and before the prints. It returns at once when the calculation has no unknowns or when `global_element_dof_apply` ([global_element_dof_apply](global_element_dof_apply.md)) is `-no`; `-only` runs as `-yes`.
- The principal unknowns are read from `node_dof` of the element node. The other unknowns are the recovery sum over the integration points, `sum_g F(inol,g) * value_g`, computed by `recovery_simplex_factor()` for `-tria3` (1 and 3 points), the 1-point `-tet4` and the 1-point `-bar2`, and by `recovery_fit_factor()` for the Gauss and Lobatto rules of the other element types: the point value for the 1-point rules and for Lobatto rules with points at the nodes, a least-squares linear fit in physical coordinates otherwise (for example the 2 by 2 Gauss rule of a `-quad4`).
- A rule for which neither function gives a factor falls back to the mean of the points weighted with the shape function of the node and the point volume. Every rule the current integration rules produce has a factor; the fallback is a guard.
- The displacement slots (`disx`, `disy`, `disz`) are 0 because the integration-point record keeps no displacement. `node_dof` has the displacements of the nodes.

### Relation to the other records

- `node_dof` averages the per-element values over the elements of a node; this record keeps the value of each element. On a node of one element the two agree.
- [element_intpnt_dof](element_intpnt_dof.md) holds the values at the integration points of the element; `element_dof` is the recovered nodal form of the same state.
- `element_dof` is written by the program. A value given in the input file is overwritten at the end of the first converged time step.

## Differences with the Professional version

- For a `-prism12` interface element the nodal values of this record come from a least-squares fit through the seven point values, which is exact for a quadratic field; the Professional gives nodal values that do not reproduce the field (row `PRISM12-INTERFACE-NODAL`).
- The displacement slots (`disx`, `disy`, `disz`) are 0 here and in the Professional.
- The recovery operator of the other elements and their rules, and the arithmetic mean of `node_dof`, agree with the Professional. The GNU fallback for a rule without a fit operator has no Professional counterpart; it never applies to a rule of the current integration rules.

## See also

- [element_intpnt_dof](element_intpnt_dof.md)
- [global_element_dof_apply](global_element_dof_apply.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)
- [group_interface](group_interface.md)

## History

- The format of the GNU `.dbs` changed in F5 T2 V5 (2026-11-02): before, `element_dof` held the integration-point values; those are now in `element_intpnt_dof` and scripts that read the old layout must read that record.
- The displacement slots were filled by this program before 2026-11-27; they are 0 since then, as in the Professional 02-08-2026.
