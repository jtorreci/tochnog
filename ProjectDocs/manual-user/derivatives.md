# derivatives

Adds the spatial and time derivatives of every unknown to the nodal dofs.

**Status:** complete

## Description

`derivatives` is a record of the initialization part. With it every unknown gets `ndim` spatial derivatives
and one time derivative as extra nodal dofs. In two dimensions `condif_temperature`, for example, gives the
dofs `-temp`, `-xtemp`, `-ytemp` and `-ttemp`.

The derivative dofs are output dofs. They are not solved as primary unknowns. The program computes the spatial
derivatives at the element integration points and averages them in the nodes, and it computes the time
derivative from the change of the nodal value over the step. The derivative dofs appear in `dof_label`,
`dof_amount` and every `node_dof` record, and can be used in `target_item`, in the print records and in the
post-processing like any other dof.

Use `derivatives` when a model needs the gradient of a field at the nodes, for example a heat flux or a
gradient-dependent material law.

## Syntax

```
derivatives
```

The record has no values and no index. It is not a database record: it is a keyword of the initialization
part, and it must be the third record there, after `echo` and `number_of_space_dimensions`. In any other
position the program stops with "Error in initialization part.".

For each unknown, `db_records_initialize()` in `db_records.cc` appends to the base dof name the `ndim`
spatial derivatives `x`, `y`, `z` and then the time derivative `t`. The labels follow `dof_label` order; in
two dimensions with `condif_temperature` the sequence is `-temp -xtemp -ytemp -ttemp`.

## Parameters

| Parameter | Meaning |
|---|---|
| None | The keyword takes no values. |

## Example

```tochnog
(
Bar stretched from length 1 to 2 in two steps, temperature 0 at node 1
and 1 at node 2. The target checks xtemp 0.5 at node 1.
)
echo -no
number_of_space_dimensions 1
derivatives
materi_velocity
condif_temperature
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -condif
group_condif_conductivity 0 1
group_condif_capacity 0 0
bounda_dof 0 2 -temp
bounda_time 0 0. 1. 100. 1.
bounda_dof 1 1 -temp
bounda_time 1 0. 0. 100. 0.
bounda_dof 2 2 -velx
bounda_time 2 0. 1. 100. 1.
control_timestep 0 0.5 1.
mesh -follow_material
target_item 0 -node_dof 1 -xtemp
target_value 0 0.5 1.e-10
end_data
```

The run passes its target: node 1 has `xtemp` 0.5, the temperature difference of 1 divided by the deformed
length 2.

## Notes

- The spatial derivatives use the current element geometry, so a bar stretched to twice its length gives
  `xtemp` 0.5 at any step size.
- Elements of a `group_type -empty` group still contribute spatial derivatives in `elem()` in `elem.cc`;
  `node_dof_empty_apply()` in `bounda.cc` zeroes the derivative dofs only for nodes connected solely to empty
  or inactive groups. A node shared with a material element keeps the contributions, including those of the
  empty elements.
- The spatial derivatives are accumulated at the integration points in `elem()` in `elem.cc` and averaged per
  node in `element_loop()` in `elem.cc`. The time derivative is computed in `parallel_new_dof_diagonal()` in
  `dof.cc` for an unknown that is not prescribed, and in `bounda()` in `bounda.cc` for a prescribed unknown,
  ordinary as well as sinusoidal or rotating.
- The keyword is read in `input()` in `input.cc`. It sets the number of values per unknown to `ndim + 2`.
- `derivatives` is required when the residue unknown is initialized (`check_unknown()` in `check.cc` stops the
  run otherwise).

## Differences with the Professional version

- The GNU computes the derivatives on the current geometry of the element. With `mesh -follow_material` on a
  bar stretched from length 1 to 2 the GNU gives `xtemp` 0.5 for any step size; the Professional uses the
  geometry at the start of the last step. Id: `DERIV-MESH-LAG`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU computes the derivative of every unknown in every element, also of an unknown that the group does
  not solve. A `-condif` group gives `xvelx` 1; the Professional gives 0. Id: `DERIV-ALL-DOFS`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [mesh](mesh.md)

## History

- `node_dof_empty_apply()` zeroes the derivative dofs of a node connected solely to empty or inactive groups,
  as the Professional; the targets of the sfnet models `temp4` and `temp5` encoded the earlier GNU value
  (`F3-CONDIF`, closed 2026-11-28).
