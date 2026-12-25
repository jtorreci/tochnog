# node_dof_family

The per-node records that hold the degree of freedom values and the copies and work arrays built from them.

**Status:** complete

## Description

The degree of freedom values of a model live in per-node records. The record `node_dof` holds the current value of every dof of a node; a few related `node_dof_*` records hold the start state, post-processing results and internal work arrays. This page explains the layout of `node_dof`, which records of the family belong to the input and which are managed by the program, and how a model without any dof behaves.

There is no data record named `node_dof_family`: the page is an overview of the family, and each record in the table below is a record of its own.

The dof layout is defined by the initialization part, not by the `node_dof` record. Every initialization record that declares an unknown or a stored field adds its slots to the layout in the order in which the records appear, and each element of a vector field adds its components in label order. A model with `materi_velocity` and `materi_stress` in two dimensions has, for example, the labels `-velx -vely -sigxx -sigxy -sigxz -sigyy -sigyz -sigzz`: two velocity dofs and six stress components. The labels and the number of values per node are printed in the database as `dof_label`.

The number of values of one `node_dof` record is `nuknwn`, the number of principal dofs multiplied by the number of values per dof. The factor is 1, or `1 + ndim + 1` when `derivatives` is in the initialization part; [derivatives](derivatives.md) then adds the spatial and the time derivative after each dof value. `materi_velocity` and `materi_displacement` are the unknowns of a mechanical model; see [conventions](conventions.md) for the meaning of a dof and a label.

A model whose initialization part declares no unknown at all has no dof, and no `node_dof` record exists. Such a mesh-only model is a valid input; a `node_dof` record in it is refused with `Error: no unknowns (e.g. condif_temperature, ..) initialized`.

## Syntax

```
node_dof                  index  value_0 value_1 ... value_(nuknwn-1)
node_dof_start_refined    index  value_0 value_1 ... value_(nuknwn-1)
```

## Parameters

| Record | Input | Contents |
|---|---|---|
| `node_dof` | Real values, one per dof slot of the node. | The current dof value of the node, in the order of `dof_label`. The solver and the material update rewrite it at every iteration, and the database prints it. |
| `node_dof_start_refined` | Real values, one per dof slot. Optional: when absent, the program copies `node_dof` at the start of the calculation and for every node read later. | The dof state at the start of the analysis. Refinement, element splitting, mapping and the sweep of a two-dimensional run use it to interpolate the dofs of new nodes, and the inverse calculation restores it between its parameter passes. |
| `node_dof_previous_step` | None in practice: the record is internal (`external` 0), so it is not printed, but the input reader accepts the name and `top()` overwrites it. | A copy of the dofs at the start of the current time step, taken by `top()` before the iterations. The apparent-stiffness operators of `post_calcul` compare it with the converged values of the step. |
| `node_dof_tmp` | None. The record is internal (`external` 0). | A work array of the element routines in `elem.cc`; it is created and deleted while the elements are processed. |
| `node_dof_calcul` | Not a record to set. The record reader accepts the name, but the program deletes and rebuilds the record on every `calculate()` call of `calcul.cc` when a `post_calcul` record is present. | The per-node results of the `post_calcul` items in the order of their definitions; its length grows with the number of items. |

The name `node_dof_materi_diffusion` appears in the enum of `tochnog.h` but is not registered in `db_records.cc`; it is neither an input record nor a stored node record.

Each record of the table is a `DOUBLE_PRECISION` record of data class `NODE` in `db_records.cc` and applies to one node index. The element-level counterparts of the dof storage are [element_dof](element_dof.md) and [element_intpnt_dof](element_intpnt_dof.md); `global_element_dof_from_node_dof` copies input dof values from `node_dof` into the integration points, and `dof_limit` clamps them ([dof_limit](dof_limit.md)).

## Example

A one-dimensional bar with velocity, displacement and stress dofs. The input gives the second node an initial velocity of 1 through `node_dof`; the bar is fixed at node 1 and carries inertia.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_density 0 1.
group_materi_memory 0 -total_linear
node_dof 1 0. 0. 0. 0. 0. 0. 0. 0.
node_dof 2 1. 0. 0. 0. 0. 0. 0. 0.
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 10. 0.
inertia_apply -yes
control_timestep 0 0.1 0.1
end_data
```

The database lists `dof_label` with eight labels: `-velx -disx -sigxx -sigxy -sigxz -sigyy -sigyz -sigzz`. In `node_dof_start_refined`, node 2 keeps the given initial velocity 1; in `node_dof`, both nodes show the solved state after 0.1 s.

## Output

`node_dof`, `node_dof_start_refined` and, with `post_calcul`, `node_dof_calcul` are printed in the database by `control_print_database -yes`. The internal records `node_dof_previous_step` and `node_dof_tmp` are not printed.

## Notes

- An input `node_dof` record holds the complete dof vector of a node: a record with a different number of values stops with `Problem reading : node_dof` and the expected number of values.
- A `node_dof` record of one node is a separate record; `input_control_input()` in `input.cc` gives a node brought in by a mesh import a zero `node_dof`, a `node_start_refined` copy of the node coordinates and a `node_dof_start_refined` copy of the zero dofs.
- A dof that a `bounda_dof` record prescribes is overwritten by the prescribed value in every iteration, so an initial value there has no effect.
- The per-node values of a recovered field are the same slots as the principal dofs; their right-hand side and left-hand side counts are [node_rhside](node_rhside.md) and [node_lhside](node_lhside.md).
- The record `node_dof_calcul` is also read back as `-node_dof_calcul` in `target_item` and post-processing items; [post_node](post_node.md) sums or averages nodal records such as `node_dof`.

## Differences with the Professional version

None known.

## See also

- [element_dof](element_dof.md)
- [element_intpnt_dof](element_intpnt_dof.md)
- [derivatives](derivatives.md)
- [conventions](conventions.md)
- [node_rhside](node_rhside.md)
- [node_lhside](node_lhside.md)

## History

Two spurious `node_dof` requests that aborted valid models were removed on 2026-09-14: a debug read of node 1 in `top.cc`, which stopped mesh-only models, and the band-solver fill of `node_dof` during the `control_eigen` task in `so.cc`, which stopped eigenvalue analyses. The six corpus tests affected then ran to completion.
