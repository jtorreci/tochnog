# post_node_rhside_ratio_dof_type

Limits the dofs that enter `post_node_rhside_ratio` to the dof types named in the record.

**Status:** Professional alias

## Description

`post_node_rhside_ratio_dof_type` is the name that the manual of the
Professional version gives to the record that the GNU stores as
`post_node_rhside_ratio_unknowntypes`. `db_number()` in `database.cc` maps
the Professional name onto the GNU record, so the input parser accepts both
names and a database file shows `post_node_rhside_ratio_unknowntypes`. The
list of renamed records is in [names_2026_aliases](names_2026_aliases.md).

`post_node_rhside_ratio` is computed by `post_node_rhside_fixed_free` in
`post.cc`. For each principal unknown it takes the mean absolute
`node_rhside` over the free nodes, divided by the mean absolute
`node_rhside` over the nodes where that dof is prescribed, and reports the
largest of these values (the rule is on
[post_node_rhside_ratio_method](post_node_rhside_ratio_method.md)). This
record restricts the unknowns that take part to those whose dof type is
listed. In a model with several unknown types, for example mechanics and
heat conduction, it gives the ratio of one type alone.

Without the record every principal unknown counts, except when
`materi_velocity` is initialised: then only unknowns of type
`-materi_velocity` count, as the manual of the Professional version states
for the absent record. A list that holds no principal unknown, for example
`-materi_stress` or `-materi_displacement`, excludes every unknown and
leaves the ratio at 0.

## Syntax

```
post_node_rhside_ratio_dof_type <dof_type_0> <dof_type_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<dof_type_0> ...` | One or more dof type names written with a leading minus sign, for example `-materi_velocity` or `-condif_temperature`. Only principal unknowns of a listed type enter `post_node_rhside_ratio`. |
| (no value) | Same as an absent record: with `materi_velocity` initialised only `-materi_velocity`, otherwise every principal unknown. |

## Example

A von Mises plastic unit square with the list restricted to a dof type
that holds no principal unknown:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_materi_plasti_vonmises 0 1.
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0.1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
post_node_rhside_ratio_dof_type -materi_displacement
control_timestep 0 1 1
target_item 0 -post_node_rhside_ratio 0 0
target_value 0 0. 1.e-9
end_data
```

The list holds only `-materi_displacement`, a dof type without principal
unknowns, so no unknown enters and `post_node_rhside_ratio` is 0. With
`-materi_velocity`, or without the record, the velocity dofs give
0.437499516839 in this model.

## Notes

- The record has no index.
- `post_node_rhside_ratio` is the convergence measure of
  `control_timestep_iterations_automatic` (its first value is the
  criterion) and of `control_timestep_size_automatic_decrease`.

## Differences with the Professional version

The `.dbs` of the GNU shows the GNU record name
`post_node_rhside_ratio_unknowntypes`, not the 2026 name (see
[names_2026_aliases](names_2026_aliases.md)).

## See also

- [post_node_rhside_ratio_method](post_node_rhside_ratio_method.md)
- [names_2026_aliases](names_2026_aliases.md)
- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
