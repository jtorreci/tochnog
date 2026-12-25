# contact_apply

Switches the contact algorithm on or off for the whole calculation.

**Status:** complete

## Description

`contact_apply` is the master switch of the contact calculation: with `-no` the contact routine returns before it looks at any contacter, so no contact force is applied in any step; with `-yes` the contact acts as usual. It is used to compare a model with and without contact, or to run a model that still carries contact records as a plain calculation.

The contact calculation itself is `parallel_contact()` in `contact.cc`. It tests every node against the target geometries and target elements of the model and puts a penalty force on a node that penetrates a target. The switch is read at the top of that routine: when the record is not present the contact is enabled, so a model with contact data needs no `contact_apply` record.

The record has no index. The per-timestep switch is [control_contact_apply](control_contact_apply.md).

## Syntax

```
contact_apply -yes | -no
```

The record definition `CONTACT_APPLY` in `db_records.cc` is a record without index (`no_index`), so the first value is the switch. A record written with an index stops the run with `Error in data part.` and `I do not know : -no`.

## Parameters

| Parameter | Meaning |
|---|---|
| switch | `-yes` runs the contact algorithm; `-no` switches it off. Default `-yes`. |

## Example

A `-quad4` block resting on a `geometry_line` floor, pulled down by gravity. With the contact active the bottom nodes are stopped by the floor; the block below the same input with `contact_apply -no` falls freely.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
inertia_apply -yes
node 1 0 1
node 2 1 1
node 3 1 2
node 4 0 2
element 1 -quad4 1 2 3 4
element_group 1 0
group_type 0 -materi
group_materi_density 0 1
group_materi_elasti_poisson 0 0
group_materi_elasti_young 0 1000
group_materi_memory 0 -total_linear
force_gravity 0 -10
geometry_line 1 0 1 1 1 0.05
contact_apply -yes
contact_target_geometry 0 -geometry_line 1
contact_penalty_velocity 100000
control_timestep 0 0.01 0.02
end_data
```

The `.dbs` file shows `node_dof  1  3.99619698821e-18 -0.000442618300876 4.70476747101e-20 -2.09866970244e-05 0 4.71633505743e-16 0 -2.20933345082 0 0`: the bottom node is held at the floor with a velocity of -0.00044 in y, and the weight of the block is visible as `sigyy` -2.2093. With `contact_apply -no` in the same input the four nodes fall freely and the record of node 1 is `node_dof  1  -1.64809172336e-18 -0.2 -1.7489341575e-20 -0.003 0 1.7489341575e-17 0 0 0 0`, a velocity of -0.2 in y after two steps of 0.01 with gravity -10 and no stress at all.

## Output

The record is written to the `.dbs` database as given. The contact forces go to `node_rhside` of the contacter and of the target nodes, and the contact stiffness to `node_lhside`; the resulting velocities and displacements are in `node_dof`.

## Notes

- The contact is enabled when any record of the contact class is present at any index, whether or not that record is used otherwise. A model without any contact record does not run the contact routine at all, whatever the switch says.
- `control_contact_apply <index> -no` disables the contact for the `control_timestep` record with that index only; the contact acts unless one of the two switches is `-no`.
- [linear_calculation_apply](linear_calculation_apply.md) `-yes` deletes the contact records and sets `contact_apply -no`.
- The contact springs of the element `-contactspring` are not part of this algorithm and are not switched by `contact_apply`; see [element_contact_spring_direction](element_contact_spring_direction.md).
- The record switches the whole calculation; it does not change the targets or the penalties. The targets are [contact_target_geometry](contact_target_geometry.md) and [contact_target_element_group](contact_target_element_group.md).

## Differences with the Professional version

- With `linear_calculation_apply -yes` this program deletes every `contact_*` record and adds `contact_apply -no`; the Professional adds `contact_apply -no` and keeps the other contact records in the database (row `LINCALC-CONTACT` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- The Professional manual lists `contact_apply index switch`; this program reads the record without an index, and an input that writes an index stops. No row in the divergence table.

## See also

- [control_contact_apply](control_contact_apply.md)
- [contact_target_geometry](contact_target_geometry.md)
- [contact_target_element_group](contact_target_element_group.md)
- [contact_heat_generation](contact_heat_generation.md)
- [linear_calculation_apply](linear_calculation_apply.md)
