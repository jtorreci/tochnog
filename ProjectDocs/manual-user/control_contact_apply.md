# control_contact_apply

Switches the contact algorithm off for one control index.

**Status:** complete

## Description

`parallel_contact()` in `contact.cc` runs the contact algorithm only when contact data
exists, that is when some record of the data class `CONTACT` has been read.
`control_contact_apply <index> -no` at the running control index skips the
whole algorithm for that index: the contact points are neither detected nor
assembled, and the bodies move as if no contact target were there. With `-yes`
at the index, and without the record, contact stays active as long as the
global [contact_apply](contact_apply.md) switch is not `-no`.

This is the per-timestep counterpart of the global `contact_apply`: contact is
off when either of the two switches is `-no`. Typical use is a calculation in
which contact is expected only in some phases, for example after a placement
stage.

Note that the record is registered with the data class `CONTACT` (not
`CONTROL`), so its own presence already counts as contact data.

## Syntax

```
control_contact_apply <index> <-yes|-no>
```

One `INTEGER` value (`db_records.cc`) at the control index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record. |
| `-yes` | Use the contact algorithm at this index (the default, also when the record is absent). |
| `-no` | Skip the contact algorithm at this index. |

## Example

A `-quad4` block whose bottom edge lies on a contact target line at y = 1,
falling under gravity (density 1, gravity -10, inertia on). With
`control_contact_apply 0 -no` the contact algorithm is skipped and the block
falls freely during the 0.1 s of the run:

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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_density 0 1.
force_gravity 0 -10.
geometry_line 1 0. 1. 1. 1. 0.05
contact_geometry 0 -geometry_line 1
contact_penalty_velocity 100000
control_timestep 0 0.01 0.1
control_contact_apply 0 -no
target_item 1 -node_dof 1 -disy
target_value 1 -0.055 0.001
end_data
```

The target reports `disy` -0.055 at node 1 after t = 0.1, the free fall
trajectory. With `-yes` at the same index this node stops on the target at
about -0.003.

## Notes

- The switch is read at the running control index; the index of the running
  control step comes from the control loop in `top.cc`.
- `contact_apply` is the global switch at index 0 of the same gate; either
  `-no` turns the algorithm off.
- Because the record belongs to the `CONTACT` class, a model with only this
  record still enters the contact block of `parallel_contact()` before returning.

## Differences with the Professional version

None known.

## See also

- [contact_apply](contact_apply.md)
- [contact_target_geometry](contact_target_geometry.md)
- [control_timestep](control_timestep.md)
