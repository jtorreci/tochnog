# materi_acceleration

Adds the acceleration dofs `accx`, `accy` and `accz` to the `node_dof` records.

**Status:** complete

## Description

`materi_acceleration` is an initialization-part entry that adds one
acceleration dof per space dimension to the nodal records. The dofs are named
`accx`, `accy` and `accz`, and are meant for dynamic calculations whose result
is read as an acceleration, or whose acceleration is imposed on a boundary.

The time integration keeps the velocity as the unknown. The acceleration is a
derived record of the step, written after the solve from the converged
velocities:

    acc = ( v_new - v_old ) / dt

Declaring the dof therefore adds no equation to the system. An acceleration
imposed with `bounda_dof` on `-accx` is applied through the velocity of the
same direction, so the prescribed motion integrates into the velocity and,
with `materi_displacement`, into the displacement.

## Syntax

```
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_acceleration
materi_strain_total
materi_stress
end_initia
```

The entry takes no values and no index. It adds `ndim` dofs (`accx` in one
dimension, `accx` and `accy` in two, `accx`, `accy` and `accz` in three).
Note the spelling of the labels: `accy` and `accz`, with a double `c`.

## Parameters

| Parameter | Meaning |
|---|---|
| `materi_acceleration` | Adds the acceleration dofs `accx`, `accy`, `accz` to the `node_dof` records. No values. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_acceleration
materi_strain_total
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
bounda_dof 0  1 -accx
bounda_time 0  1.
bounda_dof 1  2 -velx
bounda_time 1  0.
control_timestep 0  0.5 1.
target_item 0 -node_dof 1 -accx
target_value 0 1. 1.e-6
target_item 1 -node_dof 1 -disx
target_value 1 0.75 1.e-6
end_data
```

Node 1 moves with the constant prescribed acceleration 1 while node 2 is held
at rest. In two steps of 0.5 the acceleration dof of node 1 stays at 1 and its
displacement reaches 0.75 (`0.5 * 1 * 0.5` in the first step, `0.5 + 0.5` in
the second). Look at the `-accx` and `-disx` targets of node 1.

## Output

`-accx`, `-accy` and `-accz` are ordinary dof labels. They can be named in
`target_item`, `control_print`, `control_print_history`, `post_point` and the
other dof readers. For a node whose velocity is solved the printed value is
the backward difference of the converged velocities; for a node with a
prescribed acceleration it equals the prescribed value.

## Notes

- A `bounda_dof` entry on `-accx` (respectively `-accy`, `-accz`) does not
  constrain the acceleration dof. It applies the velocity bound
  `v_new = v_old + a*dt` on the same direction, with `a` taken from the
  `bounda_time` diagram of that record. The velocity of such a node is
  prescribed, so its momentum equation is not solved; its inertial reaction
  appears in the boundary reaction.
- `materi_velocity` must be in the initialization list, because the derived
  value is computed from the velocity dofs.
- The dofs are continuous fields: they are interpolated from the nodes and
  are not integration-point states.
- The column order of `node_dof` follows the order of the initialization
  list, as for every dof.
- Reading an accelerogram from a file is described in
  [bounda_time_smc](bounda_time_smc.md).

## Differences with the Professional version

No known differences.

## See also

- [bounda_time_smc](bounda_time_smc.md)
