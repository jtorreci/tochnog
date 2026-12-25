# bounda_alternate

Leaves out one of the listed boundary records per equilibrium iteration, in rotation.

**Status:** complete

## Description

In a large model the boundary records can dominate the size of the system of equations of an equilibrium iteration. `bounda_alternate` makes the calculation leave out one boundary record in each iteration and take the next one in the following iteration, cycling through a list given in the record. All other boundary records stay active; the selected record is skipped as if it were not in the input.

The list holds boundary indices of `bounda_dof` (or `bounda_unknown`) and `bounda_force` records. A typical use is a staggered scheme for a coupled model: one record prescribes the displacements and another the pore pressure on the whole model, and the rotation keeps one field fixed while the other is solved, so the system stays small.

## Syntax

```
bounda_alternate <index> <bounda_0> <bounda_1> ...
```

The record index is the first value; write `0`. The remaining values are the boundary indices to rotate over, in the order in which they are left out.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Record index. Only index 0 is read; a list written under another index is ignored. |
| `bounda_i` | Boundary index of a `bounda_dof`, `bounda_unknown` or `bounda_force` record that may be left out. Its position in the list decides in which iteration it is left out. |

## Example

Node 2 carries two velocity records: boundary 1 prescribes a velocity of 1 and boundary 2 a velocity of 2. Without a rotation the record with the highest index is applied last and the velocity becomes 2. Here the run has one equilibrium iteration per time step, and `bounda_alternate 0 1 2` leaves out boundary 2 in that iteration, so the velocity becomes 1.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 10. 1.
bounda_dof 2 2 -velx
bounda_time 2 0. 2. 10. 2.
bounda_alternate 0 1 2
control_timestep 0 1. 1.
control_timestep_iterations 0 1
target_item 0 -node_dof 2 -velx
target_value 0 1. 1.e-8
end_data
```

Look at `node_dof  2  1 1 100 0 0 0 0 0` in the `.dbs` file: the velocity of node 2 is 1, the value of boundary 1.

## Notes

- `BOUNDA_ALTERNATE` is defined as a variable-length integer record in `db_records.cc`. `bounda()` in `bounda.cc` reads the list at index 0 and uses the `NUMBER_ITERATIONS` counter to skip one listed boundary per equilibrium iteration.
- Iteration counter: the equilibrium iteration of the current time step, counted from 1 (`number_iterations`). At iteration `i`, the record at list position `i mod n` is left out, where `n` is the number of listed indices:

  | Iteration `i` | Record left out for the list `a b` |
  |---|---|
  | 1 | `b` |
  | 2 | `a` |
  | 3 | `b` |

- The number of iterations per time step is set by `control_timestep_iterations`. The default chosen in `top()` is 2, or 3 when multi point constraints or `control_mesh_delete_geometry` are active. A group that couples `-materi` and `-groundflow` with `groundflow_pressure` raises it to 4. A time step ends with its last equilibrium iteration, so the record that iteration leaves out does not act on the solution of the step. With one iteration per time step the same list position is left out at every step.
- A boundary index that is not in the list is never left out, and an index in the list that matches no boundary record changes nothing.
- The record works on `bounda_dof`, `bounda_unknown` and `bounda_force` alike; the load of the omitted record (`bounda_time`, `bounda_sine`, ...) is not used in that iteration either.

## Differences with the Professional version

- Record index: this program reads the list at record index 0 only. The Professional manual writes the record with a nonzero index in its own example (`bounda_alternate 10 20 30`); such an input has no effect here. This difference has no row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [control_timestep](control_timestep.md)
- [conventions](conventions.md)
