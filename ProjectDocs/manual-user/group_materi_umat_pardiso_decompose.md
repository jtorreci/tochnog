# group_materi_umat_pardiso_decompose

Is accepted and has no effect: the GNU has no PARDISO solver.

**Status:** complete

## Description

`group_materi_umat_pardiso_decompose` is a switch per element group that
tells the PARDISO solver of the Professional program how often it has to
decompose the system matrix when a user routine (`umat`) is present: at
every iteration with `-yes` and only once with `-no`.

The GNU has no PARDISO solver. The record is accepted, it is stored with the
other group data, and it changes nothing: the solvers of the GNU decompose
the system matrix as they always do.

The record is only useful in an input file that is shared with the
Professional program, to keep the input acceptable there.

The group must be a material group.

## Syntax

```
group_materi_umat_pardiso_decompose <index> <switch>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `switch` | `-yes` or `-no`. The GNU accepts both and acts on neither. |

## Example

A one-dimensional bar with the record in the input:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 1.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 2.0
group_materi_umat_pardiso_decompose 0 -no
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 2. 1.e-8
end_data
```

The bar carries the axial stress `sigxx` = 2, the same value as without the
record: the switch has no effect in the GNU.

## Differences with the Professional version

- The record has no effect in the GNU, because the GNU has no PARDISO
  solver: the solvers decompose as they always do. See the
  `UMAT-PARDISO-DECOMPOSE` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_memory_total_linear](group_materi_memory_total_linear.md)
