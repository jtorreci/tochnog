# control_reset_dof scoping

How a `control_reset_dof` record is applied in time, and how it treats a record that lists several dofs.

**Status:** complete

## Description

`control_reset_dof` follows two rules that decide where and how often the reset acts.

**Per-index application.** A `control_reset_dof` record acts in the control step of its own control index, once, like every other control record. A control index without time steps is such a step: its records are evaluated in the order of the indices, before the time steps that follow. The reset is applied in `data()` in `data.cc` when the current control index equals the index of the reset.

A reset whose index also carries a `control_timestep` is an input form the Professional rejects. The GNU keeps that legacy input working: such a reset is applied at every step, so a model that relies on it keeps its results.

**Several dofs in one record.** The record may list more than one dof, for example `-sigxx -sigyy -sigzz`. Every listed dof receives the reset value, with the same value record of the index. The dof list is read by `data()` in `data.cc`.

## Syntax

```
control_reset_dof index dof_0 [dof_1 ...]
control_reset_value_constant index value
```

The value and filter records of the index belong to the same `control_reset_dof` record; see [control_reset_dof](control_reset_dof.md) for all value records and [control_reset_family](control_reset_family.md) for the node filters.

`control_reset_dof` is an INTEGER record of variable length, as `db_records_initialize()` in `db_records.cc` defines it.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index. The reset acts in the control step of this index. |
| `dof_0 ...` | One or more negative dof labels, for example `-sigxx`, `-sigyy`, `-sigzz` or `-hisv0`. Every listed dof is reset. |

## Example

```tochnog
(
Reset three stress dofs to a constant value in one record.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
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
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_reset_dof 20 -sigxx -sigyy -sigzz
control_reset_value_constant 20 -100.
control_timestep 10 0.05 0.05
target_item 1 -node_dof 4 -sigyy
target_value 1 -100. 1.e-6
target_item 2 -node_dof 4 -sigzz
target_value 2 -100. 1.e-6
check_combination -no
end_data
```

Control index 20 has no time steps, so the reset runs once, after the time steps of index 10, and all three listed dofs of node 4 end at -100.

## Notes

- The rule is the same for every value variant of [control_reset_dof](control_reset_dof.md): a constant, a dof table and the spatial distributions all apply to every dof listed in the record.
- A reset at an index without a `control_timestep` acts once; it is not repeated at later steps.

## Differences with the Professional version

- The GNU applies a `control_reset_dof` record whose control index also carries a `control_timestep` at every step. The Professional rejects the input. Id: `RESET-TS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_reset_dof](control_reset_dof.md)
- [control_reset_family](control_reset_family.md)
