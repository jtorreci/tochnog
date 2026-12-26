# materi_failure_apply

Global switch that ignores all element failure data of the input file.

**Status:** complete

## Description

`materi_failure_apply` turns the element failure criteria off without removing
their records. With `-no` no new element failure is detected: the failure
records of the groups (`group_materi_failure_rupture`,
`group_materi_failure_crunching`, `group_materi_failure_void_fraction` and
the criteria that read a plastic or damage dof) are not evaluated, no element
is marked for deletion, and the results are those of the same model without
the failure records.

The record is the global (no index) form of `control_materi_failure_apply`,
which applies to the time steps of one `control_timestep` index.

## Syntax

```
materi_failure_apply -yes|-no
control_materi_failure_apply index -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | The failure criteria are evaluated. This is the default also when the record is absent. |
| `-no` | The failure data of the input file is ignored. |
| `index` | (`control_materi_failure_apply` only) the `control_timestep` index whose time steps the switch applies to. Required. |

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 2 0
node 6 2 1
element 1 -quad4 1 2 3 4
element 2 -quad4 2 5 4 6
element_group 1 0
element_group 2 1
group_type 0 -materi
group_type 1 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_young 1 1000
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_failure_rupture 0 2.e-4 0.1
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 3 -velx
bounda_time 1 0.
bounda_dof 2 5 -velx
bounda_time 2 2.e-3
bounda_dof 3 6 -velx
bounda_time 3 2.e-3
bounda_dof 4 1 -vely
bounda_time 4 0.
bounda_dof 5 3 -vely
bounda_time 5 0.
control_timestep 0 0.1 0.5
materi_failure_apply -no
target_item 0 -node_dof 3 -sigxx
target_value 0 0.5 1.e-6
end_data
```

Two `-quad4` elements in a row; only group 0, the left element, carries a
`group_materi_failure_rupture` record with a strain limit of 2e-4. The model
reaches a strain of 5e-4. With the switch off the element is not deleted and
`sigxx` is the elastic value `1000 * 5e-4 = 0.5`. Look at the `-sigxx` target;
the same input without `materi_failure_apply -no` marks element 1 as failed
and gives 0.3 at node 3.

## Output

None of its own. With the switch off no `element_delete_times` record is
created and no element is deleted.

## Notes

- Precedence: the `control_materi_failure_apply` record of the current time
  step overrules the global `materi_failure_apply`; the default is `-yes`.
  Both records are resolved by `materi_apply_gate_off()` (`general.cc`), used
  in `failure()` (`failure.cc`).
- Elements that failed in an earlier time step keep their deletion schedule
  when a later time step switches the criteria off; only the detection of new
  failures is disabled.
- The failure switch does not change the damage evolution: they are two
  independent switches (`materi_damage_apply` for damage).
- `control_materi_failure_apply` takes an index. Its unindexed form is an
  input error; use `materi_failure_apply -no` for the global switch.
- Each element is checked against the failure criterion of its own group; an
  element whose group has no failure record never fails. A failed element with
  `delete_time` 0 is deleted in the step it fails, and a model whose elements
  are all deleted runs on without elements.

## Differences with the Professional version

- **`control_materi_failure_apply` index; element failure run** (`FAIL-IDX`,
  class A, deliberate divergence): the GNU follows the manual and reads the
  indexed record `control_materi_failure_apply index -yes|-no`. The
  Professional binary accepts the record only without an index (the indexed
  form stops with `I do not know : -no`) and stops with `Program error
  detected for data item: element_rhside_delete` as soon as an element fails.
  Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_failure_crunching](group_materi_failure_crunching.md)
- [group_materi_failure_void_fraction](group_materi_failure_void_fraction.md)
- [materi_damage_apply](materi_damage_apply.md)

## History

- 2026-12-26 (C230): an element of a group without a failure record no longer
  takes the criterion value of the element checked before it, `delete_time` 0
  deletes at once instead of storing a 0/0 factor, and deleting every element
  no longer stops with a segmentation fault. Guarded by the suite inputs
  `failure_group_reset`, `failure_delete0_1d` and `failure_delete_all_1d`.
