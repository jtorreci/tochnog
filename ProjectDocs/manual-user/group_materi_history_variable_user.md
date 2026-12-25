# group_materi_history_variable_user

User routine for the material history variables of an element group, and its parameter list.

**Status:** partial: the distributed `user_materi_history_variable()` routine is a stub that stops the run; the records and their call are complete

## Description

With `-yes`, the material history variables of the group are updated by the user routine
`user_materi_history_variable()` in `user.cc` after the stress update of every integration point.
The history variables are the dofs of `materi_history_variables n` in the initialization part,
named `hisv0` to `hisv(n-1)` in the `node_dof` records. The companion record
`group_materi_history_variable_user_parameters` passes a list of values to the routine.

The routine distributed with the program is a stub: it prints
`Error: routine user_materi_history_variable is not programmed.` and stops the run with exit
status 1. To use `-yes` you must edit the routine and rebuild Tochnog. With `-no` (the default) the
switch does nothing, and the parameters record alone has no effect.

## Syntax

```
group_materi_history_variable_user index switch
group_materi_history_variable_user_parameters index p0 p1 ...
```

One switch record and one parameter record per element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `switch` | `-yes` calls the user routine; `-no` (default) ignores the record. |
| `p0 p1 ...` | Values passed to the routine as its parameter array. |

The switch record has one integer value and no default; when it is absent the switch is `-no`. The
parameter record takes any number of floating-point values, up to the maximum record length; the
number of values read is passed to the routine.

## Example

A single bar element with `E = 1000`, stretched by `0.001`, two history variables declared in the
initialization part and the parameter list `1. 2. 3.` without a `-yes` switch. The parameters alone
change nothing: the node stress is the linear elastic value `sigxx = 1`.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
materi_history_variables 2
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 0.001
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_history_variable_user_parameters 0 1. 2. 3.
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 1. 1.e-9
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the two records: the switch is an integer with
  one value, the parameters are a floating-point list with variable length. `check.cc` `check()`
  has no requirement for them.
- `materi.cc` `materi()` runs once per integration point. After `set_stress()` and
  `materi_stress_null()` it reads the switch; with `-yes` it clears a parameter array, reads
  `group_materi_history_variable_user_parameters` and calls
  `user_materi_history_variable(parameters, nparameters, new_unknowns, old_hisv, new_hisv, new_sig)`.
  The routine reads the parameters, the new unknowns, the old history variables and the new
  stresses, and returns the new history variables.
- `user.cc` `user_materi_history_variable()` is the stub.
- The 2026 manual writes the initialization record as `materi_history_variable n`; `input.cc`
  accepts that name and stores it as `materi_history_variables` (see
  [names_2026_aliases](names_2026_aliases.md)).

## Differences with the Professional version

None known. With the distributed stub both programs stop with the same message, and the parameter
record alone runs unchanged.

## See also

- [names_2026_aliases](names_2026_aliases.md)
