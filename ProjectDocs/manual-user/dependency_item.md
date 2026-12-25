# dependency_item

Makes the values of a real `group_*` record depend on a dof, a pressure item, the current time or the space through a multi-linear diagram.

**Status:** complete

## Description

`dependency_item index data_item element_group dof n` makes a real record of `element_group` depend on the value `dof` through the multi-linear diagram of `dependency_diagram` with the same index. The modifiers with the same index refine the rule: `dependency_method`, `dependency_type`, `dependency_number` and `dependency_geometry`.

`get_group_data()` in `group.cc` evaluates the diagram and combines the result with the record value when the element data is read. The diagram value is the dependency value at the current integration point (a dof value of the current iteration), the total, static or dynamic pore pressure, or the time at the end of the step for `-time_current`. The record that is made dependent must be specified itself for the group when the method is `-multiply`, and when `element_group` is `-all`, which only changes groups that have the record.

The dependency is available for real (`DOUBLE_PRECISION`) records. The record values of the group are read only when the target record is of type DOUBLE PRECISION.

Other consumers of the record:

- `failure()` in `failure.cc` treats a `group_materi_failure_*` record that is the `data_item` of a `dependency_item` as an active failure criterion.
- `linear_calculation_apply_transform()` in `general.cc` deletes the `dependency_item` and `dependency_diagram` records whose dependency is a dof; a dependency on `-time_current` is kept.

## Syntax

```
dependency_item index data_item element_group dof n
dependency_diagram index x_0 ... x_{n-1} value_0 ... value_{n-1} [value_row_1 ...]
dependency_method index -use|-multiply
dependency_type index -cosinus|-sinus|-tangent
dependency_number index number|-all
dependency_geometry index geometry_item geometry_index
```

`dependency_item` is an INTEGER record of four values and requires a `dependency_diagram` of the same index. `dependency_diagram` is a DOUBLE PRECISION record of variable length. `dependency_method`, `dependency_type` and `dependency_number` are INTEGER records of one value; `dependency_geometry` is an INTEGER record of two values. Each modifier requires a `dependency_item` of the same index. See `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Dependency index, shared by `dependency_item`, `dependency_diagram` and the modifiers. |
| `data_item` | Negative name of the real `group_*` record to make dependent, for example `-group_materi_elasti_young` or `-group_materi_plasti_mohr_coul`. |
| `element_group` | Element group of the record, or `-all`: every group that has the record itself. |
| `dof` | Negative dof label (for example `-temp` or `-velx`), `-time_current`, or `-to_pres`, `-st_pres` or `-dy_pres` in a model with `groundflow_pressure`. |
| `n` | Number of dependency values in one row of the diagram. At least 2. |
| `x_0 ... x_{n-1}` | First row of `dependency_diagram`: the dependency values, from low to high. |
| `value_0 ...` | The record values, `n` per row. One row applies to every value of the record; several rows give one row per value of the record, in order. |
| `method` | `dependency_method`: `-use` (default): the diagram value replaces the record value. `-multiply`: the diagram value multiplies the record value. |
| `type` | `dependency_type`: no type (default), `-cosinus`, `-sinus` or `-tangent`. With `-use` the diagram value is taken as the cosinus, sinus or tangent and its arc function is the result; with `-multiply` the diagram value multiplies the cosinus, sinus or tangent of the record value and the arc function of the product is the result. |
| `number` | `dependency_number`: the number of the record value that is dependent, 0 for the first, or `-all` (default) for every value. |
| `geometry_item`, `geometry_index` | `dependency_geometry`: a geometry entity. Only the elements inside it use the dependency; the `geometry_method` of that geometry selects `-all` (default), `-any` or `-average`, see [element_geometry_selection](element_geometry_selection.md). |

## Example

```tochnog
(
Young's modulus of group 0 multiplied by a time diagram.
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
geometry_line 1 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
bounda_dof 1 -geometry_line 3 -vely
bounda_time 1 0. 0. 1. -0.01
dependency_item 1 -group_materi_elasti_young 0 -time_current 2
dependency_diagram 1 0. 1. 1. 3.
dependency_method 1 -multiply
control_timestep 0 1. 1.
end_data
```

The diagram rises from 1 at t = 0 to 3 at t = 1; at the end of the step the Young's modulus of the block is 3000 (1000 times the diagram value 3). With `dependency_method 1 -use` the modulus is the diagram value itself.

## Notes

- Inside a row the diagram is interpolated linearly between the dependency values and is constant outside the given range; the dependency values must increase (`dependency_interpolate()` in `group.cc`).
- The trigonometric functions are evaluated in radians; angle records such as the Mohr-Coulomb friction angle are in radians.
- With `dependency_number` the row of that value is used; when the diagram has only one row, that row is used for every value.
- The result can be inspected with `print_group_data`; see [element_print_group_data_values](element_print_group_data_values.md).
- An input error `Error detected for data item : <record>` stops the run for:
  - `dependency_item`: `n` below 2, or a `dof` that is neither a dof label, `-time_current` nor a pressure item.
  - `dependency_diagram`: a length that is not a multiple of `n`, no row, a row count that differs from the number of values of the record with `-all`, a row index beyond the row count, or dependency values that do not increase.
  - `dependency_method`: a value other than `-use` or `-multiply`, or `-multiply` on a record that is not specified for the group.
  - `dependency_number`: a negative number other than `-all`, or a number beyond the number of values of the record.
  - `dependency_type`: a value other than `-cosinus`, `-sinus`, `-tangent`, or a `-cosinus` / `-sinus` value outside [-1, 1].

## Differences with the Professional version

- A `-time_current` diagram is evaluated at the end of the step in the GNU and in the middle of the step in the Professional; with `-total_linear` the Professional also sums the stress increments of the steps, each with the modulus of its step. Id: `DEPENDENCY-TIME`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A `-sinus` or `-cosinus` value outside [-1, 1] is an input error in the GNU; the Professional stops with a NaN error. Id: `DEPENDENCY-TYPE-RANGE`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [dependency_apply](dependency_apply.md)
- [control_dependency_apply](control_dependency_apply.md)
- [element_geometry_selection](element_geometry_selection.md)
- [element_print_group_data_values](element_print_group_data_values.md)
- [linear_calculation_apply](linear_calculation_apply.md)
