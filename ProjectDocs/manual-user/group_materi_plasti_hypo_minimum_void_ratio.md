# group_materi_plasti_hypo_minimum_void_ratio

Lower bound for the void ratio of the hypoplastic laws.

**Status:** complete

## Description

`group_materi_plasti_hypo_minimum_void_ratio` sets a minimum value for the void ratio that the
hypoplasticity laws store. When the calculated void ratio falls below the minimum, the code replaces
it by the minimum. It is useful in difficult nonlinear calculations where the void ratio becomes
negative in local zones and stops the run; the clamped result must still be checked.

The clamp is applied in `hypo.c` `sigma_()` after the void ratio of each hypoplastic substep is
updated, and in `hypoplas.cc` `hypoplasticity()` after the Masin kernels when they are called outside
`hypo_`. The SANISAND law (`group_materi_plasti_hypo_sanisand`) has its own kernel and does not read
this record.

## Syntax

```
group_materi_plasti_hypo_minimum_void_ratio index minimum_void_ratio
```

The record has one floating-point value after the integer element-group index.

## Parameters

| Parameter | Meaning | Accepted values |
|---|---|---|
| `index` | Integer element-group index. | integer |
| `minimum_void_ratio` | Lowest void ratio allowed in the group. | floating point; no range check |

There is no default record. Without it the clamp is off. The record is stored in `hypoplas.cc`
`hypoplasticity()` with `db_get_if_exists()`; no check of its value is made.

## Example

A von Wolffersdorff quad4 under an oedometric load with initial void ratio `0.6` and minimum
`0.599`. The void ratio would fall below `0.599` without the record; the target checks the final
void ratio and vertical stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
end_initia
node 1 0.00 0.00
node 2 1.00 0.00
node 3 0.00 1.00
node 4 1.00 1.00
element 1 -quad4 1 2 3 4
geometry_line 0 0.00 0.00 0.00 1.00 1.e-5
geometry_line 1 0.00 0.00 1.00 0.00 1.e-5
geometry_line 2 0.00 1.00 1.00 1.00 1.e-5
geometry_line 3 1.00 0.00 1.00 1.00 1.e-5
force_edge_normal_geometry 0 -geometry_line 3
force_edge_normal 0 -200.
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 -geometry_line 2 -vely
bounda_time 2 0. -1. 1.e10 -1.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_plasti_hypo_wolfersdorff 0
  30. 5800.e3 0.28 0.84 0.53 1.00 0.13 1.05
group_materi_plasti_hypo_minimum_void_ratio 0 0.599
post_point 1 0.05 0.05
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -200.
control_reset_dof 2 -hyhis0
control_reset_value_constant 2 0.6
control_timestep 20 0.001 0.04
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -848.563 1.e-2
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 0.606515728 1.e-5
end_data
```

## Output

The clamped value is written back to the void-ratio history slot: `hyhis0` with
[materi_plasti_hypo_history](materi_plasti_hypo_history.md), or `hisv6` with the legacy
`materi_history_variables` layout of the Masin laws. For the von Wolffersdorff and Niemunis laws the
void ratio is the first history slot (`hyhis0`).

## Notes

- `db_records.cc` `db_records_initialize()` defines one `DOUBLE_PRECISION` value with required class
  `GROUP_TYPE`. `hypoplas.cc` `hypoplasticity()` reads it with `db_get_if_exists()` into the
  thread-local `hypo_minimum_void_ratio` and sets `hypo_minimum_void_ratio_on` when the record is
  present.
- `hypo.c` `sigma_()` applies the clamp after it computes the new void ratio from the volumetric
  strain. The same function is used by the von Wolffersdorff, low-angle, Niemunis visco and Masin
  `hypo_` routes. `hypoplas.cc` `hypoplasticity()` applies the same clamp to `new_hisv[e_slot]`
  after the Masin kernels that run outside `hypo_`, including the visco kernels and the legacy
  layout with `e_slot = 6`.
- `group_materi_plasti_hypo_sanisand` (`sanisand.c`) does not use the clamp. The `hyhis6` density
  index is not a void ratio and is not clamped by this record.
- Validation inputs: `group_materi_plasti_hypo_minimum_void_ratio1` (von Wolffersdorff, minimum
  `0.599`) and `group_materi_plasti_hypo_minimum_void_ratio2` (Masin clay, minimum `1.1207`) in
  `validation-suite/test-2026/`.

## Differences with the Professional version

- None measured: in the two validation cases the final vertical stress and void ratio agree with the
  reference Professional binary within about `2e-5` relative. The GNU SANISAND route ignores the
  minimum; the reference Professional was not measured for that law.

## See also

- [group_materi_plasti_hypo_wolfersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [group_materi_plasti_hypo_niemunis_visco](group_materi_plasti_hypo_niemunis_visco.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
