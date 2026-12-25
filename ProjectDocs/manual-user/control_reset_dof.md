# control_reset_dof

Resets one or more nodal dofs to a value that is constant, depends on another dof, or depends on the space coordinates.

**Status:** complete

## Description

`control_reset_dof` names the nodal dofs that are overwritten with a new value in the control step of its own control index. A record may list several dofs; every listed dof receives the reset value.

The reset value is built from up to three parts, which are added:

1. a constant, from `control_reset_value_constant`;
2. the value of another dof through a table, from `control_reset_value_dof` and `control_reset_value_dof_diagram`;
3. any of the spatial distributions `control_reset_value_linear`, `_power`, `_square_root`, `_exponent`, `_logarithmic` and `_logarithmic_second` and the table `_multi_linear`.

All value records of the index are combined; they are not alternatives. Without any value record the new value is 0.

How the value is applied is set by `control_reset_value_method`: `-use` (the default) overwrites the dof with the value, `-add` adds the value to the current dof value, and `-multiply` multiplies the current dof value with it.

Use it to give a model a start state before the time steps, for example a geostatic stress field that grows with depth, or a void ratio that follows the vertical stress. The reset may be limited to part of the mesh with `control_reset_geometry`, `control_reset_node` and `control_reset_element_group`; see [control_reset_dof_scoping](control_reset_dof_scoping.md) for the application at the control index and
[control_reset_family](control_reset_family.md) for the filters.

The record is read in `data()` in `data.cc`, which runs at every step start.

## Syntax

```
control_reset_dof index dof_0 [dof_1 ...]
control_reset_value_constant index value
control_reset_value_dof index dof
control_reset_value_dof_diagram index dof_value_0 value_0 [dof_value_1 value_1 ...]
control_reset_value_method index method
control_reset_value_linear index ax ay az
control_reset_value_power index ax bx ay by az bz
control_reset_value_square_root index ax bx cx ay by cy az bz cz
control_reset_value_exponent index ax bx cx dx ex ...
control_reset_value_logarithmic index ax bx cx dx ex ...
control_reset_value_logarithmic_second index ax bx cx dx ex fx gx ...
control_reset_value_multi_linear index z_0 value_0 [z_1 value_1 ...]
```

The value records take the index of the `control_reset_dof` record. The spatial records carry one group of coefficients per space dimension, in the order x, y, z; in two dimensions the z group is left out, in one dimension only the x group is given.

`control_reset_dof` is an INTEGER record of variable length. `control_reset_value_constant` is a DOUBLE PRECISION record of one value (fixed length 1); `_dof_diagram` and the spatial records are DOUBLE PRECISION records of variable length; `control_reset_value_dof` and `_method` are INTEGER records of one value. See `db_records_initialize()` in `db_records.cc` and the default `fixed_length` in `database.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the reset. All value records of the reset use the same index. |
| `dof_0 ...` | One or more nodal dofs to reset, written as negative dof labels, for example `-sigyy`, `-disy` or `-hisv0`. Every listed dof is reset. |

The value records have these parameters:

| Record | Value |
|---|---|
| `control_reset_value_constant` | One DOUBLE PRECISION value, the constant part of the reset value. Default 0 when the record is absent. |
| `control_reset_value_dof` | One negative dof label whose value at the point is the argument of the table. |
| `control_reset_value_dof_diagram` | Pairs `dof_value value` of a table, linearly interpolated. |
| `control_reset_value_method` | `-use` (default), `-add` or `-multiply`. |
| `control_reset_value_linear` | `ax x + ay y + az z`. One coefficient per dimension. |
| `control_reset_value_power` | `ax x^bx + ay y^by + az z^bz`. Two coefficients per dimension. |
| `control_reset_value_square_root` | `ax sqrt(|bx x + cx x^2|) + ...`. Three coefficients per dimension. |
| `control_reset_value_exponent` | `ax exp((bx + cx x)/(dx + ex x)) + ...`. Five coefficients per dimension. A zero denominator stops the run with an error. |
| `control_reset_value_logarithmic` | `ax ln((bx + cx x)/(dx + ex x)) + ...`. Five coefficients per dimension. A zero denominator or a non-positive argument stops the run with an error. The name `control_reset_value_logarithmic_first` is accepted as an alias. |
| `control_reset_value_logarithmic_second` | `(ax + bx) exp(cx ln(|dx (x + ex)/fx|)) + gx + ...`. Seven coefficients per dimension. |
| `control_reset_value_multi_linear` | Pairs `z value` of a table, linearly interpolated, against the vertical coordinate: x in one dimension, y in two, z in three. |

## Example

```tochnog
(
Reset the vertical stress dof to a constant value after the timesteps.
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
control_reset_dof 20 -sigyy
control_reset_value_constant 20 -100.
control_timestep 10 0.05 0.05
target_item 1 -node_dof 4 -sigyy
target_value 1 -100. 1.e-6
check_combination -no
end_data
```

The control index 20 carries no time steps, so the reset runs once, after the time steps of index 10; the target checks that `sigyy` of node 4 is -100.

## Notes

- The value is the sum of the constant, the dof table and all active spatial distributions; the method `-use`, `-add` or `-multiply` applies to that sum.
- A reset whose control index also carries a `control_timestep` is applied at every step; see [control_reset_dof_scoping](control_reset_dof_scoping.md).
- With `materi_displacement_relative` a reset of a displacement dof also zeroes the relative displacement reference.
- A constant reset of a normal stress dof (`-sigxx`, `-sigyy` or `-sigzz`) with method `-use` also presets the matching interface elements: for interface elements whose normal lies along that axis and whose `group_interface_materi_elasti_stiffness` normal value kn is positive, the normal strain history becomes `value / kn` and the normal stress history becomes the value.
- When `global_element_dof_from_node_dof` is `-no` and `options_element_dof` is `-yes`, the reset also writes the integration-point dofs of the initialised continuum elements whose nodes are all reset.

## Differences with the Professional version

- A reset whose control index also carries a `control_timestep` is applied at every step; the Professional rejects the input. Id: `RESET-TS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_reset_dof_scoping](control_reset_dof_scoping.md)
- [control_reset_family](control_reset_family.md)
