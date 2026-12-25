# materi_plasti_hypo_history

Initialization record that adds the eight hypoplasticity history variables to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_hypo_history` is an initialization record. It adds eight
scalar history dofs to the `node_dof` records for the hypoplasticity
models, with the dof names `hyhis0` .. `hyhis7`. No value follows the
keyword: the number of variables is fixed at eight.

The variables and their meaning are:

| Dof | Meaning |
|---|---|
| `hyhis0` | Void ratio e. |
| `hyhis1` | Size of the accepted substep of the step. |
| `hyhis2` | Mobilized friction angle, see below. |
| `hyhis3` | Size of the stiffness tangent, see below. |
| `hyhis4` | Structure (sensitivity) s of clay models. |
| `hyhis5` | Overconsolidation ratio. |
| `hyhis6` | Density index. |
| `hyhis7` | Intergranular strain ratio rho. |

Slots 0 and 4 are the input state of the clay laws: the void ratio is
read from `hyhis0` and the structure from `hyhis4`. Slots 1, 2, 3, 5, 6
and 7 are written by the law for post-processing only and are not read
back.

The variables use the same dof block as `materi_history_variables`: a second
history initialization in the same input replaces the dof index of the
first, so declare only one. The group records
of the hypoplastic laws accept either this record or
`materi_history_variables`, and require `materi_stress`.

## Syntax

```
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
end_initia
```

The record takes no index and no value.

The initial void ratio is set with a reset, usually together with the
initial stress:

```
control_reset_dof             1  -sigxx -sigyy -sigzz
control_reset_value_constant  1  -200.
control_reset_dof             2  -hyhis0
control_reset_value_constant  2  0.6
```

## Parameters

| Parameter | Meaning |
|---|---|
| `hyhis0` .. `hyhis7` | The eight scalar history dofs added to the node records. |

## Example

A biaxial test on Karlsruhe sand with the von Wolffersdorff law
(`group_materi_plasti_hypo_wolffersdorff`), constant lateral stress of
200 kPa, axial compression at 1 unit per time, in four steps of 0.001:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
end_initia
node 1  0.00 0.00
node 2  1.00 0.00
node 3  0.00 1.00
node 4  1.00 1.00
element 1 -quad4 1 2 3 4
geometry_line 0  0.00 0.00 0.00 1.00 1.e-5
geometry_line 1  0.00 0.00 1.00 0.00 1.e-5
geometry_line 2  0.00 1.00 1.00 1.00 1.e-5
geometry_line 3  1.00 0.00 1.00 1.00 1.e-5
force_edge_normal_geometry   0  -geometry_line 3
force_edge_normal            0  -200.
bounda_dof 0  -geometry_line 0 -velx
bounda_time    0  0. 0. 1.e10 0.
bounda_dof 1  -geometry_line 1 -vely
bounda_time    1  0. 0. 1.e10 0.
bounda_dof 2  -geometry_line 2 -vely
bounda_time    2  0. -1. 1.e10 -1.
group_type           0  -materi
group_materi_memory  0  -total_linear
group_materi_plasti_hypo_wolffersdorff 0 30. 5800.e3 0.28 0.84 0.53 1.00 0.13 1.05
post_point 1 0.05 0.05
control_reset_dof                        1  -sigxx -sigyy -sigzz
control_reset_value_constant             1  -200.
control_reset_dof                        2  -hyhis0
control_reset_value_constant             2  0.6
control_timestep 20 0.001 0.004
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -367.744 1.e-3
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 0.595126 1.e-5
target_item 2 -post_point_dof 1 -hyhis2
target_value 2 16.8224 1.e-3
target_item 3 -post_point_dof 1 -hyhis6
target_value 3 0.623652 1.e-5
end_data
```

After the four steps the void ratio `hyhis0` has fallen from 0.6 to
0.595126, the axial stress `sigyy` is -367.744, the mobilized friction
angle `hyhis2` is 16.8224 degrees and the density index `hyhis6` is
0.623652.

## Notes

- The dof names `hyhis0` .. `hyhis7` are the names of the Professional
  program and work in `target_item`, `post_point_dof`, plot filters and
  control resets.
- The legacy `materi_history_variables` layout keeps the void ratio in
  slot 6 and the structure in slot 7; the Masin clay laws read the void
  ratio from `hyhis0` and the structure from `hyhis4` when this record
  is used.
- With `group_materi_plasti_hypo_wolffersdorff` the post-processing
  slots hold the mobilized friction angle of the midpoint stress of the
  last substep in `hyhis2`, the size `sqrt(Mijkl Mijkl)` of the tangent
  of the last substep in `hyhis3`, the density index (ec - e)/(ec - ed)
  of the end-of-step state in `hyhis6`, and the intergranular ratio
  `|delta|/R` capped at 1 in `hyhis7` when the intergranular strain is
  active.
- With `materi_plasti_hypo_substepping -no` the friction angle is that
  of the start-of-step stress and `hyhis1` is the whole time step.
- The Masin laws fill `hyhis2` with the mobilized friction angle of the
  start stress, `hyhis3` with the size of the tangent, `hyhis5` with the
  overconsolidation ratio and `hyhis7` with the intergranular ratio when
  the intergranular strain is active. `hyhis1` is the substep of the
  scheme: for the basic Masin law without the common substepping it is
  the time step divided by 32 fixed Runge-Kutta substeps.

## Differences with the Professional version

- In a step that starts with a tensile principal stress and with
  `materi_plasti_hypo_substepping -no`, the Professional leaves a stale
  value in `hyhis2` (its stress routine returns early without writing
  the slot); the GNU writes the angle of the start-of-step stress. See
  the `HYPO-NO-HYHIS2-TENSION` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- No other difference is listed for these slots. Where the hypoplastic
  time integration differs between the programs, the slots written by
  the last substep differ with it (see
  [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)).

## See also

- [group_materi_plasti_hypo_wolffersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md)
- `materi_strain_intergranular`
- [materi_history_variable](materi_history_variable.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2026-12-06: post-processing slots of von Wolffersdorff aligned with
  the Professional (audit `K14`): `hyhis2` angle of the midpoint stress
  of the last substep, `hyhis3` tangent size, `hyhis6` density index,
  `hyhis7` intergranular ratio.
- 2026-12-13: with `-no`, `hyhis2` and `hyhis6` follow the Professional
  (`HYPO-NO-HYHIS` resolved, `HYPO-NO-HYHIS2-TENSION` added).
- Tests: corpus `hypo1` .. `hypo13`,
  `test-2026/hypo_masin_history_slots1`, `hypo_niemunis_history_slots1`,
  `materi_plasti_hypo_substepping1`.
