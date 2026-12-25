# materi_stress_pressure_history

Running maximum of the absolute pressure, kept as a scalar dof.

**Status:** complete

## Description

`materi_stress_pressure_history` is an initialization keyword. It adds one scalar dof to the node records, holding
the largest absolute pressure the node has reached during the calculation. At the end of each step the pressure is
formed from the recovered stress components, `p = -(sigxx + sigyy + sigzz)/3`, so compression is positive, and the
dof is raised to `|p|` when the current pressure is the new maximum.

The dof stays at the peak while the pressure falls: unloading and reloading below the peak do not change it. It is
the quantity an unloading stiffness switch needs, and its consumer is
[group_materi_elasti_stress_pressure_history_factor](group_materi_elasti_stress_pressure_history_factor.md), which
scales the elastic stiffness by a factor while the pressure is below the stored maximum.

`materi_stress` must be initialized together with this record, because the pressure is read from the stress dofs.
Without it the run stops with `Error: materi_stress should be initialized.`

## Syntax

In the initialization part, together with the mechanical dofs:

```
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
materi_stress_pressure_history
```

The keyword is a switch: it has no index and no values.

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | Switching record, read in the initialization part. |

The dof label is `sph`.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_velocity_integrated
materi_displacement
materi_strain_total
materi_stress
materi_stress_pressure_history
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  0. -1. 0.5 -1. 1. 1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
control_timestep 0  0.5 1.
target_item 0 -node_dof 2 -sph
target_value 0 0.333333 1.e-5
end_data
```

The bar is compressed to a strain of -0.5, giving `sigxx = -1`, and unloaded in the second step. The pressure peak
is `|p| = 1/3 = 0.333333`; the target checks that `sph` still reports that value at the end of the unloaded step.

## Output

The dof is written to the node records under the label `sph`. It can be read with `target_item -node_dof`,
`post_point_dof` and the usual node output files.

## Notes

- The pressure is taken from the recovered nodal stress, not from the integration points, and is refreshed after
  the solution of the step.
- The dof is written only when `materi_stress` is present; the input check already refuses the combination without
  it.
- `materi_plasti_hardsoil_history` stores the same kind of pressure maximum for the hardening-soil model, but
  under its own dof label `hshis` and its own index. The two records are independent.

## Differences with the Professional version

No known differences.

## See also

- [group_materi_elasti_stress_pressure_history_factor](group_materi_elasti_stress_pressure_history_factor.md)
- [materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md)
- `materi_stress`
