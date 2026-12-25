# materi_damage_apply

Global switch that ignores all damage data of the input file.

**Status:** complete

## Description

`materi_damage_apply` turns the damage models of the input file off without
removing their records. With `-no` the damage variable keeps the value it
already has, the stress increment of the step is not scaled by `(1 - d)`, and
the results are those of the same model without any damage record. The switch
is convenient for checking an input file with its damage records left in
place.

The record is the global (no index) form of `control_materi_damage_apply`,
which applies to the time steps of one `control_timestep` index.

## Syntax

```
materi_damage_apply -yes|-no
control_materi_damage_apply index -yes|-no
```

Both records hold one integer and take no `bounda_time` diagram.

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | The damage is evaluated. This is the default, also when the record is absent. |
| `-no` | The damage data of the input file is ignored. |
| `index` | (`control_materi_damage_apply` only) the `control_timestep` index whose time steps the switch applies to. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_elasti
materi_strain_total
materi_stress
materi_damage
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_damage_mazars 0  2.6e-4 1. 15000. 1.2 649. 1.05
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.e-3
control_timestep 0  0.1 0.5
materi_damage_apply -no
target_item 0 -node_dof 2 -dam
target_value 0 0. 1.e-8
target_item 1 -node_dof 2 -sigxx
target_value 1 1.e-3 1.e-9
end_data
```

The bar is stretched to a strain of 5e-4 in five steps with a Mazars damage
record in the group. With the switch off the damage stays at 0 and the stress
is the elastic value `2.0 * 5e-4 = 1.e-3`. Look at the `-dam` and `-sigxx`
targets; the same input without `materi_damage_apply -no` reaches `dam`
0.972676 and `sigxx` 2.73237e-5.

## Output

None of its own. The damage dof `dam` and the stress dofs are printed as
usual: with the switch off `dam` keeps its value.

## Notes

- Precedence: the `control_materi_damage_apply` record of the current time
  step overrules the global `materi_damage_apply`; the default is `-yes`. Both
  records are resolved by one helper (`materi_apply_gate_off()` in
  `general.cc`), used by `damage()` (`damage.cc`) and by `set_stress()`
  (`stress.cc`).
- In a step with the switch off the damage is frozen, not reset: a later step
  with `-yes` continues from the damage reached before. Steps with the switch
  off store the stress of that step as the undamaged state; starting damage
  again from a non-zero damage is not verified against the Professional
  program.
- The failure switch is independent: `materi_failure_apply -no` does not
  change the damage evolution.
- The switch changes only the damage evaluation. It does not remove the
  `materi_damage` dof nor the `materi_strain_elasti` and `materi_stress`
  entries that the damage models require.

## Differences with the Professional version

No known differences.

## See also

- [materi_damage_effective_stress](materi_damage_effective_stress.md)
- [group_materi_damage_mazars](group_materi_damage_mazars.md)
- [materi_failure_apply](materi_failure_apply.md)
