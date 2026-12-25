# group_plasti_apply

Switches the plasticity of one element group off.

**Status:** complete

## Description

`group_plasti_apply` is a switch per element group. With `-no` the
plasticity data of that group are neglected, so the group behaves as an
elastic material; the other groups keep their plasticity. The default is
`-yes`.

The record is read in `set_stress()` (`stress.cc`), which computes the
stress of the material. When the switch is `-no`, the yield-surface laws,
the direct cut-offs and the incremental models of the group fall back to
the elastic response. The plastic strains of the earlier time steps are
kept, so the switch does not reset the history of the group.

A group with `-yes` does not overrule a global `plasti_apply -no` nor a
`control_plasti_apply -no` of the running time step: the global switch
wins.

Use the record to compare a plastic group with an elastic one in the same
analysis, for example to find the load that starts the yield.

The plasticity of trusses, springs, interfaces and beams is not switched by
this record; it is governed by `plasti_apply` alone.

## Syntax

```
group_plasti_apply <index> <switch>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `switch` | `-yes` (the default) to keep the plasticity of the group, `-no` to neglect it. |

## Example

Two identical bars in series, each in its own element group, with a
tension cut-off of 1 in both groups. The plasticity of group 1 is switched
off:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
node 3 0.
node 4 1.
element 2 -bar2 3 4
element_group 2 1
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 1.
bounda_dof 2 3 -velx
bounda_time 2 0.
bounda_dof 3 4 -velx
bounda_time 3 1.
group_type 0 -materi
group_type 1 -materi
group_materi_elasti_young 0 2.0
group_materi_elasti_young 1 2.0
group_materi_memory 0 -total_linear
group_materi_memory 1 -total_linear
group_materi_plasti_tension 0 1.
group_materi_plasti_tension 1 1.
group_plasti_apply 1 -no
control_timestep 0 0.5 0.5
control_timestep 1 1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 1. 1.e-6
target_item 1 -node_dof 3 -sigxx
target_value 1 3. 1.e-6
end_data
```

The bar of group 0 yields at the tension limit of 1, so its stress is
`sigxx` = 1, while the bar of group 1 stays elastic with `sigxx` = 3.

## Differences with the Professional version

- No difference was measured for this record.
- A group with a single value for `group_truss_plasti` behaves
  differently: the Professional accepts it and the GNU reads the value as
  both limits. See the `TRUSS-PLASTI-ONE-VALUE` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [plasti_apply](plasti_apply.md)
- [control_plasti_apply](control_plasti_apply.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
