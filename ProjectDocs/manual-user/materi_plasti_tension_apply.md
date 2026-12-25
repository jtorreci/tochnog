# materi_plasti_tension_apply

Switch that discards the tension-plasticity data of the input, globally or for one control index.

**Status:** complete

## Description

`materi_plasti_tension_apply -no` makes the program ignore the tension
plasticity of the input: the tension yield surface and the direct tension
cut-off are not read, so a model runs as if those records were absent. It is
useful to compare a model with and without its tension limit without editing
the group records.

The switch is tested in `plasti_rule()` (`plasti.cc`), in
`multi_surface_dir()`, `materi_direct_full_mc()` and
`materi_direct_cutoff()` (`stress.cc`: the tension part of the cone laws
and the direct cut-off). With `-no` these records have no effect:

- `group_materi_plasti_tension` (the principal-stress tension yield surface)
  and its companion `group_materi_plasti_tension_norm`;
- `group_materi_plasti_tension_direct` (the direct tension cut-off) and its
  companions `group_materi_plasti_tension_direct_wall`,
  `group_materi_plasti_tension_direct_visco`,
  `group_materi_plasti_tension_direct_normal` and
  `group_materi_plasti_tension_direct_normal_automatic`.

The Mohr-Coulomb direct cut-off `group_materi_plasti_mohr_coul_direct` stays
active, because it is a distinct record; without a tension cut-off value it
uses its default tensile limit of 0.

## Syntax

```
materi_plasti_tension_apply switch
control_materi_plasti_tension_apply index switch
```

Both records are written in the data part. The global form carries no index;
the control form takes the control index of the timesteps it applies to.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default) applies the tension plasticity, `-no` ignores it |
| `index` | control index of `control_timestep` (control form only) |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_tension 0  1.
control_timestep 0  1. 1.
materi_plasti_tension_apply -no
target_item 0 -node_dof 1 -sigxx
target_value 0 2. 1.e-4
target_item 1 -node_dof 1 -eppxx
target_value 1 0. 1.e-6
end_data
```

The bar has `sigxx` 2 and `eppxx` 0: it stays elastic. Without the switch the
tensile stress stops at the limit, `sigxx` 1 and `eppxx` 0.5.

## Notes

- The value is read at every material evaluation of every step, so the
  record may be written anywhere in the data part, after the group records.
  Since the global record is not indexed, the value at index 0 is used.
- A `control_materi_plasti_tension_apply` record takes precedence over the
  global record for the timesteps of its control index: `materi_apply_gate_off()`
  in `general.cc` reads the global value first and then overwrites it with the
  control value of the current control index (`ICONTROL`). Without a control
  record for that index the global value applies.
- Plastic strains already accumulated are not erased: the switch stops the
  yield and flow rules, it does not reset a nodal dof.
- Only the tension records are gated. An initialisation record of this
  family, such as `materi_strain_plasti_tension`, is still accepted and its
  dofs stay at 0 while the tension law is ignored.
- `group_materi_plasti_druckprag_tensionlimit` and
  `group_materi_plasti_druckprag_tensioncutoff` remove the cone of the
  drucker-prager law; they are not tension data and the switch does not
  affect them.

## Differences with the Professional version

None known for the switch. The tension laws it ignores have their own
differences in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md):
row `TENSION-NORM` (the GNU-only norm criterion of
`group_materi_plasti_tension_norm`) and row `TENSION-CORNER` (the return at
the tension corner).

## See also

- [control_timestep](control_timestep.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [materi_plasti_visco_apply](materi_plasti_visco_apply.md)

## History

F5: both forms now ignore every tension record; before, the control form
reached only `group_materi_plasti_tension_direct`. Verified against the
Professional 02-08-2026 with the suite inputs
`materi_plasti_tension_apply1`, `materi_plasti_tension_apply2` and
`control_materi_plasti_tension_apply_yield1`, and with the example above.
