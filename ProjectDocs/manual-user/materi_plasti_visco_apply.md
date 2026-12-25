# materi_plasti_visco_apply

Switch that discards the viscoplastic data of the input, globally or for one control index.

**Status:** complete

## Description

`materi_plasti_visco_apply -no` makes the program ignore the viscoplastic
rate laws of the input: the plastic return becomes rate independent, as in a
model without viscoplastic records. It is useful to compare a rate-dependent
model with its rate-independent twin without editing the group records.

The switch is tested in `set_stress()` (`stress.cc`), after the
viscoplastic group records have been read: a `-no` clears the viscoplastic
flag and the per-model selection. With `-no` these
records have no effect:

- `group_materi_plasti_visco_power` (power law, `eta p` and an optional
  reference stress);
- `group_materi_plasti_visco_power_name` and
  `group_materi_plasti_visco_power_value` (per-model power data);
- `group_materi_plasti_visco_exponential` (exponential law, `gamma alpha`);
- `group_materi_plasti_visco_exponential_name` and
  `group_materi_plasti_visco_exponential_values` (per-model exponential
  data), and with them
  `group_materi_plasti_visco_exponential_limit` (the cap of the exponent
  argument).

## Syntax

```
materi_plasti_visco_apply switch
control_materi_plasti_visco_apply index switch
```

Both records are written in the data part. The global form carries no index;
the control form takes the control index of the timesteps it applies to.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default) applies the viscoplastic data, `-no` ignores it |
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
group_materi_plasti_visco_power 0  1.e-1 1.
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
materi_plasti_visco_apply -no
target_item 0 -node_dof 1 -sigxx
target_value 0 1. 1.e-4
target_item 1 -node_dof 1 -eppxx
target_value 1 1. 1.e-4
end_data
```

The bar stops at the tension limit, `sigxx` 1 with a plastic strain `eppxx`
1. Without the switch the power law relaxes the same step and the bar ends at
`sigxx` 2.66667 and `eppxx` 0.166667.

## Notes

- The value is read at every material evaluation of every step, so the
  record may be written anywhere in the data part, after the group records.
  Since the global record is not indexed, the value at index 0 is used.
- A `control_materi_plasti_visco_apply` record takes precedence over the
  global record for the timesteps of its control index: `materi_apply_gate_off()`
  in `general.cc` reads the global value first and then overwrites it with the
  control value of the current control index (`ICONTROL`).
- The relaxation records of the direct cut-offs keep their effect, because
  they are read outside the switch: `group_materi_plasti_tension_direct_visco`,
  `group_materi_plasti_mohr_coul_direct_visco` and
  `group_materi_plasti_compression_direct_visco`. In a 1D bar with
  `group_materi_plasti_tension_direct` 1 and a relaxation time of 1 over a step
  of 1, `sigxx` is 1.36788 with and without `materi_plasti_visco_apply -no`.
- The viscoplastic branches of other families (for example
  `group_materi_plasti_hypo_niemunis_visco`) belong to their own laws and are
  not gated by this switch.
- Accumulated plastic strains are not reset: only the rate law is switched
  off.

## Differences with the Professional version

None known for the switch. The viscoplastic laws it ignores have their own
differences in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md): rows
`C183-VISCO-RETURN` (the local power-law return is converged on
lambda = eta <f>^p), `C117-VISCO-EXPONENTIAL` (large steps of the
exponential law), `VISCO-EXPONENTIAL-NAME` (the per-model exponential
records, usable in the GNU only) and `C116-VISCO-MULTI-SURFACE` (one active
surface in a group with two plasticity models).

## See also

- [control_timestep](control_timestep.md)
- [group_materi_plasti_visco_power](group_materi_plasti_visco_power.md)
- [group_materi_plasti_visco_power_name](group_materi_plasti_visco_power_name.md)
- [group_materi_plasti_visco_exponential](group_materi_plasti_visco_exponential.md)
- [group_materi_plasti_visco_exponential_name](group_materi_plasti_visco_exponential_name.md)
- [materi_plasti_tension_apply](materi_plasti_tension_apply.md)

## History

Verified against the Professional 02-08-2026 with the suite inputs
`materi_plasti_visco_apply1` and `control_materi_plasti_visco_apply1`, and
with the example above.
