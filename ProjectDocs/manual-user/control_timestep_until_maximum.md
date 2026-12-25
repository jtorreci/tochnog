# control_timestep_until_maximum

Upper bound of the watched values of `control_timestep_until_data`: a value above it ends the time span.

**Status:** complete

## Description

`control_timestep_until_maximum` holds the upper bound of every data item that
[control_timestep_until_data](control_timestep_until_data.md) watches at the same control index. The values
are in the order of the triples of `control_timestep_until_data`: the first value belongs to the first triple,
the second value to the second triple, and so on. There must be exactly one value per watched item.

After a time step of the control index the program compares each watched value with its bounds. When a value
is larger than the bound given here, the step just finished is the last step of the current time span of the
`control_timestep` record, and the calculation continues with the next pair or the next control index. When
the value stays at or below the bound, the time steps go on.

The record is required wherever `control_timestep_until_data` is used, also when only the lower bound can end
the time span; write a value above anything the item can reach, for example `100.`. Without the record, the
run stops with

```
Error detected for data item : control_timestep_until_maximum
Error detected for record : <index>
```

## Syntax

```
control_timestep_until_maximum <index> <maximum_0> [<maximum_1> ...]
```

`index` is the control index of the `control_timestep_until_data` record. The values are double precision, one
per triple of the `control_timestep_until_data` record at that index; the record holds up to ten values.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the `control_timestep_until_data` record. |
| `maximum_i` | Upper bound of watched item `i`, in the unit of that value. A value above it ends the time span. |

## Example

```tochnog
(
One quad4 in tension; the time steps of index 0 stop when sigyy of node 4
rises above 0.5, and index 1 runs its two steps.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -vely
bounda_dof 2 3 -velx
bounda_dof 3 4 -vely
bounda_time 3 0 0 1 0.01
bounda_dof 4 3 -vely
bounda_time 4 0 0 1 0.01
control_timestep 0 0.1 1.
control_timestep 1 0.1 0.2
control_print_history 0 -node_dof 4 -sigyy
control_print_history 1 -node_dof 4 -sigyy
control_timestep_until_data 0 -node_dof 4 -sigyy
control_timestep_until_minimum 0 -100.
control_timestep_until_maximum 0 0.5
end_data
```

The file `node_dof_4_sigyy.his` has five rows: 0.1 with 0.1, 0.2 with 0.3, 0.3 with 0.6 from index 0, then
0.4 with 1.0 and 0.5 with 1.5 from index 1. The value 0.6 of the step at t = 0.3 is above the bound of 0.5,
so index 0 ends there.

## Notes

- The number of values must equal the number of triples of `control_timestep_until_data`. A mismatch in the
  maximum count stops the run with the error on `control_timestep_until_maximum`; a mismatch in the minimum
  count, or a list of watched items whose length is not a multiple of 3, stops with the error on
  `control_timestep_until_minimum`.
- The comparison is strict: a value equal to the maximum stays in the range.
- The record is read in `control_timestep_until_reached()` in `top.cc`. The definition is
  `CONTROL_TIMESTEP_UNTIL_MAXIMUM` in `db_records.cc` (`db_records_initialize()`).

## Differences with the Professional version

No known differences.

## See also

- [control_timestep_until_data](control_timestep_until_data.md)
- [control_timestep_until_minimum](control_timestep_until_minimum.md)
- [control_timestep](control_timestep.md)
- [bounda_time_until_data](bounda_time_until_data.md)
