# group_materi_plasti_mpc

Reduces the strength of granular material elements that touch a wall defined by an mpc record.

**Status:** complete

## Description

`group_materi_plasti_mpc` marks an element group as reduced on walls defined by multi-point
constraints. With `group_materi_plasti_mpc index -yes` an element of the group is on a wall when
one of its nodes appears as a positive entry of an `mpc_node_number` record. The switch `-no`
is the default and ignores mpc records.

The strength of an element on a wall is reduced by the factor of
`group_materi_plasti_mpc_factor index factor`. Without that record the factor is `2/3`, the
constant `BOUNDARY_REDUCTION_FACTOR` in `tochnog.h`. If the element is also on a wall through
[group_materi_plasti_bounda](group_materi_plasti_bounda.md), the bounda detection and its factor
win; the mpc scan runs only when no bounda wall was found. The reduction is the same as for the
bounda record: `phi`, `phi_flow` and `c` are multiplied by the factor for Mohr-Coulomb,
hardening-softening and Drucker-Prager, the tensile strength is multiplied for
[group_materi_plasti_tension](group_materi_plasti_tension.md), and the other laws use the factor
as described in [group_materi_plasti_bounda](group_materi_plasti_bounda.md).

## Syntax

```
group_materi_plasti_mpc index -yes|-no
group_materi_plasti_mpc_factor index factor
```

Both records have one value after the integer element-group index: the switch is integer, the
factor is floating point.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-yes` | Mark an element of the group as on a wall when one of its nodes is a positive entry of an `mpc_node_number` record. |
| `-no` | Ignore mpc records for this group; default. |
| `factor` | Reduction factor on the wall; default `2/3`. A factor of zero is allowed and gives a smooth wall. |

## Example

Two quad4 elements. Element 2 has nodes 5 and 6 tied by `mpc_node_number`, so it is on a wall;
the factor record `0.5` reduces its strength, while element 1 keeps the full strength. The
targets check the vertical stress of an element 1 node and an element 2 node.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 2 0
node 6 2 1
element 1 -quad4 1 2 3 4
element 2 -quad4 2 5 4 6
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_plasti_mohr_coul 0 0.5 1. 0.
geometry_line 1 0 0 2 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 2 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.02 100 -0.02
mpc_node_number 0 6 -velx 5 -velx
control_timestep 0 0.1 1.
group_materi_plasti_mpc 0 -yes
group_materi_plasti_mpc_factor 0 0.5
target_item 0 -node_dof 1 -sigyy
target_value 0 -3.37319 1.e-4
target_item 1 -node_dof 5 -sigyy
target_value 1 -1.28742 1.e-4
end_data
```

## Output

No output record of its own; the strength reduction changes the stresses and plastic strains of
the affected elements.

## Notes

- `db_records.cc` `db_records_initialize()` defines the switch as one `INTEGER` value and the
  factor as one `DOUBLE_PRECISION` value, both of class `MATERI` that require `GROUP_TYPE`.
- `group.cc` `group_materi_plasti_boundary_evaluate()` first looks for a wall through
  `group_materi_plasti_bounda`. Only when no bounda wall was found and the group has
  `group_materi_plasti_mpc -yes` does it scan every active `MPC_NODE_NUMBER` record; a positive
  entry that is one of the element nodes sets the wall flag to the mpc value `2`.
- `group.cc` `plasti_wall_factor()` returns `group_materi_plasti_mpc_factor` for a wall found
  through mpc, the bounda factor for a bounda wall, or the constant
  `BOUNDARY_REDUCTION_FACTOR` (`2/3`). The consumers are `plasti.cc` `plasti_rule()` and the
  direct wall factor in `stress.cc`.
- The mpc records that a `-veln` bounda generates internally also count as mpc records; the
  reference Professional binary was not measured for that case.
- Validation inputs: `group_materi_plasti_mpc1.dat` to `group_materi_plasti_mpc4.dat` in
  `validation-suite/test-2026/` (default factor, factor `0.5`, `-no`, and bounda precedence).

## Differences with the Professional version

None known.

## See also

- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [mpc_node_number](mpc_node_number.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [mpc_element_group](mpc_element_group.md)
