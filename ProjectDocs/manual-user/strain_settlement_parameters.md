# strain_settlement_parameters

Vertical creep strain of a soil after it has been dumped or activated.

**Status:** complete

## Description

`strain_settlement_parameters` adds an extra vertical creep strain to the total strain of the elements of the
selected groups. It models the settlement of a soil that continues to creep after it has been placed: once an
element is active its vertical strain grows with the time elapsed since its activation, following a saturating
power law, and the horizontal strains follow the vertical one through a lateral factor.

The law used per element is

```
eps_vertical(t) = Ar * (t/t_ref)^n / (t_plus + (t/t_ref)^n)
```

with `t` the time since the element became active, `Ar` the reference creep strain rate, `t_plus` a time constant,
`t_ref` a reference time and `n` the power constant. The horizontal creep strain is `lateral_factor` times the
vertical one. Each step adds the increment of this law to the total strain increment.

The record is read in the data part, after the mesh and the material groups.

## Syntax

```
strain_settlement_parameters  <index> <time_global_start> <time_plus> <Ar> <t_ref> <n> <lateral_factor>
strain_settlement_element_group  <index> <group> ...
```

`strain_settlement_parameters` takes one index and six values; the calculation
reads them at index 0. The element group record is optional and indexed too:
without it the creep acts on every element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `time_global_start` | Global time before which the creep does not act. |
| `time_plus` | Time constant in the denominator of the creep law. |
| `Ar` | Reference creep strain rate; 0 switches the creep off. |
| `t_ref` | Reference time of the law; the creep is switched off when it is not positive. |
| `n` | Power constant of the law. |
| `lateral_factor` | Ratio of the horizontal creep strain to the vertical one; 0 gives a one-dimensional settlement. |

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  1 1
node 4  0 1
element 1  -quad4 1 2 3 4
element_group 1  0
geometry_line 1  0. 0. 1. 0. 0.01
geometry_line 2  0. 0. 0. 1. 0.01
geometry_line 3  1. 0. 1. 1. 0.01
bounda_dof 0  -geometry_line 1 -vely
bounda_dof 1  -geometry_line 2 -velx
bounda_dof 2  -geometry_line 3 -velx
group_type 0  -materi
group_materi_elasti_poisson 0  0
group_materi_elasti_young 0  1000
group_materi_memory 0  -total_linear
strain_settlement_parameters 0  0 1 0.01 1 1 0
control_timestep 0  0.1 1
target_item 1  -node_dof 3 -disy
target_value 1  -0.000263158 1.e-6
end_data
```

A square block is held at its base and on its two vertical sides and is free to move at the top; it creeps for one
time unit. The target checks the vertical displacement of the top node, -0.000263158, which is the settlement
produced by the creep law; without the record it is 0.

## Notes

- **The vertical creep is added twice in the three-dimensional case, and a lateral factor also lands on the
  vertical component in two dimensions.** The vertical increment is added to the vertical strain component, and the
  lateral term is then added to that same component as well. In a three-dimensional model the vertical component
  receives the increment twice, so the vertical creep is double. In a two-dimensional model the vertical component
  is the y component and receives `deps * (1 + lateral_factor)`. The horizontal components receive
  `lateral_factor * deps` as intended. With `lateral_factor = 0` in two dimensions, as in the example, the vertical
  creep is applied once. This is a known defect of the implementation.
- The accumulated creep is carried by the total strain dof, so `materi_strain_total` must be initialized for the
  creep to accumulate over the steps.
- The time since activation is taken from the first value of `mesh_activate_gravity_time` when that record is
  present, and from `time_global_start` otherwise. The same activation time is used for every element.
  `mesh_activate_gravity_time_strain_settlement` is accepted in the input but not read by the calculation.
- A parameter can be made to depend on a dof value through the records
  `strain_settlement_diagram <index> dof_0 value_0 ...`,
  `strain_settlement_diagram_dof <index> <dof>` and
  `strain_settlement_diagram_number <index> <n>`; all three are indexed and
  read at index 0. The dof is read at the first node of the element, the table
  gives the parameter value, and `n` selects the parameter: 1 = `time_plus`,
  2 = `Ar`, 3 = `t_ref`, 4 = `n`, 5 = `lateral_factor`.
- The creep acts only after `time_global_start`, and only while the elapsed time since activation is positive.

## Differences with the Professional version

`strain_settlement_parameters` and its companion records are a GNU extension: the Professional binary returns the
unmodified state for the model that exercises them. This is the cluster `K16` in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md), which also lists the other GNU-only records
concerned.

## See also

- [mesh_activate_gravity_time](mesh_activate_gravity_time.md)
- [materi_strain_total_kappa](materi_strain_total_kappa.md)
- `strain_settlement_element_group`, `strain_settlement_diagram`

## History

- The creep law, the group record and the diagram dependence were validated with the inputs `strain_settle` and
  `strain_settle_diag` (2026-08-18).
