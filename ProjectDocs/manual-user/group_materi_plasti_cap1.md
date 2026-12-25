# group_materi_plasti_cap1

Cap plasticity model for high-pressure compaction of granular materials.

**Status:** complete

## Description

`group_materi_plasti_cap1` adds a cap yield surface to an element group. It limits the mean
pressure while a shear plasticity law of the same group (for example
[group_materi_plasti_druckprag](group_materi_plasti_druckprag.md) or
[group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)) limits the deviatoric stress. The
plastic driver evaluates every plastic law of the group and activates the law with the largest yield
function value.

With `p` the mean stress positive in compression, `q` the deviatoric stress invariant, `c` the
cohesion, `phi` the friction angle in radians and `pc` the cap pressure of the history variable, the
cap surface is

```
f = q^2 / M^2 + p_star * (p_star - pc_star)
p_star  = p  + c*cot(phi)
pc_star = pc + c*cot(phi)
```

The flow rule is associative (`f_flow = f_yield`); the plastic flow direction is computed by the
standard driver with central differences of the yield function.

The cap pressure `pc` is carried by the scalar history variable of
[materi_plasti_cap1_history](materi_plasti_cap1_history.md), dof name `c1his`. The stored value is
`c1his = -pc <= 0` and the initial value is read without regard to its sign. The cap hardens with
the plastic volumetric compression of the step:

```
deps_p_cv = max(0, -trace(inc_epp))
new_pc = old_pc + deps_p_cv * K_ref / (lambda_star/kappa_star - 1)
                    * ((old_pc + c*cot(phi)) / p_ref)^m
```

The increment is clamped at zero, so unloading and dilation do not reduce `pc`. The update is
applied when `lambda_star > kappa_star`, `K_ref > 0` and `p_ref > 0`.

## Syntax

```
group_materi_plasti_cap1 index c phi M lambda_star kappa_star K_ref p_ref m
```

The record has eight floating-point values after the element-group index. The initialization part
must contain `materi_stress`, `materi_strain_plasti` and
`materi_plasti_cap1_history` (`check.cc` `check()`). The initial `pc` is given in the `node_dof`
records and reaches the integration points with `global_element_dof_from_node_dof -yes`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `c` | Cohesion. |
| `phi` | Coulomb friction angle in radians; `sin(phi)` and `cos(phi)` must not be zero. |
| `M` | Slope of the critical state line; read from the record and never computed from `phi`. `M` must not be zero. |
| `lambda_star` | Compression index of the hardening law. |
| `kappa_star` | Swelling index of the hardening law; `lambda_star` must be larger. |
| `K_ref` | Bulk modulus of the hardening law at the reference pressure `p_ref`. |
| `p_ref` | Reference pressure of the hardening law. |
| `m` | Exponent of the hardening law; `m = 0` gives linear hardening. |

## Example

A single hex8 in isotropic compression, with `E = 1000`, `poisson = 0.3`, `c = 10`, `phi = 0.5`
radians, `M = 1.2`, `lambda_star = 0.2`, `kappa_star = 0.02`, `K_ref = 833.3`, `p_ref = 100` and
`m = 0`. The initial cap pressure `pc = 100` is given in the `node_dof` records with
`global_element_dof_from_node_dof -yes`. The targets check the final stress and the stored history
variable `c1his = -214.996`.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_stress
materi_strain_total
materi_strain_plasti
materi_plasti_cap1_history
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 1 0
node 4 1 1 0
node 5 0 0 1
node 6 1 0 1
node 7 0 1 1
node 8 1 1 1
element 1 -hex8 1 2 3 4 5 6 7 8
bounda_dof 0 -ra 1 3 5 7 -ra -velx
bounda_dof 1 -ra 1 2 5 6 -ra -vely
bounda_dof 2 -ra 1 2 3 4 -ra -velz
bounda_dof 3 -ra 2 4 6 8 -ra -velx
bounda_time 3 0. -0.05 10. -0.05
bounda_dof 4 -ra 3 4 7 8 -ra -vely
bounda_time 4 0. -0.05 10. -0.05
bounda_dof 5 -ra 5 6 7 8 -ra -velz
bounda_time 5 0. -0.05 10. -0.05
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -updated_linear
group_materi_plasti_cap1 0 10 0.5 1.2 0.2 0.02 833.3 100 0
node_dof -ra 1 2 3 4 5 6 7 8 -ra 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 100
global_element_dof_from_node_dof -yes
control_timestep 0 1. 10.
control_timestep_iterations 0 8
target_item 0 -node_dof 8 -sigxx
target_value 0 -214.996 1.e-3
target_item 1 -node_dof 8 -c1his
target_value 1 -214.996 1.e-3
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the record with eight floating-point values
  after the group index. `plasti.cc` `plasti_rule()` reads `c` from the first value, `phi` from the
  second and `M` from the third; `stress.cc` `set_stress()` reads `lambda_star`, `kappa_star`,
  `K_ref`, `p_ref` and `m` from the remaining five for the hardening update.
- `plasti_rule()` stops the run on invalid parameters: `cos(phi) == 0` or `sin(phi) == 0` and
  `M == 0` are data errors on `group_materi_plasti_cap1`. Without `materi_plasti_cap1_history` the
  law prints `Error: GROUP_MATERI_PLASTI_CAP1 needs initia 'materi_plasti_cap1_history'` and stops.
- `materi_plasti_cap1_history` is kept per integration point; the value printed at the nodes is a
  recovery of the integration-point values. The stored nodal value is `-pc` after every step.
- The hardening increment uses the trace of the plastic strain increment of the whole group. When a
  shear law is also active, its volumetric plastic strain enters the same trace.
- The optional dof of `materi_strain_plasti_cap` receives the plastic strain of the cap law in
  element groups with a cap record; see [materi_strain_plasti_cap](materi_strain_plasti_cap.md).
- The yield rule of `plasti_rule()` and the hardening of `set_stress()` both read the stored `c1his`
  dof. The initial value is read without regard to its sign and the nodal value written after a
  step is `-pc`.

## Differences with the Professional version

- [Timing of the cap hardening in the time step](../DIVERGENCES-PROFESSIONAL.md): this program
  updates `pc` with the plastic volume strain of the same step, so the stress stays on the current
  cap and the result does not depend on the time step. The reference Professional binary returns
  the stress to the start-of-step cap and updates `c1his` afterwards, which makes its result depend
  on the time step.

## See also

- [materi_plasti_cap1_history](materi_plasti_cap1_history.md)
- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [group_materi_plasti_cap2](group_materi_plasti_cap2.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)
