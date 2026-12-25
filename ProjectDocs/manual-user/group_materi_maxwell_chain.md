# group_materi_maxwell_chain

Linear viscoelastic material made of parallel Maxwell chains.

**Status:** complete

## Description

`group_materi_maxwell_chain` adds linear viscoelasticity to a `-materi` element group. The material
is built from `n` parallel Maxwell chains; each chain `m` has a modulus `E_m` and a relaxation time
`t_m`. The number of chains `n` is declared in the initialization part with `materi_maxwell_stress
n`, which also creates the chain stress dofs `1msigxx`, `1msigxy`, `1msigxz`, `1msigyy`, `1msigyz`,
`1msigzz`, then `2msig...`, up to chain `n`.

At every integration point and every time step, each chain updates its Maxwell stress from the
previous rotated value `rotated_old_msig[m]`, the elastic strain increment `inc_epe` and the
relaxation factor `1 - exp(-dtime/t_m)`:

```
inc_msig    = (C(E_m, nu) : inc_epe * (t_m/dtime) - rotated_old_msig[m]) * (1 - exp(-dtime/t_m))
new_msig[m] = rotated_old_msig[m] + inc_msig
```

`C(E_m, nu)` is the isotropic elastic matrix built with the chain modulus `E_m` and the Poisson
ratio of the group. In the `-total` formulation the chain stresses `new_msig[m]` are added to the
total stress; in the incremental formulations the relaxed `inc_msig` above is added instead of the
chain stress. The chain stress is added to
the stress of the other elastic law of the group, which also sets the stiffness of the equilibrium
iteration.

The chain stress is kept per integration point between the steps; the nodal `msig` dofs of
`node_dof` are a nodal recovery of the integration-point values.

## Syntax

```
materi_maxwell_stress n
group_materi_maxwell_chain index E_0 t_0 E_1 t_1 ... E_{n-1} t_{n-1}
```

`materi_maxwell_stress` is written in the initialization part and declares the number of chains.
The group record then takes one element-group index followed by `2*n` floating-point values.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `E_m` | Modulus of chain `m`. |
| `t_m` | Relaxation time of chain `m`. |
| `n` | Number of Maxwell chains, from `materi_maxwell_stress` in the initialization part. |

The record has no default value. Its length is fixed when the input is read to twice the value of
`materi_maxwell_stress`, so the initialization record must be present. The Poisson ratio comes from
[group_materi_elasti_poisson](group_materi_elasti_poisson.md); when that record is absent the ratio
is `0`.

## Example

A single plane-strain quad4 with `E = 7000`, `poisson = 0`, one chain with `E_0 = 7000` and
`t_0 = 0.3`, and a constant uniaxial strain rate of `-0.01` for `1` time unit in 10 steps of `0.1`.
At the post point the chain stress is `1msigyy = -20.2508`, which is `E_0*t_0*rate*(1 - exp(-t/t_0))`,
and the total stress is `sigyy = -90.2508` (`-70` from the elastic law plus the chain stress).

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_maxwell_stress 1
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 2 3 4 -velx
bounda_time 0 0.
bounda_dof 1 1 2 -vely
bounda_time 1 0.
bounda_dof 2 3 4 -vely
bounda_time 2 0. -0.01 100. -0.01
group_type 0 -materi
group_materi_elasti_young 0 7.e3
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_materi_maxwell_chain 0 7.e3 0.3
control_timestep 10 0.1 1.
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -1msigyy
target_value 1 -20.2508461397 2.e-5
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -90.2508461397 9.e-5
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the records: the chain record has
  `2*materi_maxwell_stress` values and `materi_maxwell_stress` is an integer of the initialization
  part. `check.cc` `check()` requires `materi_maxwell_stress` in the initialization part when the
  group record is present.
- `viscoela.cc` `visco_elasticity()` is called from `stress.cc` `set_stress()` after the
  hyperelasticity and viscosity blocks. It reads `dtime` from `DTIME` (new version), the chain record
  and `group_materi_elasti_poisson`, then loops over the chains with `elasti.cc` `C_matrix()` for
  `C(E_m, nu)`.
- The chain modulus also fills `memmat`, the matrix that `membrane.cc` `membrane_apply()` uses for
  the plane-stress correction of [group_materi_membrane](group_materi_membrane.md).
- The nodal `msig` dofs are a recovery of the integration-point chain stresses with
  `miscel.cc` `strain_recovery_weight()`, the weight of the strain tensors; the update always
  starts from the integration-point value.
- `group_materi_maxwell_chain_nonlinear` is registered but its routine
  `visco_elastiticity_nonlinear()` in `visconon.cc` is empty: it changes nothing. Only the linear
  `group_materi_maxwell_chain` has an effect.
- Two identical chains are equivalent to one chain with the sum of their moduli, and each chain
  carries half of the Maxwell stress (a guard test compares the two).

## Differences with the Professional version

- [Maxwell chain relaxation](../DIVERGENCES-PROFESSIONAL.md): on the homogeneous one-chain probe of
  the example this program gives the analytic value `-20.2508461397` for any time step, because the
  exponential update is exact for a constant strain rate. The Professional gives `-23.81` at
  `dt = 0.1`, `-20.59` at `dt = 0.01` and `-20.28` at `dt = 0.001`, a first-order time
  discretisation error; at `dt = 0.1` it exceeds the bound `E_0*t_0*|rate| = 21` that the exact
  solution never reaches.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_membrane](group_materi_membrane.md)

## History

Earlier versions fed the recovered nodal chain stress back into the update, which smeared the
history across elements on a non-uniform field. The chain stress is now an integration-point state
and the nodal `msig` dofs are its recovery. An earlier read loop of the material routine reused the
chain index for other state dofs, so with two or more chains the plastic state did not accumulate.
