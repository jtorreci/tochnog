# materi_dynamic

Blending factor of the stress in the momentum equation of a dynamic calculation.

**Status:** complete

## Description

`materi_dynamic` sets how much of the stress at the end of the time step
enters the momentum equation of a dynamic calculation. When the solution is
known at time `t` and the step solves for `t + dt`, the internal force uses

    sigma_used = (1 - factor) * sigma(t) + factor * sigma(t + dt)

and the momentum stiffness is scaled by the same factor. `factor` is a number
between 0 and 1. The value 1, which is also the default when the record is
absent, is the fully implicit scheme. A lower factor makes the scheme less
implicit and reduces the numerical damping of the response; at `0.` the
momentum uses the stress at the start of the step.

`control_materi_dynamic index factor` is the same factor restricted to the
time steps of the `control_timestep` index given.

## Syntax

```
materi_dynamic factor
control_materi_dynamic index factor
```

## Parameters

| Parameter | Meaning |
|---|---|
| `factor` | Blend between the stress at the start of the step (`0.`) and at the end of the step (`1.`, default). Values outside the range 0 to 1 are an input error. |
| `index` | (`control_materi_dynamic` only) the `control_timestep` index whose time steps use this factor. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_displacement
materi_velocity
end_initia
inertia_apply -yes
materi_dynamic 0.
node 1  0
node 2  1
element 1  -truss 1 2
group_type 0  -truss
group_truss_area 0  1.0
group_truss_elasti_young 0  1.0
group_truss_density 0  2.0
bounda_dof    10  1 -velx
bounda_force  20  2 -velx
bounda_time   20  1.
control_timestep 10  1.e-1 100.
target_item 0 -node_dof 2 -disx
target_value 0 0.0958890 1.e-6
end_data
```

A unit truss with a unit force at node 2, integrated for 100 s with a time
step of 0.1 s. With `materi_dynamic 0.` the displacement of node 2 is
0.0958890; without the record the same model gives 0.995505. Look at the
`-disx` target of node 2.

## Notes

- Resolution of the factor: the global `materi_dynamic` is read first, then
  `control_materi_dynamic` at the index of the current time step overrules it
  (`materi_dynamic_effective()` in `general.cc`). So
  `control_materi_dynamic 10 0.` alone gives the same result as
  `materi_dynamic 0.` in the example above.
- Only the momentum is blended. The stress dofs keep the full update, and the
  truss force record `element_truss_force` keeps the full update; in truss
  elements (`truss()` in `truss.cc`) the axial force of the momentum equation
  is blended in the same way. Continuum elements, including `-bar2`, use the
  stress blend of `materi()` (`materi.cc`).
- For a factor below 1 the step uses a displacement-primary time integration
  when the model is a plain mechanical transient: `inertia_apply -yes`,
  `materi_displacement` and `materi_velocity`, and no plasticity, damage,
  viscosity, damping, diffusion, groundflow, temperature, Maxwell stress,
  history variables, beam rotation or multi point constraint. Other models
  keep the blended momentum path. The displacement-primary branch runs with
  the default solver (`-matrix_iterative_bicg`) and with `-matrix_superlu`,
  `-matrix_pardiso`, `-matrix_cholmod`, `-matrix_umfpack` and
  `-matrix_amgcl`; the band solver `-matrix_lapack` and the PETSc path keep
  the blended path for every factor.
- A factor below 1 also narrows the stable range of the time step towards the
  explicit limit. Check the time step when a low factor is used.
- The record is meant for a dynamic calculation with `inertia_apply -yes`; the
  factor is read in every step, whether the step has inertia or not.

## Differences with the Professional version

No known differences.

## See also

- [inertia_apply](inertia_apply.md)
- [control_timestep](control_timestep.md)
