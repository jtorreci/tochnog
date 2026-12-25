# matrix_pardiso

Solver type `-matrix_pardiso`: the PARDISO direct sparse solver, which a standard GNU build replaces by
SuperLU.

**Status:** partial: PARDISO is not compiled in. A standard build solves the type with SuperLU and falls back
to the iterative Bi-CG; only a private build with Intel oneMKL PARDISO solves with PARDISO.

## Description

`-matrix_pardiso` is a value of the solver type of `solver`, `options_solver` and `control_options_solver`
(alias `control_solver`). It asks for a direct sparse factorization of the assembled system.

PARDISO is a commercial library and is not compiled into the GNU binaries. `solve()` in `so.cc` therefore
takes this route in a standard build:

1. The first solve of the run prints one warning and continues with the direct SuperLU factorization, the
   same solver as `-matrix_superlu`, under a memory budget (see Notes).
2. When the SuperLU factorization fails, because the matrix is singular or because it runs out of the
   budget, the solve is repeated with the iterative Bi-CG and its direct retry, and every later solve of the
   run uses the Bi-CG.

An input written for a program whose default solver is PARDISO keeps a direct solver here. A badly
conditioned model that the iterative solver cannot solve in reasonable time finishes with the factorization.

## Syntax

```
solver -matrix_pardiso
control_solver <index> -matrix_pardiso
options_solver -matrix_pardiso
```

The three records accept the value alike; [solver](solver.md) gives their precedence. The environment
variable `TOCHNOG_OPTIONS_SOLVER=matrix_pardiso` sets `options_solver` when the input has no `options_solver`
record.

## Parameters

None.

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, with the
PARDISO solver type.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
solver -matrix_pardiso
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 0 1 1
post_point 0 0.5 0.5
check_combination -no
end_data
```

After the introductory message, the output prints the warning `Warning: -matrix_pardiso is not compiled in the
GNU - solving with the SuperLU direct solver (Bi-CG if SuperLU fails)` and shows the SuperLU factorization
(`Solution Found`). The run exits with code 0.

## Notes

Messages of a standard build:

```
Warning: -matrix_pardiso is not compiled in the GNU - solving with the SuperLU direct solver (Bi-CG if SuperLU fails)
Warning: SuperLU failed for -matrix_pardiso - falling back to the iterative Bi-CG solver (for the rest of the calculation)
```

The first line is printed once per run. In a build without SuperLU the program prints

```
Warning: -matrix_pardiso is not compiled in the GNU - falling back to the iterative Bi-CG solver
```

once and solves every step with the Bi-CG.

Memory budget. `solve_pardiso_memory_guard()` in `so.cc` lowers the soft address-space limit of the process
around the SuperLU factorization to the address space in use plus 70 % of the room left, and restores it
afterwards. The room is the smaller of the headroom of the address-space limit (for example `ulimit -v`) and
the available memory of the machine (`MemAvailable`); when either value cannot be read, the guard is not applied. The
environment variable `TN_PARDISO_SUPERLU_MB=<megabytes>` replaces the budget by that number of megabytes when
it is positive and smaller than the room.

Records without effect. `solver_pardiso_ordering`, `solver_pardiso_out_of_core`, `solver_pardiso_processors`,
`solver_pardiso_processors_maximum`, `control_solver_pardiso_ordering` and `control_solver_pardiso_out_of_core`
are stored and never read: they are kept so that inputs of the Professional run.

Private build with Intel oneMKL PARDISO. A build made with `TN_SOLVERS` including `mkl_pardiso` opens the
oneMKL runtime when it runs (`scripts/fetch_mkl.sh`, see [solver_build_selection](solver_build_selection.md))
and solves the type with PARDISO itself. That first solve prints `Solving with Intel oneMKL PARDISO
(proprietary, private build)`. A PARDISO failure, or a factorization with perturbed pivots, prints a warning
that starts with `Warning: -matrix_pardiso (MKL):` and continues with the iterative Bi-CG for the rest of the
run. The oneMKL runtime is proprietary; such a binary is for private use.

## Differences with the Professional version

- The default solver of the GNU is the iterative Bi-CG/CG, and `-matrix_pardiso` is solved with SuperLU (with
  the iterative Bi-CG as fallback) because PARDISO does not scale to large 3D models in the GNU. The
  Professional solves with PARDISO by default, and PARDISO is the only solver behind this type. Id:
  `SOLVER-DEFAULT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [solver_build_selection](solver_build_selection.md)
- [linear_solver_interface](linear_solver_interface.md)

## History

- Since 2026-10-10 (F4 T9) `-matrix_pardiso` is solved with SuperLU, with the iterative Bi-CG as fallback;
  before, the type ran the Bi-CG directly.
- Since 2026-10-15 (C77) the SuperLU factorization of the type runs under the address-space guard, and the
  environment variable `TN_PARDISO_SUPERLU_MB` replaces the budget.
- Since 2026-12-08 a private build with `TN_SOLVERS=...,mkl_pardiso` solves the type with Intel oneMKL
  PARDISO; such a build is never distributed.
