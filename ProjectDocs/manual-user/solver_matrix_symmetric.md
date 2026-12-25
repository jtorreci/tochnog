# solver_matrix_symmetric

Switch of the iterative solver: asks for the symmetric (conjugate gradient) path.

**Status:** complete

## Description

`solver_matrix_symmetric` is a flat switch of the `solver_*` family. It is read once per solve by
`solve_iterative_bicg()` in `so_bicg.cc`.

The iterative solver does not rely on the switch to choose the method. Before each solve it measures
whether the assembled element matrices are symmetric (`solve_iterative_bicg_symmetric()` in `so_bicg.cc`).
A symmetric system is solved with conjugate gradients (CG); a non-symmetric system is solved with Bi-CG.
The measurement alone selects the method.

The record only changes the messages. With `-yes` the program prints a warning when the measured system is
not symmetric. The diagnostic lines that name the chosen path print only when debug output is enabled
(`TOCHNOG_DEBUG=yes`). The matrix is not modified, so `-yes` and `-no` give the same iterations and the
same results.

## Syntax

```
solver_matrix_symmetric -yes
```

No index. One integer value, `-yes` or `-no`. The default is `-no` (local variable `matrix_symmetric` in
`solve_iterative_bicg()`, `so_bicg.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Print a warning when the measured system is not symmetric. The measured symmetry still selects CG or Bi-CG. |
| `-no` | No message. The measured symmetry selects CG or Bi-CG. Default. |

## Example

```tochnog
(
One quad4 bar solved with the default iterative solver.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_elasti
end_initia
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
post_point 0 0.5 0.5
check_combination -no
solver_matrix_symmetric -yes
end_data
```

The bar solves with the measured solver path; the node values in the `.dbs` are the same as with `-no`.

## Notes

The default warning text is:

```
Warning: solver_matrix_symmetric -yes but the measured system is NOT symmetric - running Bi-CG on the as-assembled matrix instead of CG (the Professional symmetrizes the matrix in this case)
```

The warning is suppressed by `check_warning -no`.

## Differences with the Professional version

- On a non-symmetric system with `-yes`, for example a coupled velocity-pressure consolidation system,
  the GNU keeps the assembled matrix and runs Bi-CG on it; the Professional symmetrizes the matrix. In
  the GNU `-yes` and `-no` therefore give the same answer. Id: `K24`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

[solver](solver.md), [solver_bicg_csr_operator](solver_bicg_csr_operator.md),
[matrix_pardiso](matrix_pardiso.md)
