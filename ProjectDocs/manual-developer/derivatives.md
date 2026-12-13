# derivatives

## Archivos y funciones

- `elem.cc` → element loop: when `derivatives` is set, every integration
  point adds `h * new_grad_new_unknowns` of every principal unknown to
  `element_dof_tmp` (the derivative slots `ipuknwn*nder + idim + 1`), with
  the weight `h` in `element_dof_tmp_factor`; the element value per node is
  then divided by that factor.
- `elem.cc` → node assembly: the derivative slots of `node_dof` are the sum
  over the elements of the node divided by the number of elements
  (`node_nel`). Not done in the stress-recovery post pass.
- `dof.cc`, `bounda.cc`, `database.cc`: the derivative slots in the dof
  layout (`nder`) and the prescribed-dof handling.

## Detalles de implementación

- `new_grad_new_unknowns` is built from the shape-function gradients of the
  CURRENT element coordinates, so a moving mesh gives the gradient in the
  deformed geometry (test `derivatives_mesh_follow1`: xtemp 0.5 for any
  step size). The Professional 02-08-2026 lags one step (geometry at the
  start of the last step; DIVERGENCES DERIV-MESH-LAG, class D).
- Elements of `-empty` / `-none` groups are skipped before the integration
  points, so they add nothing (test `derivatives_empty_group1`).
- All principal unknowns are differentiated in every element, independent
  of the group type (DIVERGENCES DERIV-ALL-DOFS, class C; the Professional
  prints 0 for the unknowns the group does not solve).

## Dependencias externas

None.

## Parámetros hardcodeados / refactorizaciones pendientes

- Nodal averaging is the plain mean over the elements, not weighted by
  element size.
