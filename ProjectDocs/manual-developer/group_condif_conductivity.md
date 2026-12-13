# group_condif_conductivity

## Implementation

- `database.cc`: `GROUP_CONDIF_CONDUCTIVITY`, `DOUBLE_PRECISION`,
  `data_length` ndim with `fixed_length` 0 (1..ndim values), class
  `CONDIF`, required `GROUP_TYPE`.
- `check.cc`: requires the `condif_temperature` unknown.
- `condif.cc` `condif_conductivity_get()`: reads the record with
  `get_group_data()` (`GET_IF_EXISTS`, unset = 0) into a `MDIM` array and
  copies a single value to every direction.
- `general.cc` (`type == -CONDIF` branch): the diffusion of the
  `condif_temperature` dof along direction `jdim` is
  `condif_conductivity[jdim]` (physical diffusion and the Peclet number of
  the artificial diffusion), as `pe[jdim]` for
  `group_groundflow_permeability`.
- `elem.cc`: the heat flux printed as `element_flux_temperature`
  (`control_print_gmsh`) is `-k[idim] * dT/dx_idim`.
- `interface.cc` uses its own record `group_interface_condif_conductivity`
  (unchanged).

Changed 2026-11-26 (C29). Before: `data_length` 1, scalar, `0.1 0.1` was a
parse error.

## Hardcoded parameters

- Diagonal conductivity in the global axes; no off-diagonal terms.

## Differences with the Professional version

- **The GNU follows the manual (6.599 `kx ky kz`), not the Professional**
  (class D, owner 2026-11-26: follow the manual and document why). Measured
  on the Professional 02-08-2026 (2D quad4, steady convection-diffusion):
  1 or 2 values accepted, 3 values in 2D rejected ("Error detected for data
  item : group_condif_conductivity"); only the first value is used (`1.
  0.1` = `1.` and `0.1 1.` = `0.1` bit for bit, `1. 0.` = `1.`). The GNU
  applies every value. Isotropic input: GNU = Professional. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## Pending refactorings

- Full conductivity tensor (off-diagonal terms or principal directions
  rotated from the global axes). The diagonal model is an intermediate step:
  it lets anisotropic input run with the manual meaning now and keeps the
  per-direction data path (`condif_conductivity_get()`) that a tensor will
  extend.
