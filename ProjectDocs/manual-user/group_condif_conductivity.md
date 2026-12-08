# group_condif_conductivity

## Description

Heat conductivity of the elements of a group in the convection-diffusion
(`condif_temperature`) equation. One value gives an isotropic conductivity
`k`; one value per space direction (`kx ky` in 2D, `kx ky kz` in 3D, manual
Professional 6.599) gives a diagonal anisotropic conductivity in the global
axes: the heat flux is `q_i = -k_i dT/dx_i`.

## Usage

```
group_condif_conductivity <index> <k>
group_condif_conductivity <index> <kx> <ky> [<kz>]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group. |
| `k` | Isotropic heat conductivity (one value, used in every direction). |
| `kx ky kz` | Conductivity along the global x, y and z axes (one value per space direction, at most `number_of_space_dimensions` values). |

Requires `condif_temperature` in the `initia` part. More values than space
directions are rejected (the Professional rejects them too).

## Example

```
group_type 0 -condif
group_condif_conductivity 0 1. 0.1
group_condif_capacity 0 1.
group_condif_density 0 1.
```

Heat conducts ten times faster along x than along y. Tests:
`validation-suite/test-2026/condif_conductivity_anisotropic1.dat` (transport
along y: equal to the isotropic `k = 0.1` field) and
`condif_conductivity_anisotropic2.dat` (transport along x: equal to the
isotropic `k = 1` field).

## Limitations

The anisotropy is diagonal in the global axes: there are no off-diagonal
terms and no rotated principal directions, so a layered material whose
layers are not aligned with x, y or z cannot be represented yet. This is
the first step towards a full conductivity tensor, not the final model.

## Differences with the Professional version

- A `-condif` group without any `group_condif_*` record (CONDIF-DATA-DEFAULT,
  class C, measured 2026-11-28): the Professional 02-08-2026 stops with
  `Error, no GROUP_CONDIF_* data detected for group: 0`; the GNU runs with
  the default values of the records.

- **Per-direction values: the GNU follows the manual, not the
  Professional** (class D, owner 2026-11-26, DIVERGENCES C29). The
  Professional 02-08-2026 accepts 1 to `ndim` values but uses only the
  first one: `1. 0.1` gives bit for bit the `k = 1` field and `0.1 1.` the
  `k = 0.1` field, so the anisotropy its manual documents has no effect.
  Silently ignoring values the user wrote is not correct, so the GNU
  applies each of them. With one value both versions give the same
  results; with different values per direction they differ. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
