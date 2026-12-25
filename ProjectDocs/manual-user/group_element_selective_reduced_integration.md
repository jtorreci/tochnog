# group_element_selective_reduced_integration

Integrates one part of the material matrix of a bilinear element at the element
centroid.

**Status:** GNU extension

## Description

The bilinear quad4 in 2D and the trilinear hex8 in 3D lock when they bend or when the
material is almost incompressible: the full integration rule forces a strain state on the
element that it cannot represent, so the element becomes too stiff. Selective reduced
integration keeps the full rule for one part of the material matrix and moves another
part to a single integration point at the element centroid. This record selects the part.

- `-yes`: the shear terms of the material matrix, `gamma_xy` for the quad4 and
  `gamma_xy`, `gamma_xz`, `gamma_yz` for the hex8, use one point at the centroid. The
  normal terms keep the full rule. This removes shear locking in bending.
- `-volumetric`: the volumetric part of the material matrix, the bulk modulus times the
  dilatation, uses one point at the centroid (selective volumetric integration, also
  called B-bar). The deviatoric part keeps the full rule. This removes volumetric locking
  of nearly incompressible materials, and the pressure becomes constant per element.
- `-lambda`: only the Lamé lambda part of the isotropic elastic matrix, `lambda (tr eps)^2`,
  uses one point at the centroid. The `2 mu` part keeps the full rule, including its own
  volumetric share. This removes volumetric locking with less softening in bending than
  `-volumetric`.
- `-no`: no selective integration; the group uses its ordinary rule. This is the default.

The keyword overrides the group integration rule of the affected elements: for an active
group the full rule becomes the Gauss rule (2x2 for the quad4, 2x2x2 for the hex8).

Scope: linear elasticity only, on bilinear quad4 in 2D and trilinear hex8 in 3D. The
record requires an initialized `materi_stress`; without it the record is ignored silently.
When `materi_stress` is initialized, an axisymmetric group, a group with
`materi_displacement`, a membrane group for the volumetric values, and a group with
plasticity, damage or Maxwell chains is not treated: the value is dropped and a warning is
printed once. `-lambda` needs an isotropic elastic material; on another material the
calculation stops with an error that names `-volumetric` as the alternative.

The value `-both` was removed. An input with `-both` stops with
`group_element_selective_reduced_integration -both was removed; use -lambda (elastic, bending-dominated) or -volumetric (general) instead.`

## Syntax

    group_element_selective_reduced_integration <group> -no
    group_element_selective_reduced_integration <group> -yes
    group_element_selective_reduced_integration <group> -volumetric
    group_element_selective_reduced_integration <group> -lambda

`<group>` is the element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of the record. No default. |
| value | `-no` (default, no selective integration), `-yes` (shear terms at the centroid), `-volumetric` (volumetric part at the centroid), `-lambda` (Lamé lambda part at the centroid, isotropic elasticity only). Any other value is an input error for a quad4 or hex8 group. |

## Example

A plane-strain cantilever of four quad4 with the lambda part at the centroid:

```tochnog
(
Plane-strain quad4 cantilever with the lambda part of the material matrix
integrated at the element centroid.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
node 1 0 -0.5
node 2 1 -0.5
node 3 2 -0.5
node 4 3 -0.5
node 5 4 -0.5
node 6 0 0.5
node 7 1 0.5
node 8 2 0.5
node 9 3 0.5
node 10 4 0.5
element 1 -quad4 1 2 6 7
element 2 -quad4 2 3 7 8
element 3 -quad4 3 4 8 9
element 4 -quad4 4 5 9 10
bounda_dof 0 1 -velx -vely
bounda_time 0 0.
bounda_dof 1 6 -velx -vely
bounda_time 1 0.
bounda_force 4 5 -vely
bounda_time 4 0.5
bounda_force 5 10 -vely
bounda_time 5 0.5
group_type 0 -materi
group_materi_elasti_young 0 1000.0
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -updated_linear
group_element_selective_reduced_integration 0 -lambda
control_timestep 10 1. 1.
end_data
```

No warning is printed, so the keyword is active; the vertical velocity at the tip nodes
5 and 10 is 0.2288, and `element_intpnt_iso_coord` holds the 2x2 Gauss points at
+-0.57735.

## Notes

- The value is read in `sri_active()` in `miscel.cc`, which decides whether the keyword
  applies to the element and returns the active part; `materi()` in `materi.cc` splits
  the material matrix and assembles the reduced part; `pol()` in `polynom.cc` switches
  the full rule to Gauss. The metadata is in `db_records.cc`; `-both` is rejected in
  `input.cc`. `sri_active()` returns 0 when `materi_stress` is not initialized, so the
  record is then ignored without a warning; the warning from `materi()` is printed once
  for the other unsupported cases.
- The shear-only value `-yes` on the hex8 leaves zero-energy modes (twist modes of the
  isolated element and section-warping modes of a mesh); `-volumetric` and `-lambda` do
  not. The quad4 has no zero-energy mode for any value.
- The volumetric values need plane strain or 3D. A plane-stress group
  (`group_materi_membrane -yes`) has no volumetric locking; the value is dropped there
  with a warning, and the group keeps the full rule.
- `-volumetric` uses the bulk modulus `kappa = m^T D m / 9` with
  `m = (1, 1, 1, 0, 0, 0)` and accepts any elastic material matrix.

## Differences with the Professional version

No known differences. The keyword is a GNU extension: the Professional version has no
selective reduced integration, and `DIVERGENCES-PROFESSIONAL.md` has no row for it. Its
`group_integration_method -reduced` applies one factor to the whole stress and is
described in [group_integration_method_reduced](group_integration_method_reduced.md).

## See also

- [group_integration_method_reduced](group_integration_method_reduced.md)
- [group_materi_membrane](group_materi_membrane.md)
