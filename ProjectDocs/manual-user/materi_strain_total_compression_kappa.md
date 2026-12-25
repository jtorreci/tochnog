# materi_strain_total_compression_kappa

History extreme of the compressive principal total strain, kept as a signed scalar dof.

**Status:** complete

## Description

`materi_strain_total_compression_kappa` is an initialization keyword. It adds one scalar dof to the node records,
holding the largest compressive strain the material point has reached, as a negative number. Each step takes the
smallest principal value of the symmetric total strain, clamps positive values to zero, and keeps the smallest
(most negative) value seen so far.

The dof is the compressive counterpart of `materi_strain_total_kappa` and is used the same way: as the argument of a
softening law through `dependency_item` and `dependency_diagram`, for instance a tensile strength that falls as the
compression grows.

The measure is taken from the total strain dof, therefore `materi_strain_total` must also be initialized in the
initialization part. Without it the run stops with `Error: materi_strain_total should be initialized.`

## Syntax

In the initialization part, together with `materi_strain_total`:

```
materi_strain_total
materi_strain_total_compression_kappa
```

The keyword is a switch: it has no index and no values.

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | Switching record, read in the initialization part. |

The dof label is `strtocokap`.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_total_compression_kappa
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  0. -1. 0.5 -1. 1. 1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
control_timestep 0  0.5 1.
target_item 0 -node_dof 2 -strtocokap
target_value 0 -0.5 1.e-5
target_item 1 -node_dof 2 -eptxx
target_value 1 0. 1.e-5
end_data
```

The bar is compressed to a strain of -0.5 and unloaded to 0 in the second step. The targets show that `strtocokap`
keeps the negative peak -0.5 although `eptxx` has returned to 0.

## Output

The dof is written to the node records under the label `strtocokap`. It can be read with `target_item -node_dof`,
`post_point_dof` and the usual node output files.

## Notes

- The value is signed negative, as the Professional does; a positive principal strain is clamped to 0, so the dof is
  never positive.
- The dof is an integration-point state; the nodal value is the weighted recovery of the adjacent integration
  points.
- The compression is measured with the principal values of the symmetrized total strain, so pure shear contributes
  the negative principal value of the shear state.

## Differences with the Professional version

Both programs add the same dof with the same label and the same peak value, including the negative sign. After
unloading the two diverge: this program keeps the history extreme, as the manual describes ("as occurred in
history"), whereas the Professional reports the current compression at the end of the step (-0.005 instead of -0.01
on the four-node test input of the validation suite). The rule is `STRAIN-KAPPA-HISTORY` in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). The same row covers the shear and tension kappas,
which also keep their history value here while the Professional reports the current value and, for tension alone,
0.

## See also

- [materi_strain_total_kappa](materi_strain_total_kappa.md)
- [materi_strain_total_shear_kappa](materi_strain_total_shear_kappa.md)
- [materi_strain_total_tension_kappa](materi_strain_total_tension_kappa.md)
- `materi_strain_total`

## History

- The history rule is the deliberate divergence `STRAIN-KAPPA-HISTORY` (2026-11-04, BACKLOG C108); the negative
  sign follows the Professional.
