# materi_strain_total_tension_kappa

History maximum of the largest principal total strain, kept as a scalar dof.

**Status:** complete

## Description

`materi_strain_total_tension_kappa` is an initialization keyword. It adds one scalar dof to the node records,
holding the largest tensile principal strain the material point has reached. Each step takes the largest principal
value of the symmetric total strain, clamps negative values to zero, and keeps the largest value so far.

The dof is the tensile counterpart of
[materi_strain_total_compression_kappa](materi_strain_total_compression_kappa.md) and is used as the argument of a
softening law through `dependency_item` and `dependency_diagram`, for instance a tensile strength that falls as the
opening strain grows.

The measure is taken from the total strain dof, therefore `materi_strain_total` must also be initialized in the
initialization part. Without it the run stops with `Error: materi_strain_total should be initialized.`

## Syntax

In the initialization part, together with `materi_strain_total`:

```
materi_strain_total
materi_strain_total_tension_kappa
```

The keyword is a switch: it has no index and no values.

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | Switching record, read in the initialization part. |

The dof label is `strtotekap`.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_total_tension_kappa
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  0. 1. 0.5 1. 1. -1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
control_timestep 0  0.5 1.
target_item 0 -node_dof 2 -strtotekap
target_value 0 0.5 1.e-5
target_item 1 -node_dof 2 -eptxx
target_value 1 0. 1.e-5
end_data
```

The bar is stretched to a strain of 0.5 and unloaded to 0 in the second step. The targets show that `strtotekap`
keeps the peak 0.5 although `eptxx` has returned to 0.

## Output

The dof is written to the node records under the label `strtotekap`. It can be read with `target_item -node_dof`,
`post_point_dof` and the usual node output files.

## Notes

- The tensile strain is clamped at zero from below, so the dof is never negative.
- The dof is an integration-point state; the nodal value is the weighted recovery of the adjacent integration
  points.
- The nodal value never decreases; a maximum is taken with the value of the previous iteration.

## Differences with the Professional version

Both programs add the same dof with the same label and the same peak value. After unloading they diverge: this
program keeps the history maximum, whereas the Professional reports 0 for this dof when it is used alone and copies
the shear value when both are initialized. The rule is `STRAIN-KAPPA-HISTORY` in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md), which also covers the compression and shear kappas.

## See also

- [materi_strain_total_kappa](materi_strain_total_kappa.md)
- [materi_strain_total_compression_kappa](materi_strain_total_compression_kappa.md)
- [materi_strain_total_shear_kappa](materi_strain_total_shear_kappa.md)
- `materi_strain_total`
