# materi_strain_total_kappa

History maximum of the size of the total strain, kept as a scalar dof.

**Status:** complete

## Description

`materi_strain_total_kappa` is an initialization keyword. It adds one scalar dof to the node records, holding the
largest size the total strain has reached at the material point so far. The size is `sqrt(0.5 eps:eps)` of the
symmetric total strain, the same measure that `materi_plasti_kappa` uses for the plastic strain.

The storing is a running maximum. A step that raises the strain raises the dof; a step that unloads leaves it at the
peak, so the dof records the extreme state the material has seen. It is meant as the argument of a softening law
through `dependency_item` and `dependency_diagram`, for instance a cohesion or a yield limit that falls with the
accumulated total strain.

The measure is taken from the total strain dof, therefore `materi_strain_total` must also be initialized in the
initialization part. Without it the run stops with `Error: materi_strain_total should be initialized.`

## Syntax

In the initialization part, together with `materi_strain_total`:

```
materi_strain_total
materi_strain_total_kappa
```

The keyword is a switch: it has no index and no values.

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | Switching record, read in the initialization part. |

The dof label is `kapto`.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_total_kappa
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
target_item 0 -node_dof 2 -kapto
target_value 0 0.353553 1.e-5
target_item 1 -node_dof 2 -eptxx
target_value 1 0. 1.e-5
end_data
```

The bar reaches a strain of 0.5 and is unloaded to 0 in the second step. The targets show that `kapto` keeps the
peak 0.353553 = 0.5/sqrt(2) although `eptxx` has returned to 0.

## Output

The dof is written to the node records under the label `kapto`. It can be read with `target_item -node_dof`,
`post_point_dof` and the usual node output files.

## Notes

- The value is an integration-point state. The nodal value is the weighted recovery of the adjacent integration
  points, so a node shared by several elements carries a mean of their peaks.
- The dof never decreases: a maximum is taken with the value of the previous iteration.
- A large time step can jump over the peak of a strain path; the dof stores the largest value at a computed step, not
  the exact maximum of a continuous path.

## Differences with the Professional version

No known differences for this dof: the Professional adds the same scalar dof with the same label and the same
history maximum. The three related strain kappas do differ; see
[materi_strain_total_compression_kappa](materi_strain_total_compression_kappa.md).

## See also

- [materi_strain_total_compression_kappa](materi_strain_total_compression_kappa.md)
- [materi_strain_total_shear_kappa](materi_strain_total_shear_kappa.md)
- [materi_strain_total_tension_kappa](materi_strain_total_tension_kappa.md)
- [materi_plasti_kappa](materi_plasti_kappa.md)
- `materi_strain_total`
