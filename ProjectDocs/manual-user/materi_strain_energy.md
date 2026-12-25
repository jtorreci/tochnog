# materi_strain_energy

Adds the elastic strain energy density as a nodal degree of freedom.

**Status:** complete

## Description

`materi_strain_energy` is an initialization-part entry that adds the scalar dof
`ener` to the `node_dof` records: the density of elastic strain energy,
`0.5 * sig : epe`, with `epe` the elastic strain and `sig` the stress of the
integration point. The nodal value is the weighted average of the integration
points of the elements around the node.

The GNU record is `materi_strainenergy`; the manual name `materi_strain_energy`
is accepted as an alias, both names write the same record, and the database
prints `materi_strainenergy`.

`materi_stress` and `materi_strain_elasti` are required with it: the input
stops with `Error: materi_stress should be initialized.` (respectively
`materi_strain_elasti`) when one of them is missing.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_elasti
materi_stress
materi_strain_energy
end_initia
```

The entry takes no values and no index.

## Parameters

| Parameter | Meaning |
|---|---|
| `materi_strain_energy` | Adds the scalar dof `ener` (elastic strain energy density) to the `node_dof` records. No values. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_elasti
materi_stress
materi_strain_energy
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.e-3
control_timestep 0  1. 1.
target_item 0 -node_dof 2 -ener
target_value 0 1.e-6 1.e-9
target_item 1 -node_dof 2 -sigxx
target_value 1 2.e-3 1.e-8
end_data
```

The bar is stretched to a strain of 1e-3 in one step with E = 2.0. The stress
is 2.e-3 and `ener` is `0.5 * 2.0 * (1e-3)^2 = 1.e-6`. Look at the two
targets of node 2.

## Output

- The dof `ener` in the `node_dof` records. It is an ordinary dof label: it can
  be named in `target_item`, `control_print`, `post_point` and the other dof
  readers.
- The element record `element_strainenergy` (`elem.cc`): the sum over the
  integration points of the point volume times the interpolated `ener` dof
  at that point.
- `post_global 0 -global_strainenergy` sums the element values into the record
  `global_strainenergy` (the element sum of the example is 1.e-6).

## Notes

- The energy is the elastic one: it is computed from the stress and the
  elastic strain, not from the total strain, so plastic straining lowers it.
- The dof is a continuous field recovered from the integration points, not an
  integration-point state: the constitutive law never reads it back, and the
  nodal value is the weighted average of the energy of the surrounding
  integration points.

## Differences with the Professional version

No known differences in behaviour. The GNU stores and prints the record as
`materi_strainenergy`; see [names_2026_aliases](names_2026_aliases.md).

## See also

- [names_2026_aliases](names_2026_aliases.md)
