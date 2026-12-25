# group_integration_method -reduced

Selects the reduced integration rule for the elements of a group, with a weighting factor
between the Lobatto rule and the one-point rule.

**Status:** complete

## Description

`group_integration_method <group> -reduced` selects the reduced rule for the bars, quads
and hexes of a group. The rule places its integration points between the nodes and the
element centre. The position is set by the factor `f` of
`group_integration_method_reduced_factor`: `f = 1` puts the points at the nodes (the
Lobatto rule) and a large `f` moves them towards the element centre, up to the one-point
rule.

Points closer to the centre soften the element. That reduces shear locking in bending and
volumetric locking for nearly incompressible materials. Points too close to the centre
leave the hourglass modes of the quad4 and hex8 almost without stiffness, so check a
result with a high factor for zig-zag deformations. Use several elements across the
thickness of a bending part, and spread point loads over several nodes.

## Syntax

    group_integration_method <group> -reduced
    group_integration_method_reduced_factor <group> <factor>

`<group>` is the element group. The factor record is optional; it only acts together with
the `-reduced` value.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group, integer index of both records. No default. |
| `-reduced` | Value of `group_integration_method`, integer. The other values are `-gauss` (default) and `-lobatto`. |
| `factor` | Weighting factor `f` of the reduced rule, double, no unit. Range: `f > 0`; a value of 0 or below is an input error. Default 10. |

## Example

One quad4 with the reduced rule at factor 2:

```tochnog
(
Unit quad4 with the reduced integration rule at factor 2.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 -velx -vely
bounda_time 0 0.
bounda_dof 1 2 -vely
bounda_time 1 0.
bounda_dof 2 3 -velx
bounda_time 2 0.
bounda_force 3 4 -vely
bounda_time 3 1.
group_type 0 -materi
group_materi_elasti_young 0 1000.0
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
group_integration_method 0 -reduced
group_integration_method_reduced_factor 0 2.
control_timestep 10 1. 1.
end_data
```

`element_intpnt_iso_coord` holds 4 points at the iso coordinates +-0.5, that is `+-1/f`
with `f = 2`.

## Notes

**Rule per element.**

| Element and `group_integration_points` | Rule with `-reduced` |
|---|---|
| quad4 2x2, hex8 2x2x2 (default or `-maximal`) | 2 points per direction at iso coordinates +-1/f, equal weights |
| quad4, hex8 with `-minimal` | 1 Gauss point at the centre |
| bar2 default (`-minimal`) | 1 Gauss point |
| bar2 `-maximal` | Lobatto at the nodes; the factor is ignored |
| bar3, quad9, hex27 default (`-maximal`) | Lobatto points -1, 0, 1; the factor is ignored |
| bar3, quad9, hex27 with `-minimal` | 2-point Gauss rule |
| bar4, quad16 default (`-maximal`) | Lobatto at the nodes; the factor is ignored |
| bar4, quad16 with `-minimal` | Gauss rule |
| tria3, tet4, prism6 | the integration method is ignored |
| hex64 | rejected: too many integration points |

The default integration method is `-gauss`, and the default point count is `-minimal` for
bar2, tria3 and tet4 and `-maximal` for the other tensor elements.

Nodal stress recovery: an element with a `-reduced` rule of a bar, quad or hex gives its
point stresses to a linear least-squares fit of `1, x` (2D) or `1, x, y, z` (3D) in
physical coordinates, and each node takes the arithmetic mean of its elements. This also
holds when the points sit at the nodes.

In an axisymmetric group, an element with a node on the symmetry axis is integrated with
the Gauss rule, for any factor.

**Implementation.** The rule is built in `pol()` in `polynom.cc`;
`integration_reduced_factor()` in the same file reads and checks the factor.
`calcul_force.cc` and `delete.cc` repeat the same point layout for the element force and
the old stress recovery, and `miscel.cc` holds the recovery fit. The metadata of both
records is in `db_records.cc`.

The quadrature and the nodal recovery of the `-reduced` rules are matched to the
Professional version when the factor is given.

## Differences with the Professional version

- Without the `group_integration_method_reduced_factor` record the GNU uses the factor 10
  from the manual, and the quad4 and hex8 points sit at iso +-0.1. The Professional
  version applies 1, so its points sit at the nodes. Give the factor record explicitly to
  obtain the same result in both versions. Id: `C80`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_element_selective_reduced_integration](group_element_selective_reduced_integration.md)
