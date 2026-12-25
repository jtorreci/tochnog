# group_materi_stress_null

Sets chosen components of the stress of an element group to zero in a local frame.

**Status:** complete

## Description

`group_materi_stress_null` removes stress components from the material
response of an element group. The components are chosen in a local frame,
which is the global frame unless one of the two companion records defines
another one.

A typical use is a thin layer of normal continuum elements that has to
behave as a soil-structure interface: only the normal stress and the shear
stresses on the plane of the interface are kept, and the other components
are removed.

The record is read in `materi_stress_null()` (`materi.cc`), which runs after
the plasticity of the element. The listed components of the final stress are
set to zero, and the same projection is applied to the material tangent, so
the projected response is consistent with the projected stress.

The local frame is built as follows:

- without any companion record, the frame is the global frame, and the
  components are the global ones;
- `group_materi_stress_null_direction` gives the three local axes
  explicitly; every axis is normalized, and the axes are taken as they are
  given, so they should be perpendicular;
- `group_materi_stress_null_direction_automatic -yes` puts the element
  normal in the local x direction, and builds the local y direction as the
  global axis that is least aligned with that normal, made perpendicular to
  it; the local z direction is the cross product of the two.

When both companion records are present, the explicit direction wins.

## Syntax

```
group_materi_stress_null <index> -x|-y|-z|-xy|-xz|-yz ...
group_materi_stress_null_direction <index> <x0> <x1> <x2> <y0> <y1> <y2> <z0> <z1> <z2>
group_materi_stress_null_direction_automatic <index> -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| component | The local stress components to set to zero: `-x`, `-y` and `-z` for the normal components, `-xy`, `-xz` and `-yz` for the shear components. Any number of them may be given, in any order. |
| direction | The three local axes, three values each. Every axis is normalized by the program. |
| switch | `-yes` for the automatic frame, `-no` to leave it out. |

A component that is not one of the six stops the run with the message that
the record accepts `-x -y -z -xy -xz -yz`. An axis of the direction record
that has length 0 stops the run with the message that the direction record
has a zero direction.

## Example

A one-dimensional bar whose axial stress is removed:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 1.
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 2.0
group_materi_stress_null 0 -x
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 0. 1.e-8
end_data
```

The axial stress of the bar is `sigxx` = 0: the record removes it after the
constitutive law has computed it. Without the record the same bar carries
`sigxx` = 2.

## Notes

- A mode that leaves no stiffness at all, for example `-x` on a free
  element, is indeterminate; the program keeps such an element at a zero
  stress increment.
- The element normal of the automatic frame is the inward normal of the
  mesh boundary of the element, `element_normal`.

## Differences with the Professional version

- The GNU projects the material tangent as well, so a step with a nulled
  component converges in one iteration. The Professional keeps the full
  tangent and needs more equilibrium iterations; the converged answers
  agree. See the `STRESS-NULL-TANGENT` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- An axis of the direction record with length 0 is an error in the GNU; the
  Professional runs. See the `STRESS-NULL-ZERO-DIRECTION` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The Professional manual example of the interface layer also uses
  `global_normal -yes`. The GNU generates the element normal by itself and
  does not know that record.

## See also

- [element_normal](element_normal.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
