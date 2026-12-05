# group_interface_groundflow_total_pressure_tension

## Description

Crack water pressure in an interface (interface counterpart of
`group_groundflow_total_pressure_tension`). When the interface is OPEN, i.e.
its accumulated normal strain (displacement difference between the sides)
exceeds `strain_normal_minimum`, the interface is treated as a water-filled
crack: its faces are loaded by the water pressure `P`, which pushes them
apart. `P` is the static water pressure from the `water_height`,

```
p_static = gravity_vertical * water_density * (water_height - z)
```

(clamped to <= 0: no suction above the water height), when it is larger in
absolute value than the pore pressure of the groundflow equation at the
interface; otherwise the pore pressure is used. Pressures are
compression-negative, as everywhere in Tochnog.

This option makes sure that cracks in concrete carry the largest water
pressure of the environment, for a critical (safe) cracking analysis.

The check and the pressure are evaluated per integration point (facing node
pair), with the vertical coordinate `z` of the pair and the mean pore
pressure of its two nodes. An interface group with `-materi -groundflow`
already carries that pore pressure on its faces, open or closed (see
[groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md)); this
record only replaces it by the static pressure on an opened pair. In a
group without `-groundflow` the comparison is with 0. The recorded interface
stress (`element_interface_intpnt_stress`) stays the contact stress; the
water pressure is only added to the forces on the interface sides.

Requires `materi_velocity`, `groundflow_pressure`, `-materi` in the
`group_type` of the interface group, `force_gravity` and
`groundflow_density`.

## Usage

```
group_interface_groundflow_total_pressure_tension <element_group>
    <strain_normal_minimum> <water_height>
```

## Parameters

| Parameter | Meaning |
|-----------|---------|
| `element_group` | Element group, see `element_group`. |
| `strain_normal_minimum` | Interface normal strain above which the crack is open and loaded. |
| `water_height` | Vertical coordinate of the water level that gives the static pressure. |

## Example

```
group_type 10  -materi -groundflow
group_interface 10  -yes
group_interface_materi_elasti_stiffness 10  1000. 1000.
group_interface_groundflow_total_pressure_tension 10
                        -1.   (strain_normal_minimum)
                        5.    (water_height)
```

Complete example with analytic targets:
`validation-suite/test-2026/interface_groundflow_total_pressure_tension1.dat`
(static pressure wins, crack threshold not reached: pore pressure only,
pore pressure wins).

## Differences with the Professional version

- The Professional 02-08-2026 ignores this record: its results are identical
  with and without it, also with an opened interface, `water_height`
  +-1000 and `strain_normal_minimum` -1 (VG-SUCTION-DOF, 2026-12-05). The GNU
  version implements the manual 6.635 description (class D divergence).
- Before 2026-12-05 the GNU version added `static - head` to the right-hand
  side of the groundflow equation (a flow source, not a pressure) and its
  opening check read a variable that was never set, so it only acted with
  a negative `strain_normal_minimum`.
