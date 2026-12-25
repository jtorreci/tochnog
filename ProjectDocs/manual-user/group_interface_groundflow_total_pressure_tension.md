# group_interface_groundflow_total_pressure_tension

Loads the faces of an opened interface with the static water pressure of a water level, when that pressure is larger than the pore pressure of the ground flow calculation.

**Status:** complete

## Description

A crack that opens in a wet material fills with water. `group_interface_groundflow_total_pressure_tension` treats an interface that has opened as a water-filled crack: as soon as the accumulated normal strain of a facing pair exceeds a threshold, the two faces of that pair are loaded by the static water pressure of a water level instead of the pore pressure of the ground flow calculation, whenever the static pressure is larger in absolute value.

Both pressures are compression-negative, as everywhere in this program. A pair carries the pore pressure of its two nodes when its group is a `-materi -groundflow` interface group (see [groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md)), whether the interface is closed or open; without that the pore pressure of the pair is 0. On a pair above the opening threshold the record compares the static pressure with that value and keeps the larger in absolute value.

The static pressure at the height `z` of a pair is

```
p_static = g_vert * rho * (water_height - z)
```

where `g_vert` is the vertical component of `force_gravity`, `rho` is `groundflow_density` and `water_height` is the vertical coordinate of the water level. The value is clamped to 0 or below, so there is no suction above the water level. Without `force_gravity` or without `groundflow_density` the static pressure is 0 and the record has no effect.

The check and the pressure are done per integration point. The vertical coordinate `z` of a point is the mean vertical coordinate of the two nodes of its facing pair, in the last space dimension: the y coordinate in 2D and the z coordinate in 3D. The pressure is added to the normal stress of the pair in the force assembly only, as an explicit load without a contribution to the element matrix. The recorded interface stress is the contact stress and does not contain the water pressure.

The record makes sure that a crack in a material carries at least the largest water pressure of its environment, which is what a conservative cracking analysis needs.

It needs a mechanical calculation (`materi_velocity`), a pressure field (`groundflow_pressure`) and the word `-materi` in the `group_type` of the interface group. An interface group without `-materi` in its `group_type` gets no face pressure.

## Syntax

```
group_interface_groundflow_total_pressure_tension <group> <strain_normal_minimum> <water_height>
```

`<group>` is the index, the number of the interface element group. Two values follow: the opening threshold and the water level.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number of the interface group; this is the index of the record. |
| `strain_normal_minimum` | Accumulated normal strain of a facing pair above which the pair is treated as an open crack. Compression is negative, so a negative value treats the pair as a crack from the start, at zero or slightly negative normal strain. |
| `water_height` | Vertical coordinate of the water level, in the last space dimension; the static pressure at a point is `g_vert * rho * (water_height - z)`. No default: both values are required. |

## Example

An interface group at `y = 0` between a fixed side 1 and an elastic block of `E = 1000` whose top is fixed. The pressure is prescribed to -2 everywhere, gravity is -1 and the water density is 1. With the threshold -1 the pair opens at once, and with the water level at 5 the static pressure at `y = 0` is `-1 * 1 * (5 - 0) = -5`, which wins over the pore pressure -2. The water pressure pushes side 2 up by 0.005.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
groundflow_pressure
end_initia
node 1 0. 0
node 2 1. 0
node 3 0. 0
node 4 1. 0
node 5 0. 1
node 6 1. 1
element 1 -quad4 1 2 3 4
element_group 1 10
element 2 -quad4 3 4 5 6
element_group 2 0
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_type 10 -materi -groundflow
group_interface 10 -yes
group_interface_materi_memory 10 -total_linear
group_interface_materi_elasti_stiffness 10 1000. 1000.
group_interface_groundflow_total_pressure_tension 10 -1.0 5.0
bounda_dof 0 -ra 1 2 3 4 5 6 -ra -velx
bounda_dof 1 -ra 1 2 5 6 -ra -vely
bounda_dof 2 -ra 1 2 3 4 5 6 -ra -pres
bounda_time 2 0. -2. 1. -2.
force_gravity 0 -1
groundflow_density 1
print_filter 0 -node_dof -all -disy
control_timestep 0 1. 1.
control_timestep_iterations 0 20
end_data
```

The dofs of a node in this calculation are `-velx`, `-vely`, `-disx`, `-disy`, the stress components, and `-pres`. Node 3 is a node of side 2 of the interface; it moves up by 0.005 and the elastic block above it carries the same 5 as a compression, `-sigyy = -5`. The interface itself is open and its contact stress is 0:

```
node_dof  3  0 0.005 0 0.005 0 0 0 -5 0 0 -2
element_interface_intpnt_stress  1  0 0 0 0
```

Raise the threshold above the opening of the pair, or lower the water level so that the static pressure is smaller in absolute value than the pore pressure, and the pair carries -2 instead and moves by 0.002.

## Notes

- The block of `interface_element()` in `interface.cc` that reads the record runs before the assembly loop. It is entered when `materi_velocity` and `groundflow_pressure` are active and the interface group has `-materi` in its `group_type`. The record is defined in `db_records.cc` as two double values in the `GROUNDFLOW` record class.
- The opening test uses the same accumulated normal strain that the gap rule uses, with the thermal expansion subtracted when `group_interface_materi_expansion_normal` is present. The threshold is compared without a tolerance.
- The static pressure is compared with the pore pressure by absolute value, so the more compressive pressure is the one that loads the crack.
- The water pressure is added to the normal stress in the right-hand side only: there is no matrix term for the change of the static pressure with the position of the faces. The pressure is recomputed from the current coordinates of the nodes at every iteration of the step.
- The pressure pushes the faces apart and never pulls them together: a water level below the interface gives a static pressure of 0 at the interface.
- The recorded interface stress records (`element_interface_intpnt_stress`, `element_interface_stress_average`) stay the contact stress; the water pressure appears in the nodal forces only.
- The pore pressure of a group without `-groundflow` in its `group_type` is 0, so there the static pressure is compared with 0.

## Differences with the Professional version

- This program implements the record as it is described in the manual. The Professional ignores it: with and without the record its database is identical, also on an opened interface and also with a water level above or below the interface and a negative threshold (row `VG-SUCTION-DOF-CRACK` in `DIVERGENCES-PROFESSIONAL.md`).

## See also

- [group_interface](group_interface.md)
- [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md)
- [groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md)
- [interface_gap_apply](interface_gap_apply.md)

## History

Before 2026-12-05 the record added `static - head` to the right-hand side of the ground flow equation, a flow source rather than a face pressure, and its opening test read a variable that was never assigned, so it acted only with a negative threshold. It was rewritten as the face pressure of the open pairs, as the manual describes.
