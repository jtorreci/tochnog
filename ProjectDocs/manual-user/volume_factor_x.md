# volume_factor_x

Sets a piecewise-constant volume factor as a function of the global x coordinate.

**Status:** complete

## Description

`volume_factor_x` defines a thickness (2D) or cross-sectional area (1D) factor that depends on the global
x coordinate. It is read at every integration point by `volume_factor()` in `volume.cc`.

The factor is 1 left of the first given x and from the last given x on. Between two given x values it is
the factor listed after the left x. The record multiplies the polynomial `volume_factor` and
`group_volume_factor` when those are also present.

## Syntax

```
volume_factor_x 4. 2. 8.
```

An odd number of values, at least three: x positions and the factor of the interval to their right
alternate. No index. Double precision.

Geometry: `volume_factor_x 4. 2. 8.` gives factor 1 up to x = 4, factor 2 from x = 4 to x = 8, and factor
1 beyond x = 8.

## Parameters

| Parameter | Meaning |
|---|---|
| `x0 ... xn` | x coordinates of the interval ends, increasing. |
| `fac01 ...` | Factor of the interval between the preceding x and the next x. |

`volume_factor()` in `volume.cc` requires an odd count of values of at least three. Otherwise it prints a
warning and ignores the record:

```
Warning: volume_factor_x needs an odd number of values (x0 fac01 x1 fac12 ... xn) - the record is neglected
```

## Example

```tochnog
(
An 8x1 quad4 chain pulled in x with thickness 1 up to x = 4 and 2 from x = 4 to x = 8.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
options_mesh -fixed_in_space -fixed_in_space
options_convection -no
options_inertia -no
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 3. 0.
node 5 4. 0.
node 6 5. 0.
node 7 6. 0.
node 8 7. 0.
node 9 8. 0.
node 10 0. 1.
node 11 1. 1.
node 12 2. 1.
node 13 3. 1.
node 14 4. 1.
node 15 5. 1.
node 16 6. 1.
node 17 7. 1.
node 18 8. 1.
element 1 -quad4 1 2 10 11
element 2 -quad4 2 3 11 12
element 3 -quad4 3 4 12 13
element 4 -quad4 4 5 13 14
element 5 -quad4 5 6 14 15
element 6 -quad4 6 7 15 16
element 7 -quad4 7 8 16 17
element 8 -quad4 8 9 17 18
element_group 1 0
element_group 2 0
element_group 3 0
element_group 4 0
element_group 5 0
element_group 6 0
element_group 7 0
element_group 8 0
group_type 0 -materi
group_materi_density 0 1.0
group_materi_elasti_young 0 1000.0
group_materi_elasti_poisson 0 0.3
group_materi_membrane 0 -yes
group_materi_memory 0 -updated_without_rotation
bounda_unknown 0 1 -velx -vely
bounda_time 0 0. 0. 100. 0.
bounda_unknown 1 10 -velx -vely
bounda_time 1 0. 0. 100. 0.
bounda_force 2 -ra 9 18 -ra -velx
bounda_time 2 0. 1.e-2 100. 1.e-2
volume_factor_x 4. 2. 8.
control_timestep 1 0.1 0.1
target_item 10 -node_dof 9 -velx
target_value 10 1.2e-3 1.5e-4
target_item 20 -node_dof 3 -sigxx
target_value 20 2.e-2 2.e-3
target_item 30 -node_dof 7 -sigxx
target_value 30 1.e-2 1.5e-3
end_data
```

The right half (elements 5 to 8) carries thickness 2: `sigxx` is 2e-2 in the left half and 1e-2 in the
right half, and the tip `velx` target is 1.2e-3.

## Notes

The factor is evaluated per integration point at the x coordinate `coord[0]`. The interval rule of
`volume_factor()` in `volume.cc` is: factor 1 for `x < x0`, factor `fac_i` for `x_i <= x < x_{i+1}`, and
factor 1 for `x >= xn`.

## Differences with the Professional version

No known differences.
