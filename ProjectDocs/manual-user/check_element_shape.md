# check_element_shape

Warns when the integration-point volumes of an element deviate too much from their average.

**Status:** complete

## Description

`check_element_shape <factor>` turns on a distortion warning that `pol()`
(`polynom.cc`) evaluates whenever it builds an element's integration rule. For
the `npoint` points of the rule it uses the point volumes `volume[ipoint]`:
quadrature weight times the determinant of the Jacobian, the reference-cell
area or volume factor, and the radius factor `2 pi r` for an axisymmetric
group. It computes the average of the absolute point volumes and the mean over
the points of the relative deviation `|volume - average| / average`. When the
average is greater than zero and that mean exceeds `factor`, a warning is
printed and the run continues. An element whose point volumes are all zero is
not reported by this check.

The check helps to spot a bad mesh: strongly distorted, inverted or nearly
degenerate elements reduce accuracy and can slow convergence.

## Syntax

```
check_element_shape <factor>
```

`check_element_shape` is a `DOUBLE_PRECISION` record of length 1 without an
index (`db_records.cc`). `top.cc` reads it with the default 0
(`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `factor` | Threshold for the mean relative volume deviation. A value greater than 0 enables the check; 0 (the default) and negative values disable it. |

## Example

A distorted `-quad4` element, with node 4 moved to (2.0, 1.5), and a tolerance
of 0.01:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 2.0 1.5
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
check_element_shape 0.01
end_data
```

The run prints `Warning: element with distorted shape, distortion=0.164957 >
factor=0.01` (once per integration of the element) and still ends with `CPU
time` and exit status 0.

## Output

For each element whose mean relative deviation exceeds the factor:

```
Warning: element with distorted shape, distortion=<d> > factor=<factor>
```

Both numbers are printed with `%g`.

## Notes

- Implementation: the check is in `pol()` in `polynom.cc`. `top.cc` reads the
  factor once into `check_element_shape_factor`.
- The message is printed through the single-string `pri( const char * )` in
  `pri.cc`, so `check_warning -no` hides it.
- The message names neither the element nor the integration point, and it can
  appear more than once for the same element, because `pol()` runs for the
  element in every equilibrium iteration and in other element passes.
- The volumes include the quadrature weights, so they are not geometric
  volumes alone. A rule whose weights differ between its points therefore
  reports a nonzero distortion for a regular element: a straight `-tria6`
  element with the 7-point rule gives about 0.657. Rules with equal weights
  at every integration point give 0 for a straight affine element.
- For an axisymmetric element group every point volume includes the radius
  factor `2 pi r`, so the ratio reflects radius-weighted volumes.
- Several internal element passes set the factor to zero while they call
  `pol()`, so no warning is printed there: integration-point state convection in
  `convect_intpnt_state()` (`map.cc`), element force in `calcul_force.cc`, element removal in `mesh_remove.cc`,
  `element_dof_nodal_set()` (`miscel.cc`) and `element_intpnt_set()`
  (`polynom.cc`), and the integration point reset in `data.cc`.

## Differences with the Professional version

None known.

## See also

- [check_element_node](check_element_node.md)
- [check_warning](check_warning.md)
- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)
