# check_element_shape

Warns about elements whose Jacobian volume varies too much over the integration points.

**Status:** complete

## Description

`check_element_shape <factor>` checks the distortion of the isoparametric
elements during their integration. For each element it compares the volume
integrated at each integration point with the element's average
integration-point volume and averages the relative deviation
`|volume - average| / average` over the integration points. If that average
exceeds `factor`, a warning is printed. The check does not stop the run.
Heavily distorted elements usually point to a bad mesh: inverted or nearly
degenerate elements degrade accuracy and can slow or stall convergence.
Regular elements give a distortion of zero.

## Syntax

```
check_element_shape <factor>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `factor` | Maximum allowed average relative volume deviation. A value larger than 0 enables the check; the default 0 disables it. |

## Example

A distorted `-quad4` element (node 4 moved to (2.0, 1.5)) with the tolerance
set to 0.01:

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

The run prints a line like `Warning: element with distorted shape,
distortion=... > factor=0.01` (once per element integration pass) and still
ends normally with `CPU time`.

## Output

For each element whose average distortion exceeds the factor:

```
Warning: element with distorted shape, distortion=<d> > factor=<factor>
```

## Notes

- The warning is printed through `pri()`, so `check_warning -no` hides it.
- The message does not name the distorted element or integration point; a
  warning can appear more than once for the same element (once per element
  integration pass, for example per equilibrium iteration).
- For an axisymmetric element group the integration-point volumes include the
  radius weighting, so the distortion then reflects the radius-weighted
  volumes.

## Differences with the Professional version

No known differences.

## See also

- [check_element_node](check_element_node.md)
- [check_warning](check_warning.md)
- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)
