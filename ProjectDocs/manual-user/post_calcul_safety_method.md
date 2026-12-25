# post_calcul_safety_method

Selects which stress components the hydraulic safety factors of `post_calcul` are
computed from.

**Status:** complete

## Description

`post_calcul_safety_method` determines how the operators
`post_calcul -materi_stress -safety_piping` and `-safety_lifting` are evaluated.

`safety_lifting` gives `(sigma_i + p_total) / p_total` and `safety_piping` gives
`(sigma_i + p_dynamic) / p_dynamic`, with the sign convention of Tochnog
(compression negative, water pressures negative). `p_total` is the total pore
pressure and `p_dynamic` is the excess over the static pressure of the level,
`p_dynamic = p_total - p_static`; both come from `groundflow_phreatic_coord()`
in `groundfl.cc`, and [post_calcul_static_pressure](post_calcul_static_pressure.md)
replaces the static pressure that enters `p_dynamic`. A safety factor of 2
therefore means that the compressive stress equals the pressure.

`sigma_i` is selected by the method:

- `-vertical` (default): one value, the normal stress normal to the horizontal
  direction, `sigma_xx` in 1D, `sigma_yy` in 2D and `sigma_zz` in 3D.
- `-prival`: three values, the three principal stresses.
- `-global`: three values, the global normal stresses `sigma_xx`, `sigma_yy` and
  `sigma_zz`.

The record holds one integer, has no index, and is read in `calcul.cc` both by
`calculate()`, which builds the item names, and by `calculate_operat()`, which
computes the values. When the pressure in the denominator is (almost) zero the
factor is the value of
[post_calcul_safety_default](post_calcul_safety_default.md); a computed factor
above [post_calcul_safety_maximum](post_calcul_safety_maximum.md) is capped.

## Syntax

```
post_calcul_safety_method -vertical
post_calcul_safety_method -prival
post_calcul_safety_method -global
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-vertical` | The vertical normal stress, one value per item (default). |
| `-prival` | The three principal stresses, three values per item. |
| `-global` | The three global normal stresses, three values per item. |

## Example

The ground column of
[post_calcul_safety_default](post_calcul_safety_default.md) with the three
global normal stresses:

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
groundflow_phreatic_level 0.25
groundflow_density 1.
force_gravity 0. -10.
group_type 0 -materi -groundflow
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 100.
group_materi_density_groundflow 0 2. 2.
group_groundflow_permeability 0 1.e-5 1.e-5
bounda_dof 10 1 -topres
bounda_time 10 -10.
bounda_dof 20 1 -velx -vely
bounda_time 20 0.
bounda_dof 30 3 -velx
bounda_time 30 0.
bounda_dof 40 2 -velx
bounda_time 40 0.
bounda_dof 50 4 -velx
bounda_time 50 0.
post_calcul_safety_method -global
post_calcul -materi_stress -safety_piping -materi_stress -safety_lifting
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -safety_piping_global_y
target_value 0 4.395833 1.e-4
target_item 1 -node_dof_calcul 1 -safety_lifting_global_y
target_value 1 3.546875 1.e-4
end_data
```

At node 1 the vertical stress is -25.46875, the dynamic pressure -7.5 and the
total pressure -10. The items of the y direction are the piping factor 4.395833
and the lifting factor 3.546875; the targets check both.

## Output

With `-vertical` one value per operator and point, item names `safety_piping` and
`safety_lifting`. With `-prival` three values per operator and point, item names
`safety_piping_prival_0` to `safety_piping_prival_2` and
`safety_lifting_prival_0` to `safety_lifting_prival_2`. With `-global` three
values per operator and point, item names `safety_piping_global_x`,
`..._global_y`, `..._global_z` and the same for `safety_lifting`. All of them
are labels that `target_item` accepts for the calculated records.

## Notes

- `-prival` takes the values of the principal stresses in descending order:
  `..._prival_0` belongs to the largest principal stress and `..._prival_2` to
  the smallest, the most compressive one. That is the reverse of the order in
  which a `-prival` item of `post_calcul` itself lists the principal values.
- `-global` uses the diagonal components in the order x, y and z, in 1D and 2D
  as in 3D.
- The records need a groundflow analysis: `-safety_piping` and `-safety_lifting`
  are calculated only when the pressure unknown `groundflow_pressure` is
  present.

## Differences with the Professional version

- `-prival` order: the GNU writes the factor of the largest principal stress to
  `..._prival_0` and that of the smallest to `..._prival_2`, as described
  above. The order was not re-measured against the Professional after the
  principal values were reordered; the reference benchmark values were recorded
  with the vertical stress equal to the smallest principal stress.

## See also

- [post_calcul_safety_default](post_calcul_safety_default.md)
- [post_calcul_safety_maximum](post_calcul_safety_maximum.md)
- [post_calcul_static_pressure](post_calcul_static_pressure.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
- [post_calcul_label](post_calcul_label.md)
