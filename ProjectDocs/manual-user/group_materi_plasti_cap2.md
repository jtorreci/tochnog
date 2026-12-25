# group_materi_plasti_cap2

Ellipsoidal cap plasticity with a hardening table.

**Status:** complete

## Description

`group_materi_plasti_cap2` is the Professional name of the cap plasticity record; the same record is
also accepted as `group_materi_plasti_cap` in `database.cc` `db_number()`. The model combines a
Drucker-Prager type shear surface with a hardening cap for soils and granular materials. The
parameters are the cohesion `c`, the friction angle `phi`, the cap shape parameter `alpha`, the cap
radius `R`, and a table that gives the cap pressure `pb` as a function of the accumulated plastic
volumetric strain.

With `p` the mean stress positive in compression, `q` the equivalent deviatoric stress, `t =
sqrt(3)*q` and `epp_vol` the absolute value of the trace of the plastic strain dof, the record
computes

```
pa = (pb - R*c) / (1 + R*tan(phi))
f  = sqrt((p - pa)^2 + (R*t / (1 + alpha - alpha/cos(phi)))^2) - R*(c + pa*tan(phi))
```

The flow rule is associative (`f_flow = f_yield`). `pb` is read from the table at `epp_vol`; the
table is not part of a history dof, so the hardening is the table itself.

## Syntax

```
group_materi_plasti_cap2 index c phi alpha R e1 p1 [e2 p2 ...]
```

The record has four floating-point values followed by the table values, all floating-point. The
initialization part must contain `materi_stress` and `materi_strain_plasti`
(`check.cc` `check()`). The record has a variable length: four values `c phi alpha R` followed by
the table.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `c` | Cohesion. |
| `phi` | Friction angle in radians; `cos(phi)` must not be zero. |
| `alpha` | Cap shape parameter. `1 + alpha - alpha/cos(phi)` must not be zero. |
| `R` | Cap radius; `1 + R*tan(phi)` must not be zero. |
| `e1 p1`, `e2 p2`, ... | Table of plastic volumetric strain `e` and cap pressure `p`. |

The table is read by `math.cc` `table_xy()`:

- two or more `e p` pairs are interpolated linearly in `e`; the first `e` must be smaller than the
  second and the queried strain must lie inside the table range, otherwise the run stops with a data
  error;
- one pair is read as a constant `pb` equal to its second value;
- a single value is read as a constant `pb` equal to that value.

## Example

A single plane-strain quad4 in confined compression with `E = 1000`, `poisson = 0.3`, a large
cohesion `c = 1e6` that keeps the yield function negative, `phi = 0.5`, `alpha = 0.5`, `R = 0.1`
and the table `(0, 100), (1, 500)`. The target checks the elastic stress `sigxx = -0.5769` at the
center of the element.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 0 100 0
bounda_time  3  0 -0.002 100 -0.002
bounda_unknown  0  -ra 1 3 -ra -velx
bounda_unknown  1  -ra 2 4 -ra -velx
bounda_unknown  2  -ra 1 2 -ra -vely
bounda_unknown  3  -ra 3 4 -ra -vely
control_timestep  0  0.05 0.5
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_elasti_young  0  1000
group_materi_elasti_poisson  0  0.3
group_materi_memory  0  -updated_without_rotation
group_materi_plasti_cap2  0  1000000 0.5 0.5 0.1 0 100 1 500
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_mesh   -fixed_in_space -fixed_in_space
options_stabilization   -static
post_point  1  0.5 0.5
target_item  1  -post_point_dof 1 -sigxx
target_value  1  -0.5769 0.02
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` registers `group_materi_plasti_cap` as a
  variable-length floating-point record of the material class; `database.cc` `db_number()` maps
  `group_materi_plasti_cap2` to the same record.
- `plasti.cc` `plasti_rule()` reads `c` from the first value, `phi` from the second, `alpha` from
  the third and `R` from the fourth. The rest of the record is the `e`-`p` table. The plastic
  volumetric strain is the absolute value of the sum of the three diagonal components `xx`, `yy`
  and `zz` of the `materi_strain_plasti` dofs.
- Data errors on `group_materi_plasti_cap2` are raised by `plasti_rule()` when
  `1 + R*tan(phi) == 0`, `cos(phi) == 0`, `1 + alpha - alpha/cos(phi) == 0`, or when the table does
  not contain the queried strain (`math.cc` `table_xy()`).
- The law is evaluated with the other plastic laws of the group; the driver activates the law with
  the largest yield function value.
- The plastic strain of the cap laws can be printed separately with
  [materi_strain_plasti_cap](materi_strain_plasti_cap.md).

## Differences with the Professional version

None known.

## See also

- [group_materi_plasti_cap1](group_materi_plasti_cap1.md)
- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)

## History

The record was documented under the Professional name `group_materi_plasti_cap2`; both spellings
select the same law and data layout.
