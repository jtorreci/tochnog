# group_materi_plasti_bounda

Reduction of the strength of soil elements next to a wall.

**Status:** complete

## Description

`group_materi_plasti_bounda` marks element nodes on a wall and lowers the strength of the elements
that touch them. The record lists the indices of boundary-condition records (`bounda_dof` or
`bounda_unknown`). An element is on the wall when the velocity or displacement part of one of its
nodes is prescribed by one of the listed records. Nodes bounded only by other records do not count,
and a listed value is never read as an element group.

The strength parameters are multiplied by a reduction factor. The default factor is `2/3`. The
companion record `group_materi_plasti_bounda_factor` gives one factor per listed boundary index, so
different walls of the same element group can have different reductions; when fewer factors than
indices are given, the last factor applies to the remaining indices. A factor `0` gives a smooth
wall.

The canonical record names are `group_materi_plasti_boundary` and
`group_materi_plasti_boundary_factor`; `group_materi_plasti_bounda` and
`group_materi_plasti_bounda_factor` are accepted as aliases in `database.cc` `db_number()`.

## Syntax

```
group_materi_plasti_bounda index bounda_index_1 [bounda_index_2 ...]
group_materi_plasti_bounda_factor index factor_1 [factor_2 ...]
```

The canonical spellings take the same values:

```
group_materi_plasti_boundary index bounda_index_1 [bounda_index_2 ...]
group_materi_plasti_boundary_factor index factor_1 [factor_2 ...]
```

Both records are variable-length lists: integer boundary indices in
`group_materi_plasti_boundary`, floating-point factors in
`group_materi_plasti_boundary_factor`, both after the element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `bounda_index_k` | Integer index of a `bounda_dof` (or `bounda_unknown`) record that defines a wall. |
| `factor_k` | Reduction factor of the wall of `bounda_index_k`, a floating-point value. The last factor repeats for the remaining indices. Default `2/3`. |

The two records have no default values of their own; without `group_materi_plasti_bounda` no element
of the group is on a wall.

## Example

A 1D bar with `E = 2` and tensile strength `1`, loaded beyond failure in two steps. Both nodes are
bounded by the listed records `0` and `1`, so the element is on the wall. The factor record gives
`0.5` for the first listed index and `0.9` for the second; the first one that triggers the wall is
`0`, so the tensile strength becomes `0.5`. The target checks `sigxx = 0.5` at node 2.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_tension 0  1.
group_materi_plasti_bounda 0 0 1
group_materi_plasti_bounda_factor 0 0.5 0.9
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 0.5 1.e-9
end_data
```

## Notes

- `group.cc` `group_materi_plasti_boundary_evaluate()` decides whether an element is on a wall. It
  walks the nodes of the element and their bounding records (`node_bounded` and
  `node_bounded_index`) and compares a listed index with the record index of a velocity or
  displacement dof. `group.cc` `plasti_wall_factor()` returns the factor of the listed index that
  matched, or the last given factor when the list is shorter, or the constant
  `BOUNDARY_REDUCTION_FACTOR` (`2/3`, `tochnog.h`) when no factor record exists.
- `elem.cc` calls `group.cc` `group_materi_plasti_boundary_evaluate()` for every element and
  passes the resulting wall state to `stress.cc` `set_stress()` and `plasti.cc` `plasti_rule()`.
  The reduction per law is:

| Law | Reduction on a wall |
|---|---|
| [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md), [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md), [group_materi_plasti_mohr_coul_direct_hardening_softening](group_materi_plasti_mohr_coul_direct_hardening_softening.md), `group_materi_plasti_matsuokanakai` | `phi`, `phi_flow` and `c` multiplied by the factor |
| [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md) | `phi`, `phi_flow` and `c` multiplied by the factor |
| `group_materi_plasti_camclay` | `M` multiplied by the factor |
| [group_materi_plasti_tension](group_materi_plasti_tension.md) | the tensile strength `sig_yield` multiplied by the factor |
| [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md) | `phi` and `c` of the failure shear stress `qf` multiplied by `2/3`; the moduli and `psi` keep the input values |
| hypoplasticity (`group_materi_plasti_hypo_*`) | the deviatoric part of the stress increment multiplied by the factor; the volumetric part is kept |
| [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md), `group_materi_plasti_tension_direct` | `phi`, `c` and `phi_flow` multiplied by the factor for `mohr_coul_direct`, unless the `_wall` record of that law is present; `group_materi_plasti_tension_direct` keeps its input `sigy` when its `_wall` record is absent (the factor is not applied to `sigy`) |

- The hardsoil wall reduction in `plasti.cc` `hardsoil_failure()` uses the constant `2/3` and does
  not read `group_materi_plasti_bounda_factor`.
- `group_materi_plasti_mpc -yes` is the other way to mark a wall: an element is on a wall when one of
  its nodes is in an `mpc_node_number` record (`group.cc`
  `group_materi_plasti_boundary_evaluate()`). Its factor is `group_materi_plasti_mpc_factor`, default
  `2/3`. When both records mark the element, the factor of the `bounda_index` wall wins. See
  [group_materi_plasti_mpc](group_materi_plasti_mpc.md).

## Differences with the Professional version

None known.

## See also

- [bounda_dof](bounda_dof.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [group_materi_plasti_mpc](group_materi_plasti_mpc.md)

## History

Before the per-index factors were introduced, the wall factor of an element group was the single
constant `2/3`; the current form follows the boundary record list and the factor list of the
Professional version.
