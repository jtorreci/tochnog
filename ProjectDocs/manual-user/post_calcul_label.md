# post_calcul_label

The names of the items that `post_calcul` calculated, as the database file
records them.

**Status:** complete

## Description

`post_calcul_label` is an output record. The database file (`.dbs`) written at
the end of a run holds the record followed by one name per calculated value, in
the order of `node_dof_calcul` and the other `*_dof_calcul` records. An item
that produces several values, for example `-prival` with its three principal
values, has one name per value.

The names are built and registered in `calcul.cc` (`calculate()`), stored
in `initia.cc` (`post_calcul_name_set()` and `post_calcul_name()`) and
written by `print_database()` in `print_db.cc`. They are built as
`<operator>_<unknown>`, for example `a_ept` for the average total strain,
`va0_sig` for a principal stress, `s_ept` for the size of a total strain matrix,
`to_pres` for a total pressure and `safety_piping` for a hydraulic safety
factor. Each name is printed with a leading `-`.

The record can appear in an input file, for example a database file that is read
back. `input.cc` reads the names and stores nothing from them, so a copied
`post_calcul_label` never changes the calculation.

## Syntax

```
post_calcul_label -name_0 -name_1 ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-name_i` | Name of one calculated value, in the order of the calculated records. The database writes one name per value. |

## Example

The base model with two `post_calcul` items and a label record in the input:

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
node 4 1 1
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
post_calcul -materi_stress -average -materi_stress -size_tot
post_calcul_label -a_sig -s_sig
control_timestep 0 1 1
target_item 0 -node_dof_calcul 1 -s_sig
target_value 0 0. 1.e-6
end_data
```

The model has no load, so both values are zero. The database written by this
run holds the line `post_calcul_label  -a_sig -s_sig`: the names that
`calculate()` generated for the two items. The record in the input file is
read and ignored, so whatever names it carries, the database line always
holds the generated ones.

## Output

In the database file, written by `print_db.cc` when the file is printed:

```
post_calcul_label  -a_sig -s_sig
```

One `-name` per calculated value, in the order of `node_dof_calcul`.

## Notes

- The names are the labels that `target_item` and `control_print_node` accept
  for the item of a calculated record, as `-k0_sig` in
  [post_calcul_k0](post_calcul_k0.md) or `-safety_piping` in
  [post_calcul_safety_method](post_calcul_safety_method.md).
- A name that the run does not calculate stops the run at the target check or
  at the print, because no slot of the calculated record belongs to it.

## Differences with the Professional version

- The item names follow the Professional: the generic operators are written
  `<operator>_<unknown>`, as in `-a_ept`, `-va0_ept`, `-ve0x_sig`, `-s_ept`,
  `-sd_sig` and `-abs_temp`; the pressure, safety and apparent items carry the
  same names as in the Professional `.dbs` (`-to_pres`, `-st_pres`, `-dy_pres`,
  `-safety_piping`, `-young_apparent`). Operators that only exist in the GNU
  keep a GNU name (`-mises-sig`, `-pmsig`, the `-force` items `norx_sig` and
  the like).
- The number of unknown / operator pairs of `post_calcul` is limited to 300
  in both programs (`MCALCUL_PAIRS` in `tochnog.h`); above that
  `database.cc` stops the input with `Error: too many unknown / operator
  pairs in post_calcul; the maximum (MCALCUL_PAIRS in tochnog.h) is 300`
  and `Error detected for data item : post_calcul`. An item holds at most
  16 values (`MCALCUL_ITEM`) and the record 4800 in total (`MCALCUL`),
  while the Professional stops with `Program error, assertion failed` above
  about 1000 values: row `C138-MCALCUL` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- With `-privec` and three equal principal values (a hydrostatic stress) both
  programs write three orthogonal vectors whose directions are arbitrary and
  differ.
- The GNU accepts the words of the label grammar (`abs_`, `a_`, `n_`, `p_`,
  `s_`, `sd_`, `va0_`..`va2_`, `ve0x_`..`ve2z_`, `mises-`, `pm`) as item
  names in `target_item` and `control_print_node`; the Professional registers
  each label as a keyword of its own.
- The form `control_print_node -node_dof_calcul -materi_stress`, which prints
  all items of that unknown, exists only in the GNU; the Professional rejects
  it.

## See also

- [post_calcul_multiply](post_calcul_multiply.md)
- [post_calcul_limit](post_calcul_limit.md)
- [post_calcul_k0](post_calcul_k0.md)
- [post_calcul_safety_method](post_calcul_safety_method.md)
- [control_print_node](control_print_node.md)
- [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md)

## History

The names were changed to the `<operator>_<unknown>` pattern of the
Professional in the K12 alignment of 2026-11-25 (BACKLOG C109); before, the GNU
wrote them without a separator, as `aept`. The pair limit of 300 and the
rejection of a 301st pair were aligned in the C138 work of 2026-12-19; before,
the GNU stopped above 95 pairs.
