# post_calcul_label

## Description

`post_calcul_label label_0 label_1 ...` (manual Professional 6.904). An
output record: after a calculation the database file (`.dbs`) holds the
names of the items calculated by `post_calcul`, one name per value, in the
order of `node_dof_calcul` / `post_point_dof_calcul`.

You do not give this record yourself. When an input file holds it (for
example a database file read back), its names are ignored.

## Usage

The record appears in the `.dbs` file, for example:

```
post_calcul_label  -a_ept -va0_ept -va1_ept -va2_ept -s_ept
```

for `post_calcul -materi_strain_total -average -materi_strain_total -prival
-materi_strain_total -size_tot` in 1D. The names can be used as
`target_item` labels and in `control_print_vtk_dof_calcul`.

## Example

`validation-suite/test-2026/post_calcul_modify1.dat` (the input holds a
`post_calcul_label` copied from the Professional, which is ignored; the
`.dbs` gets the GNU names).

## Differences with the Professional version

Labels: none. Since K12 (owner 2026-11-25: naming follows the Professional) the
generic operators are named `<operator>_<unknown>` as in the Professional
`.dbs` (`-a_ept`, `-va0_ept`, `-ve0x_sig`, `-s_ept`, `-sd_sig`, `-abs_temp`);
before, the GNU used the manual example without separator (`-aept`,
BACKLOG C109). The pressure, safety and apparent names were already the
same (`-to_pres`, `-safety_piping`, `-young_apparent`). The GNU-only
operators keep their names (`mises-sig`, `pm`...).

Differences of `post_calcul`:

- `post_calcul` accepts at most 300 unknown / operator pairs, as the
  Professional 02-08-2026 (C138, 2026-12-19: 301 pairs stop with "Error
  detected for data item : post_calcul" in both programs). The GNU accepts
  any number of values for these pairs (up to 4800); the Professional stops
  with "Program error, assertion failed" above about 1000 values (112
  `-materi_stress -privec` pairs, 1008 values; 111 pairs, 999 values, run):
  DIVERGENCES `C138-MCALCUL`, class D. Until 2026-12-19 the GNU stopped
  above 95 pairs, until 2026-12-17 above 95 values, until 2026-12-08 above
  20 (BACKLOG C138; tests `post_calcul_items_many1`, `post_calcul_items_many2`
  with 810 values, `post_calcul_items_many3` with a long record in the
  input, `post_calcul_items_pairs300`, `post_calcul_items_pairs301_error`).
- `-privec` with three equal principal values (hydrostatic stress): both
  programs write three orthogonal vectors, but their directions are
  arbitrary and differ. Until 2026-12-08 the GNU copied one eigenvector
  twice (BACKLOG C137; test `post_calcul_privec_equal1`).
- Item names as input (since 2026-12-08, C139, = Professional): a label
  (`-va0_sig`, `-ve0x_sig`, `-abs_temp`, ...) is accepted as the item of
  `target_item` and `control_print_node`, besides the slot number; a word
  that is not an item name (`-bogus_sig`) stays "I do not know". With
  `control_print_node` an exact label prints that item only, in a file of
  that name (`ve0x_sig.<index>`, e.g. `ve0x_sig.0000`). The GNU accepts the words that follow
  the label grammar (operator prefix `abs_`, `a_`, `n_`, `p_`, `s_`,
  `sd_`, `va0_`..`va2_`, `ve0x_`..`ve2z_`, `mises-`, `pm`); the
  Professional registers each label as a keyword. A label of an item the
  run does not calculate stops at run time (target or print error). Tests
  `post_calcul_item_name_input1`, `post_calcul_item_name_error1`.
- The `-materi_stress` form of `control_print_node -node_dof_calcul`
  (all items of that unknown, the GNU adaptation) is kept; the
  Professional rejects it.
