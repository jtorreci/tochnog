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

Open differences of `post_calcul` (class B, not decided yet):

- More than 95 `post_calcul` values stop the GNU with "MCALCUL too small.
  Increase it in tochnog.h and recompile."; the Professional 02-08-2026
  accepts at least 810 (DIVERGENCES `C138-MCALCUL`). Until 2026-12-08 the
  GNU limit was 20 (BACKLOG C138; test
  `validation-suite/test-2026/post_calcul_items_many1.dat`, 27 values).
- `-privec` with three equal principal values (hydrostatic stress): both
  programs write three orthogonal vectors, but their directions are
  arbitrary and differ. Until 2026-12-08 the GNU copied one eigenvector
  twice (BACKLOG C137; test `post_calcul_privec_equal1`).
- Item names as input: the GNU accepts only the slot number
  (`-node_dof_calcul 8`), not the label (`-va0_sig`), in `target_item`
  and `control_print_node`; with `-materi_stress` as item it writes the
  three `-privec` components in one `ve0_sig.N` file. The Professional
  accepts the labels, rejects the `-materi_stress` form and uses
  `-ve0x_sig` (DIVERGENCES `C139-CALCUL-ITEM-NAMES-INPUT`; BACKLOG C139).
