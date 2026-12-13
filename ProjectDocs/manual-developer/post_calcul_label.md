# post_calcul_label

## Implementation (F5 T2 V8)

- **Record:** `database.cc`, INTEGER, variable length, no index, class
  POST. It is never stored: the database holds numbers and enum names only.
- **Input:** `input.cc` (`input()`, data part). For this record every
  value is read and ignored (`ival[iv] = 0`, no enum lookup), and the store
  loop is skipped (`ready=(idat==POST_CALCUL_LABEL)`). A Professional
  `.dbs` with the record can therefore be read.
- **Output:** `print_db.cc`, `print_database()`, before `end_data` of a
  full database print (`-yes`, `-everything`, last database): when
  `POST_CALCUL_SCAL_VEC_MAT` exists, it writes `post_calcul_label` with
  `post_calcul_names[0..ncalcul-1]` (`calcul.cc`, `calculate()`).

## C137 / C138 (2026-12-08)

- `math.cc` `sort()`: with three equal values `min_indx == max_indx`;
  the order is now kept (0, 1, 2) so the three eigenvectors stay
  distinct. Professional probes (hex8, uniform expansion): three
  orthogonal vectors, the same set as the GNU solver gives in one probe
  and a different one in another (degenerate case). Test
  `post_calcul_privec_equal1` (build_safe checks orthogonality and length
  2 with `LC_ALL=C awk`: a Spanish locale reads `3.3e-02` as 3).
- `tochnog.h` `MCALCUL` = `DATA_ITEM_SIZE/2` = 95 (was 20): the limit of
  the `NODE_DOF_CALCUL`, `POST_POINT_DOF_CALCUL`, `POST_LINE_DOF_CALCUL`,
  `REPEAT_SAVE_RESULT` lengths and of the `dof_calcul` buffers.
  `POST_CALCUL_UNKNOWN_OPERAT` stores 2 entries per item in a
  `DATA_ITEM_SIZE` record (and `calculate()` / `print_node.cc` /
  `print_materi_stress_force.cc` buffers of that size), so 95 is the
  largest value without resizing those. The Professional accepts at least
  810 values (90 `-privec` blocks). Test `post_calcul_items_many1`.

## Pending

- The generic names are built in `calcul.cc` (`calculate()`) as
  `<operator>_<unknown>` (`a_ept`, `va0_ept`, `ve0x_sig`), the Professional
  `.dbs` names (K12, owner 2026-11-25; until then `aept`, class A C109).
  They are also the vtk / gmsh / node print names and `target_item` labels.
- A single `control_print -post_calcul_label` to the screen is not
  supported (the record is only in the `.dbs`).

## Verification

`post_calcul_modify1`: the `.dbs` line is checked in
`scripts/build_safe.sh`; the input copy of the Professional record runs.

## Item names as input (C139, 2026-12-08)

- `database.cc` `db_calcul_name_code()`: a word with a post_calcul
  operator prefix (`abs_`, `a_`, `n_`, `p_`, `s_`, `sd_`, `va0_`..`va2_`,
  `ve0x_`..`ve2z_`, `mises-`, `pm`) gets a code above `MDAT` in a static
  table (`MCALCUL_NAME_INPUT` 64 words, hardcoded); `db_name()` returns
  the word for these codes. No other db function accepts the codes.
- `input.cc` (generic INTEGER reader): for `TARGET_ITEM` and
  `CONTROL_PRINT_NODE` only, an unknown `-word` after the first value is
  stored as `-code` instead of "I do not know".
- Consumers unchanged: `miscel.cc` (target) matches
  `db_name(labs(item))` against `post_calcul_names`; `print_node.cc`
  now takes an EXACT name match first (one item, file named after it)
  before the substring / unknown matching.
- Professional 02-08-2026 probes (scratch "c139", `-privec` model):
  `-ve0x_sig` accepted in both records, `-va0_sig` (not calculated)
  rejected by `control_print_node`, `-bogus_sig` "I do not know"; the GNU
  gives the same three outcomes.
- Pending: the Professional registers the labels as keywords for every
  record; the GNU only for these two records.
