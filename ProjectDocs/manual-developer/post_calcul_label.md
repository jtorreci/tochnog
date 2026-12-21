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
- Since 2026-12-17 the number of values is limited only by the 95 pairs of
  the `post_calcul` input record (`DATA_ITEM_SIZE` words). `tochnog.h`:
  `MCALCUL_ITEM` 16, the most values of one pair (3D `-force`); `MCALCUL` =
  95 x 16, only for buffers and the one-index records
  `POST_CALCUL_SCAL_VEC_MAT` and `POST_CALCUL_UNKNOWN_OPERAT` (2 entries per
  value); `MCALCUL_START` 95, the initial `data_length` of `NODE_DOF_CALCUL`
  and the `POST_*_DOF_CALCUL` records.
- A record takes `data_length` values in every node, so a fixed `MCALCUL`
  would cost 12 KB per node in every model. `calculate()` (`calcul.cc`)
  instead makes the records longer, before the node loop, when the next pair
  may not fit: `db_data_length_increase()` (`database.cc`) keeps the stored
  values in all versions. It must not run in a parallel loop. `db()` PUT does
  the same for a longer record in the input (a `.dbs` read back).
- Routines that read any record into a fixed buffer use `MCALCUL`:
  `print_node.cc`, `print_hi.cc`, `print_da.cc`, `print_el.cc`, `error.cc`,
  `post.cc` (`post_node`, and the record `POST_NODE_RESULT`), `repeat.cc`,
  `data.cc`. New ones must do so too; `DATA_ITEM_SIZE` is not enough.
  (Since C209 T3 new code reads with `db_get_vec()` instead, see below.)
- `print_dx.cc` `field_names` had its two dimensions exchanged (100 names of
  1000 characters, checked against 1000 names): corrected.
- Tests `post_calcul_items_many1` (27 values), `_many2` (810), `_many3` (99
  values in the input).

## C138 pairs (2026-12-19)

- `tochnog.h` `MCALCUL_PAIRS` 300, the Professional 02-08-2026 limit
  (probes: 300 `-materi_stress -prival` pairs run, 301 stop with "Error
  detected for data item : post_calcul"); `MCALCUL` = `MCALCUL_PAIRS` x
  `MCALCUL_ITEM` = 4800 values.
- `database.cc`: `data_length` of `POST_CALCUL` 2 x `MCALCUL_PAIRS`,
  `POST_CALCUL_LIMIT` 2 x `MCALCUL_PAIRS`, `POST_CALCUL_MULTIPLY`
  `MCALCUL_PAIRS` (they were `DATA_ITEM_SIZE`, 95 pairs). A longer
  `post_calcul` stops in `db()` PUT with "Error: too many unknown / operator
  pairs in post_calcul" and `db_error()` ("Error detected for data item :
  post_calcul", the Professional message).
- Fixed buffers of these records: `calculate()` (`calcul`,
  `multiply_factor`, `limit_value`) and `top.cc` (`pc_ival`, the apparent
  Young / Poisson capture).
- Not changed: the `-force` partner records
  (`post_calcul_materi_stress_force_*`), still `DATA_ITEM_SIZE`.
- The Professional stops with "Program error, assertion failed" above
  about 1000 values (112 `-privec` pairs, 1008 values); the GNU runs them
  (DIVERGENCES `C138-MCALCUL`, class D).
- Tests `post_calcul_items_pairs300` (node_dof_calcul = Professional to
  1e-13) and `post_calcul_items_pairs301_error`.

## C209 T3: dynamic post_calcul buffers (2026-12-21)

- The item names are no longer the fixed arrays
  `post_calcul_names[MCALCUL][MCHAR]` (960 KB): `initia.cc` keeps two
  `std::vector<std::string>` behind `post_calcul_name(i)`,
  `post_calcul_name_without_extension(i)`, `post_calcul_name_set(i, name,
  name_without_extension)` and `post_calcul_names_clear()` (`tochnog.h`).
  The reading rules of the arrays are kept: an item never named reads as
  `""` (also out of range, e.g. a `.dbs` read back before `calculate()`),
  and the vectors grow but never shrink, so names of a former
  `calculate()` with more items stay readable. Every reader (`print_*`,
  `miscel.cc` target_item slots) calls the accessors.
- `calculate()` (`calcul.cc`) registers each value with one local helper
  `calcul_add_item(name, name_without_extension, scal_vec_mat)` (it was
  20 copies of six lines); `POST_CALCUL_SCAL_VEC_MAT` and
  `POST_CALCUL_UNKNOWN_OPERAT` are built in `std::vector`s and written
  with `db_put()`. `POST_CALCUL`, `POST_CALCUL_MULTIPLY`, `POST_CALCUL_LIMIT`
  and the nodal / post-point `*_DOF_CALCUL` records are read with
  `db_get_vec*()`: no buffer of `MCALCUL` values remains on the stack
  (`dof_calcul`, `ncalc`, `calcul`, `multiply_factor`, `limit_value`, the
  per-thread buffer of `parallel_calcul_node()`).
- The readers of these records use `db_get_vec*()` too: `print_g5.cc`,
  `print_g6.cc`, `print_vt.cc`, `print_pl.cc`, `print_node.cc`,
  `print_materi_stress_force.cc`, `print_gi.cc`, `print_gm.cc`,
  `print_fr.cc`, `print_dx.cc`, `print_db.cc`, `print_dl.cc`, `top.cc`
  (`pc_ival`). `post.cc` `post_node`: the summed values `post_node_result`
  are a `std::vector<double>` as long as the summed record, the per-thread
  `work` buffer a `db_get_vec()` result.
- Unchanged: the 300-pair input limit and its message (`db()` PUT), the
  `data_length` of the post_calcul records (`.dbs` and storage), the
  `MCALCUL` caps of `print_node.cc` (files per print) and `print_dx.cc`
  (`MAX_FIELD`), the `miscel.cc` slot search bound. The generic buffers
  that read any record (`data.cc`, `error.cc`, `print_da.cc`,
  `print_hi.cc`, `print_el.cc`, `repeat.cc`, `print_node.cc` `dval`,
  `post.cc` `post_integrate`) took `MCALCUL` values until C209 T5 (2026-12-21), now record-sized vectors (`record_value_number_check.md`).
- Verification: the outputs of the 2181 inputs of the suite and the sfnet
  corpus are byte-identical to the previous build
  (`scripts/output_baseline.sh`, one thread); unit test
  `tests/unit/post_calcul_names_test.cc`.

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
