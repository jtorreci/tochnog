# Small enum inventory

P7 keeps record numbers and observable output unchanged. This inventory covers enum
definitions in tracked C and C++ source and header files, including the vendored
SuperLU headers; comments mentioning enums are not definitions.

| Location and block | Decision and reason |
| --- | --- |
| `tochnog.h`: version constants, including `MVERSION` | Kept plain: versions index database arrays, and `MVERSION` is an array bound and loop limit. |
| `tochnog.h`: record constants through `LAST_DUMMY` | Kept untouched: numeric values index database tables and are written to `.dbs`. |
| `area.cc`: `PrismFace` (`FACE_*`) | Converted to `enum class`; `prism_face_kind`, `prism_face_shape`, `prism_face_integrals`, and their local callers pass face labels as this type. No integer storage or casts are needed. |
| `plasti_i.cc`: `Num_pl_model` | Kept plain: `num_plasti` indexes `vector_plasti` (`plasti_incr()` selects the rule with `vector_plasti[num_plasti]`). |
| `plasti_i.cc`: `Integration_scheme` | Kept plain: `ischem` indexes `countv` (`countv[ischem]` in `plasti_incr()`). |
| `plasti_i.cc`: `Tskh_mode` | Converted to `enum class`; `Tskh_general_plasti::mode` is the only storage, and constructor arguments and the two mode comparisons in `give_f()` use named values, not arithmetic or integer storage. |
| `so_linear.h`: `LinearSolverKind` | Kept plain: the solver interface and callers exchange `long int` kinds, so conversion would spread casts or change that interface. |
| `tn_error.h`: `tn::error_mode` | Already an `enum class`; retained. |
| `third_party/superlu/superlu_enum_consts.h`: `yes_no_t`, `fact_t`, `rowperm_t`, `colperm_t`, `trans_t`, `DiagScale_t`, `IterRefine_t`, `MemType`, `stack_end_t`, `LU_space_t`, `norm_t`, `milu_t`, `PhaseType` | Kept as vendored C declarations: they are part of the SuperLU interface, not local enum candidates. `PhaseType` also describes statistics indices. |
| `third_party/superlu/superlu_enum_consts.h`: `rule_t` | Kept in its existing disabled `#if 0` block; it describes bit flags in vendored code. |
| `third_party/superlu/supermatrix.h`: `Stype_t`, `Dtype_t`, `Mtype_t` | Kept as vendored C interface declarations. |

## Converted blocks

`area.cc`: `PrismFace` (`FACE_NONE`, `FACE_TRIA6`, `FACE_QUAD9`, `FACE_QUAD6`,
`FACE_QUAD8`) is declared next to `prism_face_shape()`; `prism_face_kind()`
returns it, and `area()` and `element_normal_side_weights()` keep a local
`PrismFace face`. `plasti_i.cc`: `Tskh_mode` (`tskh_std`, `tskh_genai`) is
declared above `struct Tskh_general_plasti`, whose constructor takes it.

Both converted enums keep the default `int` underlying type: no value is
stored in a database record or compared with an integer. Their ordinals are
pinned with `static_assert` right below each declaration, and the plain enums
that must not be renumbered are pinned in `tests/unit/small_enums_test.cc`
(`LAST_DUMMY`, `MDAT`, record and version values).

## Pending

- `LinearSolverKind` (`so_linear.h`) can become an `enum class` once
  `LinearSolver::kind()` and `linear_solver_create()` take the enum type
  instead of `long int`; that is an interface change, not an enum conversion,
  so it is left to a later step.
- The version enum in `tochnog.h` can get a name and an explicit underlying
type when the version values stop indexing the `[MDAT][MVERSION]` arrays.

The converted values are local labels, not serialized values. Their ordinal
order remains the same. No new library or hardcoded numerical parameter is
introduced; no further enum conversion is required by this unit. The factory
orchestrator runs the clean build, suite, buffer audit and frozen-output gates;
consult the team log for their actual results.
