# Documentation audit (2026-12-23)

Scope: the user manual (`ProjectDocs/manual-user/`, 532 pages), the developer manual
(`ProjectDocs/manual-developer/`, 546 pages) and the verification documents (`SEGUIMIENTO-CONVERGENCIA.md`,
`DIVERGENCES-PROFESSIONAL.md`, the `VALIDACION*`/`VALIDATION*`/`CORPUS-*` reports, `QUALITY-CI.md`, `report/`,
`validation-suite/`). The method combined a script over every page with a hand review of 54 user pages, 46
developer pages (22 of them checked against the source) and all the verification documents. The feature document
is `odd/tasks/docs-audit-gnu-style.md`.

## 1. Verdict

| Set | Complete | Current | Readable |
|---|---|---|---|
| User manual | No: only 160 of 532 pages have syntax, example and Professional differences; 83 have none | Mostly; some syntax is wrong | Mixed: about half of the sample carries development-log text |
| Developer manual | No: about 60 % of the sample lacks a mandatory part | No: about 55 % of the sampled feature pages name code the C++ port changed | Poor: indexed by sprint, no architecture overview |
| Verification | As a record, yes; as guidance, no | The tracked files are current; the dated reports are not labelled as superseded | Poor: no entry document, the 3292-line log is the main source |

The record is thorough. Every feature has a page and a verification line, and every known difference with
Professional is classified. What is missing is the reader's view: entry points, a uniform structure, and the
removal of history and stale code references from the reference text.

## 2. Findings

### 2.1 Common to both manuals

- The two README indexes cover every page, but they are ordered by development history (Phase, Sprint, `F4 T6f`,
  dated batches), not by topic. Some entries are paragraph-length changelogs; `group_materi_elasti_lade` is
  listed three times.
- Spanish is left in 105 user pages and 120 developer pages (`## Uso`, `## Parámetros`, `Implementación`,
  `Pendiente`, Spanish table headers). In 39 developer pages the prose itself is Spanish
  (`post_calcul_materi_stress_force.md`, `warnings_cleanup.md`).
- Section names are not uniform: the user manual has Usage, Syntax, Input syntax and Uso; the developer
  manual has Files and functions, Where, Implementation and Implementación. There are 716 distinct headings in
  the developer manual.
- Development-log content sits in the reference text: task IDs (`C194`, `F5 T5`), dates, commit hashes, lot and
  sprint names, private paths (`/tmp/opencode/...`, `scratchpad/`). The user manual has 165 pages with `Cnnn`
  IDs and 226 with dates; the developer manual has 262 pages with task, wave or sprint IDs.
- About 60 pages are one-line alias redirects ("See [x](x.md)"), and some pages have no `##` section at all
  (37 user, 64 developer).

### 2.2 User manual

- Examples: fewer than 1 in 10 is a complete input file (38 of 532 contain `end_initia`), and 307 pages point to
  internal test names instead. At least 17 pages (`check_*`, `input_*`, `force_point`, `post_point_move`) share
  a template that uses keywords that do not exist (`control_geometry`, `control_time`, `materi_elasti_young`;
  for example `input_gmsh.md:48-63`).
- Wrong syntax in core pages: `element_3d.md:52-59` numbers the hex8 nodes counter-clockwise, but Tochnog uses
  tensor order (`validation-suite/test-2014/iface_3d.dat:39-46`). `bounda_dof.md:26,30` offers `-range 1:100`
  and `-node_set`, which do not exist (ranges are `-ra ... -ra`).
- About 15 % of the sample are bug-fix reports filed as feature pages (`node_dof_family.md`,
  `refine_locally_bar2.md`, `solver_bicg_band_width.md`, `bicg_zero_diagonal.md`).
- Partial features have no uniform Status marker; `support_edge_normal.md:56` lists as pending what later
  sections call implemented.
- 13 broken links in 11 pages, most to a missing `materi_strain_plasti.md`.
- The manual has no introduction, no explanation of the input file layout (initialization part, `end_initia`,
  data part, `end_data`), no conventions page (records and indexes, `-ra` ranges, `-yes`/`-no`), no tutorial
  model, no glossary, and no statement of how it relates to the original Tochnog manual.

### 2.3 Developer manual

- Stale code references after the C++ port:
  - 256 pages mention `tochnog-mod.h`, which was deleted;
  - about 17 pages place globals in `initia.cc` that now live in `tn::InitState` or `InputState`;
  - 20 pages show record registration as `strcpy(name[...])` in `database.cc` (now `db_records.cc`);
  - 13 pages name `exit()`, `execv` or static counters that the port removed (`control_mesh_rotate.md:13-26`).
- 65 pages give `file:line` references that have drifted (`check_nan.md:5` says `check.cc:1099`, now `:1511`).
- Some pages describe as pending what has been fixed: `check_solver.md:41-44`, and `zip.md:34` (says
  `control_zip` is not implemented).
- Architecture pages contradict each other: `p3_database_plan.md:3` ("paper only") and
  `database_storage.md:64` against `run_context.md`, `solver_state.md` and `print_state.md`.
- Missing as a whole:
  - a start-here architecture page;
  - the database and record model (`db()`, indexes, versions, dof layout);
  - the control flow from `run_main` to `exit_tn`;
  - threading rules for `parallel_*` code;
  - one build-and-test guide;
  - an end-to-end "how to add a feature" walk-through;
  - a page template.

### 2.4 Verification documents

- There is no entry document that says how the code is verified, what each layer proves (CI smoke test,
  `build_safe.sh` suite, unit tests, buffer audit, 2181-input output baseline, factory gate, Professional
  probes, analytic and Fortran reference drivers), how to run it, and what can be rerun without private
  material (the Professional binary, the sfnet corpus, the oracle).
- `validation-suite/` has no README. Pass and fail are defined only inside `scripts/build_safe.sh` (6734 lines,
  Spanish comments and output such as `FALLO`), through the `EXPECTED_ERROR` / `EXPECTED_FILE` /
  `NOT_EXPECTED` markers.
- Contradictions:
  - `.github/workflows/ci.yml` says the suite is not in git, but 1684 inputs are tracked;
  - suite counts from August–October (16/16, 169/192, 160/197, 199/199) stand unlabelled beside the current
    226/226 and 1996 checks;
  - the per-family headings of `SEGUIMIENTO-CONVERGENCIA.md` (`control_mesh (37/91)` at `:1098`) contradict
    its "0 missing" headline;
  - `DIVERGENCES-PROFESSIONAL.md:30,323` points to a section "Descarte de features" whose heading is
    "Discarded features";
  - the unit-test count is 22 programs in the final report and "21 unit suites" in `convergence-report.tex`.
- Two Professional baselines (25-10-2023 and 02-08-2026) are cited without saying which is authoritative.
- Superseded and unlabelled: `VALIDACION-2026-08-02.md`, `CORPUS-BASELINE.md`, `CORPUS-PARSE-INIT-EXAMP2.md`,
  `CORPUS-STALE-ALIGNMENT.md`, `CORPUS-RECONSTRUCTION.md`, `CORPUS-STALE-TARGETS.md`,
  `VALIDATION-PROFESSIONAL-2-8.md`, `CONVERGENCE-CYCLE-REPORT.md`; `VALIDACION-PROFESIONAL.md` and
  `CORPUS-SOLVER-TIMEOUT.md` need a check. LaTeX build files (`report/*.aux`, `.log`, `.out`, `.toc`) sit beside
  the report.

## 3. Proposed fix plan

1. **Structure and entry points** (written by hand, small):
   - fixed page templates for user and developer pages, including a Status line;
   - topic-ordered README indexes;
   - user entry pages: introduction, input file anatomy, conventions, glossary, one complete tutorial model;
   - developer entry pages: architecture overview, control flow, database model, threading rules, build and
     test, adding a feature;
   - `ProjectDocs/VERIFICATION.md` and `validation-suite/README.md`;
   - a "current status" block at the top of `SEGUIMIENTO-CONVERGENCIA.md`.
2. **Mechanical clean-up** (by script, reviewable diff):
   - map Spanish and variant headings to the template names;
   - remove the `tochnog-mod.h` references;
   - fix broken links;
   - replace `file:line` references by `file` + function;
   - move the superseded documents to `ProjectDocs/archive/` with a "superseded by" header;
   - delete the LaTeX build files.
3. **Page content** (large, per page; a factory wave fits it):
   - rewrite stale code references against the source;
   - move history out of the reference text into a closing History section or the trackers;
   - turn the bug-fix pages into feature pages or developer notes;
   - make every example a complete input. Each example then becomes a documentation test: it is extracted
     and run through `tochnog`, so a wrong example fails the gate.
4. **GNU-style output**:
   - extend `manual_gen.py`, or add a sibling generator, to write Texinfo from the same `.md` sources;
   - build the HTML in the gnu.org manual style, the classic `texinfo.tex` PDF and Info with `texi2any` /
     `texi2pdf` (both installed);
   - produce three manuals: User, Developer, Verification.
   - This step depends on step 1, because a uniform page structure is what maps cleanly to Texinfo nodes.

Order: 1 and 2 first, then 4 on the cleaned structure, with 3 running page by page alongside. M17 (public
repository) can follow 1, 2 and 4; step 3 can continue after publication.
