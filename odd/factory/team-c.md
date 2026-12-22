# Team C: M14, Python interface design (paper only)

Branch `port/team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec: `odd/tasks/cpp-port-factory.md`
T5 (S4); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M14. This unit writes no code: it reads the code and writes
a design. No gate run is needed; the builder checks that the documents are complete and consistent instead.

## Unit

1. Use cases, each with the API calls it needs: build a model from Python, run it, read results (nodal and
   integration-point data, `post_*` records), run a parameter sweep, drive Tochnog from a graphical front end.
2. Two embedding models, compared: (a) subprocess driver (Python writes the `.dat`, runs `tochnog`, parses the
   `.dbs` / `.flavia` / `.vtk` output); (b) in-process library (pybind11 or a C API). For (b), list the blockers in
   the current code with `file:line` evidence: global state in `tochnog.h`, `exit()` on errors, output through
   `printf` / `pri`, one run per process. Link them to the port steps P2, P3 and P6.
3. Recommendation and a staged plan: what can ship first with (a) on the frozen C line, and what (b) needs.
4. Prior art: how comparable FEM codes expose Python (for example FEniCS/DOLFINx, Code_Aster, Elmer, CalculiX
   wrappers, OpenSeesPy), with links, and what to copy or avoid.
5. Output: `ProjectDocs/manual-developer/python_interface_design.md` (plus README index).

## Allowed edit surfaces

ProjectDocs/manual-developer/python_interface_design.md
ProjectDocs/manual-developer/README.md
odd/factory/team-c.md

## Acceptance criteria

- C1: every use case lists its API calls.
- C2: both models compared on effort, risk, performance and maintenance, with evidence for every blocker.
- C3: a recommendation with a staged plan tied to the port steps.
- C4: prior art with links.

## Log

- coder 2026-12-22 12:21 commit 58a45848: Wrote and indexed the paper-only Python interface design. Compared subprocess and library models, documented five API use cases, source-backed P2/P3/P6 blockers, staged delivery and linked prior art. Structural checks passed for C1-C4, index and whitespace. No gate run: this unit explicitly exempts the paper-only design. Tester: independently check the source line references, integration-point/result availability and the proposed API coverage; builder: check document completeness and consistency.
  STATUS: done

- tester 2026-12-22 12:24 commit 58a45848 (coder commit under review; this verdict is committed on top of it):
  Independent review of `git diff d5bf055a..HEAD`: three files, all inside the allowed surfaces (design page,
  developer README index, team log), no source touched, so no behaviour change and no encoding risk (`file` reports
  UTF-8 for both ProjectDocs files; no `.cc`/`.h` in the diff, no trailing whitespace). Source line references
  re-derived from the tree: 16 of 18 exact, including `tochnog.h:2133`, `tochnog.h:2259-2265`, `tochnog.h:2895-2904`,
  `database.cc:31-32`, `database.cc:10902-10906`, `database.cc:10940-10950`, `database.cc:11480-11487`,
  `database.cc:11483-11484`, `print_hi.cc:59`, `print_vt.cc:150`, `print_vt.cc:513-517`, `miscel.cc:1189-1192`,
  `miscel.cc:1257-1263`, `tn.cc:36-53`, `tn.cc:70-84`, `tn.cc:96-113`. Result availability verified: `NODE_DOF` and
  `NODE_DOF_CALCUL` are NODE-class records (`tochnog.h:1322-1323`, `database.cc:7406-7412`), `ELEMENT_INTPNT_DOF` is
  written per element (`miscel.cc:1192`), skipped where absent (`miscel.cc:1257-1258`) and absent from the VTK nodal
  output (`print_vt.cc` never reads it), `POST_CALCUL` and `POST_NODE` exist (`tochnog.h:1396,1453`); the page claims
  no more than that. The output blocker evidence is the right shape: the solver has no plain `printf` call sites
  (2 in the whole tree, `slu_util.h` and `scripts/keyword_probe.cc`), output goes through `pri`, `fprintf`, `snprintf`
  and `cout`. Prior art links checked live: 6 of 6 return HTTP 200. No tests added and no gate run: paper-only unit
  with no behaviour to pin, the allowed surfaces exclude `validation-suite/` and `tests/unit/`, and the team file
  exempts the gate. Verdict: C1 PASS (five use cases, each naming its calls); C2 FAIL, evidence: `miscel.cc:1750` is a
  blank line, the `cout << flush` statements are at `miscel.cc:1748` (`exit_gid_error_print`) and `miscel.cc:1795`
  (`exit_tn_on_error`), so the P6 blocker cites a line that does not flush; advisory in the same bullet,
  `miscel.cc:1759-1800` overshoots `exit_tn_on_error`, which ends at `miscel.cc:1798`. C3 PASS (recommendation plus
  four stages tied to P2/P3/P6, with P5/P6 marked as non-substitutes). C4 PASS (DOLFINx, OpenSeesPy, pygccx, links
  live). Round 2 fix: correct the `cout` citation to `miscel.cc:1748` and `miscel.cc:1795`. Report: none (no gate).
  STATUS: fail: C2

- coder 2026-12-22 12:25 commit de692826 (reviewed base; correction committed with this entry): Corrected the P6 `cout` citations to `miscel.cc:1748,1795` and narrowed the P2 error-handler range to `miscel.cc:1759-1798`. Verified each line against the source, UTF-8 documentation encoding, and `git diff --check`; no gate run because this is the explicitly exempt paper-only unit. Tester: recheck C2 citations and issue a new verdict; builder: check completeness and consistency.
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): quick gate PASS on `16ec5a7b` (report
  `~/dev/tochnog-factory/reports/team-c-tester.txt`; launched by the round 2 tester, whose run then failed on the
  MiniMax quota). The tester role moves to DeepSeek flash for round 3; re-check C2 on `16ec5a7b`.
  STATUS: handed to tester

- tester 2026-12-22 12:38 commit 16ec5a7b (design-doc commit under review; this verdict is committed on top of it):
  Round 3 independent review, no gate run by me (protocol override: the orchestrator runs gates outside the agents).
  Latest gate report named in the Log: `~/dev/tochnog-factory/reports/team-c-tester.txt`, mode quick, commit
  `16ec5a7b2f6ee13a3bd8be5e1ac9459ec4f3dbcc`, branch port/team-c, build rc=0, audit rc=0, GATE PASS (quick omits the
  suite/unit run; the unit changes no code, so the quick gate covers it). HEAD `1a720027` differs from the reported
  commit only by the orchestrator's log entry in `odd/factory/team-c.md`, so the report covers the reviewed design
  doc. Diff scope `d5bf055a..HEAD`: only the three allowed surfaces (`python_interface_design.md`, developer
  `README.md`, `odd/factory/team-c.md`), 0 `*.cc`/`*.h` changed, both ProjectDocs files UTF-8 (`file`), `git diff
  --check` clean (rc=0), worktree clean before this entry. C2 re-check: all 17 source citations re-derived line by
  line against the tree. Round-1 blockers resolved: `miscel.cc:1748` and `miscel.cc:1795` are both `cout << flush;`,
  and `exit_tn_on_error` spans exactly `miscel.cc:1759-1798` (header 1759, `exit(TN_EXIT_STATUS)` 1796, closing brace
  1798). Remaining citations exact: `tochnog.h:2133` (`extern long int echo, ndim, ...`), `tochnog.h:2259-2265`
  (post state block), `tochnog.h:2895-2904` (all ten `pri` overloads), `database.cc:31-32` (dense pointers),
  `database.cc:10940-10950` (int/dbl PUT and GET accesses), `database.cc:11480-11487` (`db_error`: header, `pri`,
  `exit`), `database.cc:10902-10906` (direct `exit` at 10906), `print_hi.cc:59` (`fprintf`),
  `print_vt.cc:150` (`NODE_DOF` VTK read), `print_vt.cc:513-517` (`POST_CALCUL` block that gates the post fields,
  including the `NODE_DOF_CALCUL` reads at 586 and 619), `miscel.cc:1189-1192` (`db_put(ELEMENT_INTPNT_DOF, ...)` at
  1192), `miscel.cc:1257-1263` (skip where absent plus structural-element comment), `tn.cc:36-53` (`main`,
  `initialize()` 49, `on_exit` 53), `tn.cc:70-84` (`.dat` naming, `tn.dvd` truncation 80-81, `input()` 84),
  `tn.cc:96-113` (`top()` 96, PETSc/MPI finalize 98-106, `exit_tn` 113). Advisories (non-blocking):
  `database.cc:11483-11484` contains the `pri` at 11483 and the `if` at 11484 (second `pri` at 11485), which still
  evidences `pri` diagnostics; `ELEMENT_INTPNT_DOF` is absent from `print_vt.cc` and `NODE_DOF_CALCUL` is read in
  `print_vt.cc`, `print_dx.cc`, `print_dl.cc` and `print_fr.cc`, consistent with the result-availability text. Prior
  art links rechecked live: 6 of 6 HTTP 200 (both DOLFINx pages, three OpenSeesPy pages, pygccx). No tests added:
  paper-only unit whose allowed surfaces exclude `validation-suite/` and `tests/unit/`. Verdict: C1 PASS, C2 PASS
  (blockers P2/P3/P6 each evidenced, both models compared on effort, risk, performance and maintenance), C3 PASS,
  C4 PASS. Report: `~/dev/tochnog-factory/reports/team-c-tester.txt`.
  STATUS: done
