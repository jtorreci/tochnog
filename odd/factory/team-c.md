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
