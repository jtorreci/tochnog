# Wave 10, team C: Book part I: material deformation and flow

Branch `port/w10-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md` with the overrides below.
Spec: `odd/tasks/docs-audit-gnu-style.md` S1 and D10 (the user manual as a book, Part I).

## Documentation overrides (wave 10)

This wave writes documentation only. These overrides replace the code rules of `odd/factory/RULES.md`; every
other rule there applies (surfaces, git, scratch, log protocol, STATUS line).

- Never change a `.cc`, `.h`, makefile, test input or `scripts/build_safe.sh`. The docs gate fails on any of them.
- Follow `ProjectDocs/style/documentation-style.md` for every page. Book chapters have a free structure: check
  them with `python3 scripts/docs/check_pages.py --strict --architecture <page.md>`.
- Every claim about the program must be checked against the source in this worktree (grep, or the codegraph
  index): each equation, option and default value names the function that implements it. Name files and
  functions, never line numbers. Where the code and a manual disagree, the code wins; record the difference.
- Sources for structure and content:
  - the GNU manual, `external-downloads/professional/Tochnog-Manual-3.0-2014.pdf` (Dennis Roddeman, GNU GPL, as
    the program). Its text may be adapted when it is still true for this program; cite it in a `## Sources`
    section at the end of the chapter.
  - the Professional manual, `external-downloads/professional/UserManual-professional-2024.pdf` (text version
    `UserManual-professional.txt`). It is proprietary: use it only for structure and topics. Never copy or
    closely paraphrase its sentences. Where it describes a feature this program lacks, say so and link
    `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
  - extract text with `pdftotext -layout -f <first> -l <last> <pdf> -` into your scratch directory only.
- A reference Tochnog binary built from `port/integration` is at `~/dev/tochnog-factory/bin/tochnog`. Run every
  example with `python3 scripts/docs/run_examples.py <page.md>` (memory limit and 120 s timeout). Never build
  Tochnog. An input that cannot run within the limit is shown shortened (fewer timesteps or a coarser mesh) and
  marked as such, with the path of the full input.
- Link keywords to their reference page (`../<keyword>.md`); do not repeat the reference page, explain how the
  keywords work together.
- Figures go to `ProjectDocs/manual-user/book/fig/` with the prefix of your unit: `<name>.svg` plus `<name>.pdf`,
  with their source (`.py` with matplotlib, or TikZ `.tex`) committed next to them. A result plot is made from
  the output of a run of the example it illustrates.
- Write in English, in the plain technical register of the GNU manuals: short sentences, defined terms, no
  marketing language and no development history.

## Unit

Write the material deformation chapter in `ProjectDocs/manual-user/book/`, split into section pages so that
no page grows past about 600 lines:
1. `theory_material.md`: the chapter page. The balance of momentum, the memory types (total and updated
   Lagrange, small strain), the stress and strain measures, the order in which the material routine combines the
   models (`materi()` in `materi.cc`), and a map of the section pages.
2. `theory_material_elasticity.md`: isotropic, transverse isotropic and nonlinear elasticity laws.
3. `theory_material_plasticity.md`: the plasticity models (yield functions, flow rules, hardening), grouped by
   family; for each, the records and the function that implements it.
4. `theory_material_other.md`: viscosity and viscoplasticity, damage, creep, thermal expansion, hypoplasticity
   and the other models this program implements.
Each section: the equations in the notation of the code (`$...$` and `$$...$$`), the records linked to
`../<keyword>.md`, and one small example that runs. List the models the Professional manual describes and this
program lacks, with a link to `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`. Model the topics on 3.2 of the GNU
manual and 2.2 of the Professional manual; verify every model against its routine.

## Shared pattern (wave 10)

The user manual becomes a book: Part I is a narrative read in order, Part II is the keyword reference (the
existing pages). `ProjectDocs/manual-user/book/README.md` (team A) orders Part I. Team A writes the basic
information and input file chapters and builds the book in Texinfo; team B the field equations (heat,
groundwater flow, wave equation, contact); team C the material deformation chapter; team D the worked
examples. Each team only writes its own files. Do not touch keyword reference pages: report a wrong reference
page in your Log for the orchestrator.

## Allowed edit surfaces

ProjectDocs/manual-user/book/theory_material.md
ProjectDocs/manual-user/book/theory_material_*.md
ProjectDocs/manual-user/book/fig/theory_material_*
odd/factory/w10-team-c.md

## Gate commands

    python3 scripts/docs/check_pages.py --strict --architecture ProjectDocs/manual-user/book/theory_material.md ProjectDocs/manual-user/book/theory_material_elasticity.md ProjectDocs/manual-user/book/theory_material_plasticity.md ProjectDocs/manual-user/book/theory_material_other.md
    python3 scripts/docs/run_examples.py ProjectDocs/manual-user/book/theory_material.md ProjectDocs/manual-user/book/theory_material_elasticity.md ProjectDocs/manual-user/book/theory_material_plasticity.md ProjectDocs/manual-user/book/theory_material_other.md

## Acceptance criteria

- WC1: the chapter page and the three section pages exist, with the topics listed.
- WC2: every model names its routine and matches it; every example runs.
- WC3: the models of the Professional manual that this program lacks are listed with a divergence link.
- WC4: no Professional manual sentence is copied; GNU manual sources are cited.
- WC5: no file outside the allowed surfaces changes, and the docs gate passes.

## Log
- 2026-12-24 08:05 (orchestrator): coder r1 on agy/gemini-4-carbon-high ended with exit 3 after 5 min and no changes: "Individual quota reached ... Resets in 3h59m44s." Coder reassigned to kimi-coding/k3.1-pro; relaunched as coder round 2.
- coder 2026-12-24 08:39 commit 97853a7b: Round 2 completed the four-page material deformation chapter in content commits 311f89a5 (chapter and elasticity), 2fe925e3 (plasticity), and 97853a7b (other models), 1370 lines total. Every page has one complete self-checking example and a Sources section. The source review corrected the delegated draft's total-linear stress rule and hardening-soil qf sign and removed a nonexistent classic Mohr-Coulomb keyword. Professional limitations listed are the source-confirmed nonlinear Maxwell stub, simultaneous multi-surface viscoplastic return, umat PARDISO control, and incremental-driver machinery, with divergence links where tracked.
  Checks run: `python3 scripts/docs/check_pages.py --strict --architecture` on all four pages: `pages: 4 checked, 0 errors`; `python3 scripts/docs/run_examples.py` on all four pages: `examples: 4 run, 0 failed` (one rc=0 block per page); `git diff --check 550d311c..HEAD` passed and the content diff named only the four allowed book pages. No factory gate was run and no gate report is available yet.
  Tester focus: independently compare the equations and record order with `materi.cc`, `stress.cc`, `elasti.cc`, `plasti.cc`, `hyperela.cc`, `damage.cc`, `viscoela.cc`, `viscosit.cc`, and `hypoplas.cc`, especially the plasticity family equations and the literal double vertical addition in `strain_settlement_creep()`. The GNU 3.0 PDF was recovered from its public SourceForge archive into the team scratch and section 3.2 was used; the configured Professional PDFs were absent from this worktree, so WC3 needs tester judgment against the available tracked divergences. A delegated worker also reported probe files under `/tmp/w10c`, outside the prescribed scratch; no repository files were affected.
  Reference issues for the orchestrator (not edited, outside the unit): `group_materi_plasti_cap1.md` documents `phi c` but `plasti_rule()` and `set_stress()` consume `c phi`; `strain_settlement_parameters.md` describes one vertical creep addition but the current routine adds it twice; `group_materi_hyper_besseling.md` spells the reduced-polynomial record with an underscore although `hyper_law()` consumes `group_materi_hyper_reducedpolynomial`. Missing keyword pages were left as code-font records rather than broken links, notably `group_materi_elasti_young`, `group_materi_elasti_compressibility`, the transverse-isotropy and polynomial elasticity records, and the core von Mises, Cam-Clay, cap, Gurson, HLC, Matsuoka-Nakai, legacy Mohr-Coulomb, di Prisco, direct tension/compression, TSKH, and AITSKH pages.
  STATUS: done
- 2026-12-25 17:30 (orchestrator): coder r2 (Kimi) reviewed (3 content commits, 5 files, 1376 lines). Docs gate w10-team-c-q1: GATE PASS. Report /home/jtorreci/dev/tochnog-factory/reports/w10-team-c-q1.txt. The Professional manual text is not in team worktrees; for WC criteria on Professional wording, the orchestrator ran an 8-word shingle comparison of the chapter prose (code spans and blocks removed) against external-downloads/professional/UserManual-professional.txt in the main checkout: 0 shared prose runs in the theory_material*.md pages. Tester round 1 launched.
