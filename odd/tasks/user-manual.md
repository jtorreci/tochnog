# User manual in LaTeX with tcolorbox annotations (+ class B triage)

Objective: a typeset user manual of Tochnog GNU built from `ProjectDocs/manual-user`, with boxes for the new
commands, the divergences with the Professional and their criteria, and the Professional-suspect behaviour.
Branch `dev/user-manual`. Delivery: ask-on-risk, work-unit commits. Runner: `latexmk -lualatex` for the manual,
`scripts/build_safe.sh` for any code change of the class B triage.

## Specs

- S1 (L1) "quiero que trabajemos en el manual de usuario y de desarrollador. Tenemos tanto el manual de GNU como
  el de professional. Me gustaría adoptar una plantilla más elegante". Elegant LaTeX template.
- S2 (L1) "empleando tcolorboxes podemos introducir los comandos nuevos, las divergencias con Professional y con
  qué criterios las hemos resuelto y dónde hemos pensado o encontrado que Professional podía tener fallos y cómo
  los hemos abordado". Box kinds: new in GNU; divergence and its criterion (class A); Professional-suspect and
  what the GNU does (class D). Fed from `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
- S3 (L3, L4) Base: our `ProjectDocs/manual-user` pages ("quizá nuestro manual actual (498 páginas) es más
  completo que el GNU y nos cueste menos meter ahí los tcolorboxes"); the structure and general chapters of the
  GNU manual 3.0 (2014). Every keyword of the Professional manual (1147, `pro-keywords-2026-11-24.txt`) gets an
  entry: 420 have a page, 203 more are described in the GNU 3.0 text (GPL), the other 524 need new text.
  Assumption: the Professional manual is used to understand a record, its text is not copied (proprietary).
- S4 (L3) "mientras se redacta el manual, vamos actualizando las divergencias de tipo B": triage the 62 class B
  rows; each decision is the owner's, one question at a time; rows move class or close with tests.
- S5 (L1) Milestones only, no work now: "un manual de desarrollador más comprensible que el que hay ahora y un
  manual de ejemplos".

## Tasks

| ID | S# | route | status | commit |
|---|---|---|---|---|
| T1 | S1, S2 | inline | done (L5): KOMA scrbook, Libertinus/Inter/Source Code Pro, 4 box kinds | 3bca16a |
| T2 | S2, S3 | inline | first version done (L5); polishing open: formulas, 24 rows without page, 489 overfull | 3bca16a |
| T3 | S3 | inline | pending: general chapters from GNU 3.0 | - |
| T4 | S3 | tbd (batches) | pending: entries for the 727 keywords without a page | - |
| T5 | S4 | explorer + inline | in progress: map L6, round 1 done (5 rows), owner questions next | this commit |
| M2 | S5 | milestone | developer manual, more comprehensible | - |
| M3 | S5 | milestone | examples manual | - |

## Log

- L1 (2026-11-25) Owner: "ahora, quiero que trabajemos en el manual de usuario y de desarrollador. Tenemos tanto
  el manual de GNU como el de professional. Me gustaría adoptar una plantilla más elegante y partir del manual
  GNU. empleando tcolorboxes podemos introducir los comandos nuevos, las divergencias con Professional y con qué
  criterios las hemos resuelto y dónde hemos pensado o encontrado que Professional podía tener fallos y cómo los
  hemos abordado. Después, pero esto para anotarlo en milestones, hay que trabajar en un manual de desarrollador
  más comprensible que el que hay ahora y un manual de ejemplos. Todo esto si ya estamos en un estado de
  convergencia estable con Professional que nos permita empezar a pensar en la distribución"
- L2 (2026-11-25) Evidence: no LaTeX source of the GNU manual exists (3.0 2014 PDF, 163 pages; 2011 docx);
  pandoc not installed; lualatex, latexmk, tcolorbox installed. Convergence: 1145/1147 keywords, suite 1426 OK,
  229 divergences of which 62 class B (about 38 "open"/"not decided"): stable enough to write the manual, the B
  rows to be triaged before a release.
- L3 (2026-11-25) Owner: "me parece bien. Si te parece, mientras se redacta el manual, vamos actualizando las
  divergencias de tipo B"
- L4 (2026-11-25) Owner: "quizá nuestro manual actual (498 páginas) es más completo que el GNU y nos cueste menos
  meter ahí los tcolorboxes". Measured: 498 md files, about 163k words; 420 of 1147 keywords have their own page,
  1006 are mentioned; of the 727 without a page, the GNU 3.0 text describes 203.
- L5 (2026-11-25) T1/T2: `ProjectDocs/user-manual/` (`tochnog-manual.sty`, `tochnog-user-manual.tex`,
  `scripts/manual_gen.py`, stdlib only, no pandoc). lualatex build 692 pages, no missing glyphs. Generator report:
  1149 entries (Pro list), 421 with text, 728 pending, 848 "new in GNU 2026" (name absent from database.cc at
  a2407e0), 78 topic pages in an appendix, 229 divergence rows -> boxes, 24 rows without a page (to place),
  104 pages in Spanish flagged "translation pending". Design: badge for new records instead of a box (848 boxes
  would be noise); a page's "Differences" section is replaced by the typed boxes when DIVERGENCES rows map to it.
- L6 (2026-11-25) T5 class B triage map (read-only explorer, 62 rows). FIX: C26 C29 C50 C46d C38 C39-DEATH C40
  K09 SINE0 RELAX LINCALC C94 C93 NODE-NO-STIFFNESS-VELOCITY ELEMENT-INTPNT-DOF-TEMPERATURE BEAM-AXIAL-FREE C90
  C116 C124 C127 C128 C129. INVESTIGATE: C68b C68c C61 C89 C2 F3-CONDIF C41 C39-UPD2 K15 K18 K19 DMG-UPD C117
  C135-MAP1-RING C136-GEDA-NO-HEX27. TO-A: F3-ULDISP SOLVER-DEFAULT PPD K12 PROC-MAX DOF-ELEMENT-DOF-SET
  DOF-LIMIT-PRESCRIBED MESH-MAP-MID-NODES MESH-MAP-HEX20 REMOVE-INACTIVE-RECORDS. LIMITATION: C14 C22 C46c C58 K14
  INTPNT-H-LENGTH ELEMENT-DOF-DISPLACEMENT C84-REFUSE C120 PRISM12-INTERFACE. CLOSE-STALE: C39-TRUSS13 K21.
  TO-D: C72 SPH-TRUNC. TO-C: C27. Round 1 (bookkeeping, recorded owner decisions, verified): SOLVER-DEFAULT,
  MESH-MAP-MID-NODES, REMOVE-INACTIVE-RECORDS -> class A with SEGUIMIENTO discard rows; C39-TRUSS13 (663cbcb,
  td_check truss13; rest is C128) and K21 (rest is C72) removed, recorded in SEGUIMIENTO. PROC-MAX stays B
  (scheduled for F6). Counts A 58, B 57, C 46, D 66, total 227.
