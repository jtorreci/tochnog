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
| T1 | S1, S2 | inline | pending: template, box styles, build | - |
| T2 | S2, S3 | inline | pending: md -> LaTeX generator, ordering, boxes from DIVERGENCES | - |
| T3 | S3 | inline | pending: general chapters from GNU 3.0 | - |
| T4 | S3 | tbd (batches) | pending: entries for the 727 keywords without a page | - |
| T5 | S4 | explorer + inline | pending: class B triage map, then owner decisions | - |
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
