Objective: close the remaining small BACKLOG items one by one (Professional = oracle).
Branch: fix/backlog-round6 (stacked on fix/b1-contact-geometry-fixed-mesh). Delivery: ask-on-risk. Runner: scripts/build_safe.sh --clean (suite) + scripts/audit_db_buffers.py.

## Specs

- S1: "¿vamos a por los backlogs que persisten?" — work the open BACKLOG items, small/measurable first; each item: Professional probe when possible, RED test, fix, docs (user/dev manual, READMEs, SEGUIMIENTO, DIVERGENCES, BACKLOG), suite green, own commit.
- S2: items that need an owner decision (diverge from the Professional, large effort) are not implemented; they are reported as one question.

## Tasks

| ID | Item | Route | Status | Commit |
|---|---|---|---|---|
| T1 | C173 element-target prediction on a fixed mesh | inline | done (= Pro) | a5d6f80 |
| T2 | C172 geometry_line contact (Professional no contact) | inline | closed class D (GNU = manual 6.106) | 01af1bb |
| T3 | C166 di Prisco zero history: input error instead of assert | inline | done (= Pro message) | ded6db0 |
| T4 | C167 control_print_database other values: input error | inline | done (= Pro) | 826f465 |
| T5 | C171 hardsoil + stress_pressure history share a dof | inline | done (= Pro; residual class B) | 897ac64 |
| T6 | C137 sort() duplicate eigenvector | inline | done (= Pro, orthogonal set) | 1b2b5e0 |
| T7 | C138 MCALCUL 20 | inline | done (95; > 95 stays class C) | 6ea6289 |
| T8 | C106 control_reset_value_dof shared buffer | inline | done (= Pro) | 37bdc57 |
| T9 | C155 axisymmetric edge load at the axis node | inline | done (= Pro) | 82f7816 |
| T10 | C163 parsed-only records | inline | done (node_convection_apply / node_mesh = Pro; until_value warning) | see L5 |
| T11 | C165 / C158 parallel latent defects | inline | done (RED hang -> GREEN) | 7d5cdc4 |

## Log

- L1 (2026-12-08, user): "Vale, ¿vamos a por los backlogs que persisten?"
- L2: order chosen by cost; medium/large/unknown items (B4, B6, B8, C97, C115, C119, C121, C125, C130, C131, C133, C143, C160, C162, C164, C168, C169, C170, C91/C150, C95, C139, C159, C161) after the small ones.
- L3: T1-T5 done; suite 1748 OK / 0 FALLO, audit 0 (tree of 897ac64). Shared BACKLOG/DIVERGENCES/SEGUIMIENTO status in 01af1bb. Independent verifier planned at the end of the round (contact + hardsoil dof change, Risk item 3).
- L4: T6-T9, T11 done; suite 1753 OK / 0 FALLO, audit 0 (tree of 7d5cdc4). A NAS glitch at 22:01 created ~414 files with mode 000 (generated outputs + two new docs); chmod 664 and rerun green. The C165 error exit writes no post_point_dof (noted in the multithread dev manual). The Professional also rejects control_reset_dof at the control_timestep index (already DIVERGENCES RESET-TS). Next: T10 C163, then the independent verifier (contact, hardsoil dof, C165 concurrency: Risk items 3 and 4).
- L5: T10 C163 done; suite 1757 OK / 0 FALLO, audit 0; the four tests are RED on the old binary. On a one-step run the Professional applies no material convection (it seems to use the previous-step velocity); noted in the node_mesh dev manual, not opened as a separate item yet. Independent verifier running (C173, C171, C155, C165).
- L6: independent verifier (baseline d8cb17d): C173, C171, C165 PASS with advisories; C155 BLOCKER: the Professional lumps axisymmetric tria3 edge loads at the node radius (force_edge, convection, heat flux equal the old GNU to 13 digits). Fixed: triangles keep the node radius (test axisym_edge_load_tria3_1); suite 1758 OK / 0 FALLO. Advisories done: stress.cc comment, B13 axisym3/axisym4 rows (restored by C173), C165 error-path race noted in the multithread dev manual.
