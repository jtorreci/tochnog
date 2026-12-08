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
| T6 | C137 sort() duplicate eigenvector | inline | pending | |
| T7 | C138 MCALCUL 20 | inline | pending | |
| T8 | C106 control_reset_value_dof shared buffer | inline | pending | |
| T9 | C155 axisymmetric edge load at the axis node | inline | pending | |
| T10 | C163 parsed-only records | inline | pending | |
| T11 | C165 / C158 parallel latent defects | inline | pending | |

## Log

- L1 (2026-12-08, user): "Vale, ¿vamos a por los backlogs que persisten?"
- L2: order chosen by cost; medium/large/unknown items (B4, B6, B8, C97, C115, C119, C121, C125, C130, C131, C133, C143, C160, C162, C164, C168, C169, C170, C91/C150, C95, C139, C159, C161) after the small ones.
- L3: T1-T5 done; suite 1748 OK / 0 FALLO, audit 0 (tree of 897ac64). Shared BACKLOG/DIVERGENCES/SEGUIMIENTO status in 01af1bb. Independent verifier planned at the end of the round (contact + hardsoil dof change, Risk item 3).
