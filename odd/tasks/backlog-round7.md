# backlog-round7 — the 24 active BACKLOG items (after round 6)

Objective: resolve or close every active item, Professional 02-08-2026 as oracle. Branch `fix/backlog-round7` (stacked on `fix/backlog-round6`). Delivery: ask-on-risk; one commit per item. Runner: `scripts/build_safe.sh --clean` + `scripts/audit_db_buffers.py`.

## Specs

- S1: "vamos con ello. Habría que investigar bounda_time_until_value; en principio el objeto parece claro: aplicar una condición de contorno hasta un valor del tiempo, ¿no?. Supongo que recibe el índice de la condición de contorno y el tiempo y valor hasta el que hay que aplicarla, pero habría que probar con el Pro." — measure `bounda_time_until_value` on the Professional and follow it.
- S2: "Si te parece, hacemos esto, y vamos con los 24 items activos" — work the 24 active items (B4, B6, B8, C91, C95, C97, C115, C119, C121, C125, C130, C131, C133, C139, C143, C150, C159, C160, C161, C162, C164, C168, C169, C170): Professional probe, RED test, fix, docs, green suite, own commit; or close with evidence (class D / decision).

## Tasks

| ID | S | Item | Route | Status | Commit |
|---|---|---|---|---|---|
| T0 | S1 | bounda_time_until_value / _minimum | inline | done (until_value unknown to the Pro; _minimum raw-value rule) | 95c91a8 |
| T1 | S2 | C91 + C150 keyword enums in double records | inline | done | 88a64f2 |
| T2 | S2 | C95 mrange vs value-range expansion | inline | done (also plain bounda_dof node lists) | 8bb7ec0 |
| T3 | S2 | C131 quad6 gaps | inline | part: element_normal done (class D C131-QUAD6-NORMAL); tendons, mesh cut, geometry_moving, mpc polish, post_force_edge open | f6b7ee3 |
| T4 | S2 | C159 geometry_moving1 on 4 threads | inline | closed: stale target since C145 cc9a1c1, no thread dependence | 89a15de |
| T5 | S2 | C139 post_calcul item names as input | inline | done (C174 filed for the print_node file) | 5e11077 |
| T6 | S2 | C161 geometry_set with bounda_time | inline | closed, not reproducible (regression test) | d9161dd |
| T7 | S2 | C170 -trussbeam truss_distribute_mpc | inline | done (class D row: Pro Pardiso fails) | 4ecbd8c |
| T8 | S2 | C125 prism6 force_element_edge | inline | closed: fixed by bd1dbb0 (C46c), Pro extrude2 as regression | cba16b3 |
| T9 | S2 | C133 prism18 / prism12 side tables | inline | pending | |
| T10 | S2 | C162 post_global *_summed | inline | part: 7 summed items (class D C162-GROUP-SUMMED); bounda_force / materi_inertia open | e78a74c |
| T11 | S2 | C164 nonlocal_name gate / buffer | inline | part: nonlocal_name gate (class C NONLOCAL-NAME-OPTIONAL); NONLOCAL_ITEM_SIZE open | 981614e |
| T12 | S2 | C168 control_print_gmsh gaps | inline | part: interfaces as side 1, prism6/quad6 node_boundary; views open (class B C168-GMSH-VIEWS) | ceb1cb5 |
| T13 | S2 | C115 bounda wall detection | inline | pending | |
| T14 | S2 | C130 bicg breakdown on partly deleted elements | inline | pending | |
| T15 | S2 | C97 tutorial_4 | inline | pending | |
| T16 | S2 | C119, C121, C143, C160, C169 (unknown effort) | inline | pending | |
| T17 | S2 | B4, B6, B8 (large) | inline | pending | |
| T18 | S2 | C175 post_node range (found in T0) | inline | done | caddd15 |
| T19 | S2 | C174 control_print_node file per print (found in T5) | inline | done | e2194bf |

## Log

- L1 (2026-12-08, user): "vamos con ello. Habría que investigar bounda_time_until_value; en principio el objeto parece claro: aplicar una condición de contorno hasta un valor del tiempo, ¿no?. Supongo que recibe el índice de la condición de contorno y el tiempo y valor hasta el que hay que aplicarla, pero habría que probar con el Pro. Si te parece, hacemos esto, y vamos con los 24 items activos"
- L2: T0 measured: the Professional 02-08-2026 does not know bounda_time_until_value (also stops on its own validation_14_mesh); bounda_time_until_value_maximum is in its binary but always errors. The user's time-window hypothesis does not apply: the until family monitors a data item, not the time. While probing, bounda_time_until_value_minimum on the Professional compares raw values (W = wanted*first, S = start*first); GNU fixed to match (95c91a8, suite 1760/0). Seen: GNU post_node length 4 rejects `-ra -from 2 -to 2 -ra` (Professional accepts) -> new item.
- L3: order small -> medium -> unknown -> large. Route inline unless a Writer trigger fires.
- L4 (2026-12-09): T1-T2, T5-T7, T18 done, each with a green suite (1761 -> 1770 OK / 0 FALLO). T4 (C159): the thread sweep 1/2/4/8/16 of geometry_moving1 gives the same sigyy -0.353964753914 for every thread count with the current, solv_base and f6prepool binaries, so it is no thread defect: the target -0.348913 is stale. Bisecting on omen: cc9a1c1 (C145 slow deletion) and its parent running.
- L5 (2026-12-09): T19 (C174), T3 part, T8, T10 part, T4, T11 part done; suite 1776 OK / 0 FALLO.
- L6 (2026-12-09): T12 part done, suite 1778 OK / 0 FALLO. Pending: T9 C133, T13 C115, T14 C130, T15 C97, T16 (C119, C121, C143, C160, C169), T17 B4/B6/B8, residuals of T3/T10/T11/T12.
