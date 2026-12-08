# backlog-round7 — the 24 active BACKLOG items (after round 6)

Objective: resolve or close every active item, Professional 02-08-2026 as oracle. Branch `fix/backlog-round7` (stacked on `fix/backlog-round6`). Delivery: ask-on-risk; one commit per item. Runner: `scripts/build_safe.sh --clean` + `scripts/audit_db_buffers.py`.

## Specs

- S1: "vamos con ello. Habría que investigar bounda_time_until_value; en principio el objeto parece claro: aplicar una condición de contorno hasta un valor del tiempo, ¿no?. Supongo que recibe el índice de la condición de contorno y el tiempo y valor hasta el que hay que aplicarla, pero habría que probar con el Pro." — measure `bounda_time_until_value` on the Professional and follow it.
- S2: "Si te parece, hacemos esto, y vamos con los 24 items activos" — work the 24 active items (B4, B6, B8, C91, C95, C97, C115, C119, C121, C125, C130, C131, C133, C139, C143, C150, C159, C160, C161, C162, C164, C168, C169, C170): Professional probe, RED test, fix, docs, green suite, own commit; or close with evidence (class D / decision).

## Tasks

| ID | S | Item | Route | Status | Commit |
|---|---|---|---|---|---|
| T0 | S1 | bounda_time_until_value / _minimum | inline | done (until_value unknown to the Pro; _minimum raw-value rule) | 95c91a8 |
| T1 | S2 | C91 + C150 keyword enums in double records | inline | pending | |
| T2 | S2 | C95 mrange vs value-range expansion | inline | pending | |
| T3 | S2 | C131 quad6 gaps | inline | pending | |
| T4 | S2 | C159 geometry_moving1 on 4 threads | inline | pending | |
| T5 | S2 | C139 post_calcul item names as input | inline | pending | |
| T6 | S2 | C161 geometry_set with bounda_time | inline | pending | |
| T7 | S2 | C170 -trussbeam truss_distribute_mpc | inline | pending | |
| T8 | S2 | C125 prism6 force_element_edge | inline | pending | |
| T9 | S2 | C133 prism18 / prism12 side tables | inline | pending | |
| T10 | S2 | C162 post_global *_summed | inline | pending | |
| T11 | S2 | C164 nonlocal_name gate / buffer | inline | pending | |
| T12 | S2 | C168 control_print_gmsh gaps | inline | pending | |
| T13 | S2 | C115 bounda wall detection | inline | pending | |
| T14 | S2 | C130 bicg breakdown on partly deleted elements | inline | pending | |
| T15 | S2 | C97 tutorial_4 | inline | pending | |
| T16 | S2 | C119, C121, C143, C160, C169 (unknown effort) | inline | pending | |
| T17 | S2 | B4, B6, B8 (large) | inline | pending | |

## Log

- L1 (2026-12-08, user): "vamos con ello. Habría que investigar bounda_time_until_value; en principio el objeto parece claro: aplicar una condición de contorno hasta un valor del tiempo, ¿no?. Supongo que recibe el índice de la condición de contorno y el tiempo y valor hasta el que hay que aplicarla, pero habría que probar con el Pro. Si te parece, hacemos esto, y vamos con los 24 items activos"
- L2: T0 measured: the Professional 02-08-2026 does not know bounda_time_until_value (also stops on its own validation_14_mesh); bounda_time_until_value_maximum is in its binary but always errors. The user's time-window hypothesis does not apply: the until family monitors a data item, not the time. While probing, bounda_time_until_value_minimum on the Professional compares raw values (W = wanted*first, S = start*first); GNU fixed to match (95c91a8, suite 1760/0). Seen: GNU post_node length 4 rejects `-ra -from 2 -to 2 -ra` (Professional accepts) -> new item.
- L3: order small -> medium -> unknown -> large. Route inline unless a Writer trigger fires.
