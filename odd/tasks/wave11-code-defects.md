# Wave 11 code defects: fix and verify

Objective: fix the four source defects the wave 11 documentation teams found, each proven by a failing test first.
Branch: one `port/fix-c2NN` branch per defect, merged into port/integration after the full gate. Runner: `scripts/build_safe.sh` (suite) plus the factory full gate (byte-for-byte on 2181 inputs).

## Specs

- S1 (C228): `strain_settlement_creep()` in `materi.cc` must add the vertical creep increment once in 3D and must not add the lateral increment to the yy component in 2D. Evidence: wave 11 team D measured a doubled settlement (`odd/factory/w11-team-d.md`, Log line 156 and 164).
- S2 (C229): with the default `global_element_dof_apply -yes`, the `materi_history_variables` dofs keep their value between steps instead of growing (probe: hisv0 80 instead of 5 after five steps, +15 per step).
- S3 (C230): a one-dimensional `-bar2` model with `delete_time` 0 ends with rc 0, as it does with `delete_time` 0.1 (today two runs end rc 139).
- S4 (C231): `mesh_activate_gravity_vertical()` in `mesh.cc` uses the vertical coordinate that exists in a one-dimensional model, never index 1.
- S5 (all): each fix has a regression input in the validation suite that fails before the fix and passes after it; the user and developer pages that describe the defect, and DIVERGENCES if the output changes against the Professional, are updated in the same commit; the full gate reports every changed output and each change is explained (owner decision L27 applies only to output-only or better-resolved flows).

## Tasks

| ID | Specs | Route | Status | Commit |
|---|---|---|---|---|
| T1 | S1, S5 | inline | done | `bc05ae4e` (merge `64b1467c`) |
| T2 | S2, S5 | inline after one explorer map | done | `baeaae2c`, `8f122611`, `71fc1002` (merge `171e49f8`) |
| T3 | S3, S5 | inline (ASan + instrumented build) | done | `16b4b656`, `9c72c739`, `00f67597`, `0c26f413` (merge `e4554e5f`) |
| T4 | S4, S5 | inline | done | `1fef42ea`, `93e9d739` (merge `3911b0d0`) |

## Verification per task

1. Write the regression input and record the wrong result on the current binary (RED).
2. Fix, rebuild clean, rerun the input (GREEN), compare with the Professional when it supports the case.
3. Run `scripts/audit_db_buffers.py` and the suite.
4. Full gate on the branch; every changed output listed and explained in the Log.
5. Merge into port/integration and close the backlog row with the commit.

## Log

- L1 (2026-12-26, owner): "si, y anota los bugs para tratarlos y verificar la solución"
- L2 (2026-12-26): defects recorded as C228-C231 in `ProjectDocs/BACKLOG-OPEN-ISSUES.md`; none fixed yet.
- L3 (2026-12-26): T1 C228. RED: 3D hex8 disz -0.000526, 2D lateral 0.5 disy -0.000395 (expected -0.000263, the 2D lateral-0 value). GREEN after the fix; gate fix-c228-f1 PASS, no oracle output changed. The Professional ignores the record (K16), so no Pro comparison.
- L4 (2026-12-26): T4 C231. RED: 1D two-bar column at t=0.5 gave both elements half the window (node 3 disx -0.0125); GREEN: lower element active, upper not yet (disx -0.005, node 3 stress 0). Gate fix-c231-f1 PASS, no oracle output changed.
- L5 (2026-12-26): T2 C229. Explorer map: with -yes old_hisv is the stored point value (starts at 0, C100) and new_hisv the nodal interpolation; three element evaluations per step add 3*(node-point). Fix: new_hisv starts from old_hisv under -yes, read slot hisv_indx+i*nder. RED hisv_keep_yes rc 1 (50/70), GREEN rc 0 (5/7). Gate f1: 2 oracle diffs, node_rhside hisv column round-off to exact 0 (creset_geom, plasti_apply3), node_dof identical; accepted under L27; gate f2 PASS. The point value itself still starts at 0 (C100); seeding it from node_dof is a separate decision.
- L6 (2026-12-26): T3 C230. ASan: null read in db_active_index from parallel_contact; instrumented build: element_matrix_* length 0 because every element was deleted (mnol 0). Root cause: failure() kept tmp/threshold/delete_time of the previous element, so group 1 without a failure record failed with element 1; delete_time 0 also gave factor 1-0/0 = NaN. Fixes: per-element criterion flag, zero-width window deletes at once, matrix length at least 1. RED base rc 1/139/139, GREEN rc 0. Gate f1: materi_failure_apply2 changed (element 2 no longer fails, keeps its stress); accepted under L27 as a better-resolved flow (the Pro stops with a program error there); gate f2 PASS.
