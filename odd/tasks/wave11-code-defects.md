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
| T1 | S1, S5 | inline | open | - |
| T2 | S2, S5 | inline (explore first: dof apply path) | open | - |
| T3 | S3, S5 | inline (reproduce under ASan first) | open | - |
| T4 | S4, S5 | inline | open | - |

## Verification per task

1. Write the regression input and record the wrong result on the current binary (RED).
2. Fix, rebuild clean, rerun the input (GREEN), compare with the Professional when it supports the case.
3. Run `scripts/audit_db_buffers.py` and the suite.
4. Full gate on the branch; every changed output listed and explained in the Log.
5. Merge into port/integration and close the backlog row with the commit.

## Log

- L1 (2026-12-26, owner): "si, y anota los bugs para tratarlos y verificar la solución"
- L2 (2026-12-26): defects recorded as C228-C231 in `ProjectDocs/BACKLOG-OPEN-ISSUES.md`; none fixed yet.
