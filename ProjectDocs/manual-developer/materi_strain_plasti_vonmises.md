# materi_strain_plasti_vonmises

## Implementation (F5 T2 V7)

- **Input:** `input.cc` parses the initia word, sets the flag
  `materi_strain_plasti_vonmises` and the start index `vmepp_indx`. It adds 6
  components of dof type `-MATERI_STRAIN_PLASTI_VONMISES`, with layout
  MATRIX.
- **Declarations:** the enum is appended in `tochnog.h` / `tochnog-mod.h`
  (F5 T2 V7 block), and the globals are in `initia.cc`.
- **Labels:** `database.cc` gives the labels `eppvoxx..eppvozz` (dof label
  block) and the name.
- **Fill:** in `materi.cc`, inside the strain recovery block (the one that
  fills epe/epp/ept with `strain_recovery_weight`), after the block loop.
  The dof gets `volume * w_rec * inc_epp / dtime`, the same increment and
  weight as `materi_strain_plasti`. It is filled only when
  `get_group_data(GROUP_MATERI_PLASTI_VONMISES)` exists for the element group.
- **Recovery weight:** `general.cc` uses `strain_recovery_weight` for this
  dof type (recovery weight list), so the nodal value equals epp exactly.
  It also adds the type to the inertia list (inertia 1) and the
  convection list.
- **Other registrations:** `check.cc` (check_unknown) and `so.cc`
  (excluded from the linear shortcut).

## Verification

The Professional 02-08-2026 gives the same values and labels (C108 probes). Test
`materi_strain_plasti_model1`: the vonmises columns equal epp at every node (|diff| <= 1e-12), epp is
non-zero, and the camclay / mohr_coul / tension / vonmises columns of the
other models are 0 (`strain_plasti_model_check` in
`scripts/build_safe.sh`).

## Pending / notes

- The older per-model dofs (hardsoil, cap, compression, diprisco,
  druckprag, `ddacc43`) use a different mechanism. They are filled in
  every group whatever the model, with the h_lump weight, so on tria3
  their nodal values differ from epp. The Professional keeps them at 0
  under another model. Recorded as BACKLOG C107; it is not changed here
  because the change would alter existing output.
- Combined models are not split per yield surface.

## Flow-rule derivative step (C181, resolved 2026-12-11)

`plasti.cc` `plasti_rule()` `GET_FLOW_RULE_GRAD` builds the flow
direction by central differences with a relative step times the stress
norm. The step is `EPS_SIG_VONMISES` (1e-2) when the active law is
`GROUP_MATERI_PLASTI_VONMISES`, `EPS_SIG_DIPRISCO` (1e-2) for
`GROUP_MATERI_PLASTI_DIPRISCO` (C119, 2026-12-13) and `EPS_SIG` (1e-5)
for every other law. The constants are wrapped in `#ifndef`, so a study
build can override them (`-DEPS_SIG=...`, `-DEPS_SIG_VONMISES=...`,
`-DEPS_SIG_DIPRISCO=...`). No input record selects the step.

The Professional 02-08-2026 uses 1e-2: its von Mises plastic strain has
a small volumetric part, growing with (|sig|/|s|)^2. With the 1e-2 step
the GNU equals it to round-off (confined compression probe, test
`vonmises_flow_step_confined1`; with C180 the `ho_mech3` 4x4 cut and
`control_repeat_first_step_velocity1` to 1e-12). The other laws keep
1e-5: the 2026-12-11 study (BACKLOG C181) found no consistent gain for
them, and the exact Mohr-Coulomb return moves away from the exact answer
with 1e-2. C119 (owner decision 2026-12-13): di Prisco also uses 1e-2.
On the Professional `other/diprisc1` shortened to t 0.004 the sigxx gap
falls from 0.019 to 0.0027 (loose data) and from 0.012 to 0.0023 (dense
data). The shift from 1e-5 is exactly quadratic in the step (221 eps^2 on
sigxx); the residual 0.0027 looked like an effective step of about
0.0094, but it was the stress where the direction is evaluated: the
Professional step is exactly 1e-2 times the norm of the 9 stress
components (`max(1e-8, 0.01 |sig|)`, disassembly `plasti_rule` at
0x52f107-0x52f19b; a binary patch of that constant moves the Professional
direction by exactly the GNU quadratic shift), and its trial uses the
end-of-step Lade stiffness (see
[group_materi_elasti_lade](group_materi_elasti_lade.md)). Test
`diprisco_flow_step1`.

Frame dependence (C198, 2026-12-15): the step perturbs each stress
component in the axes frame, so the truncation error of the 1e-2 central
difference (a volumetric part in the direction) depends on the
orientation of the axes. One hex8, initial stress -300, E 1000, nu 0.25,
yield 60, isochoric strain path [0.05, -0.2, 0] in the axes frame and
rotated 45 degrees about z: p 399.763588 / 400.009685 (exact 400,
q 60 in both). The Professional 02-08-2026 gives the same values to all
printed digits in both frames, so the behaviour is kept (C181).
Tests `vonmises_frame_axes1` and `vonmises_frame_rotation1`.

Hardcoded parameters: `EPS_SIG` 1e-5, `EPS_SIG_VONMISES` 1e-2,
`EPS_SIG_DIPRISCO` 1e-2.
Pending refactoring: the law-dependent step is a single `if` on
`plasti_type`; a per-law step table would be cleaner if more laws need
their own step.
