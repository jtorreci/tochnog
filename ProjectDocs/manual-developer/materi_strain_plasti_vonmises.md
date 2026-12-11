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

## Flow-rule derivative step (C181, 2026-12-10, deferred as class B 2026-12-11)

`plasti.cc` `plasti_rule()` `GET_FLOW_RULE_GRAD` builds the flow
direction by central differences with the relative step `EPS_SIG`
(1e-5) times the stress norm. The Professional 02-08-2026 uses 1e-2: its
von Mises plastic strain has a small volumetric part, growing with
(|sig|/|s|)^2 (confined compression probes `b6/e1`; a GNU build with
`-DEPS_SIG=1.e-2` matches to 11 digits). `EPS_SIG` is now wrapped in
`#ifndef` so a study build can override it; the default is unchanged
because 22 suite checks of other laws change with 1e-2 (BACKLOG C181,
DIVERGENCES FLOW-DERIVATIVE-STEP).

The 2026-12-11 study compared those checks with the Professional: only
von Mises matches 1e-2 to round-off; the exact Mohr-Coulomb return and
some hardening-soil / wall cases move away, the rest are inconclusive.
Decision (owner, 2026-12-11): keep 1e-5 for every law, class B.

Future option, not implemented: use the 1e-2 step for von Mises only (a
law-dependent step in `plasti_rule()`, e.g. a second constant selected
when the active yield function is `GROUP_MATERI_PLASTI_VONMISES`). It
would make the GNU equal to the Professional for von Mises: the confined
compression probes and, together with C180, the 4x4 `ho_mech3` cut match
to 1e-11 (about 0.2 % on sigxx under high mean stress today). Cost: a
special case in the generic flow-rule code, and the von Mises suite
targets that depend on a deviatoric flow must be re-derived.
