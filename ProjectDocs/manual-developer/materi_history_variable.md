# materi_history_variable — developer

See [names_2026_aliases](names_2026_aliases.md).

## Integration-point state (C229, 2026-12-26)

- `materi()` (`materi.cc`) reads variable `i` at the slot `hisv_indx + i*nder`,
  the same slot it writes. With `options_element_dof == -YES`, `old_hisv` is the
  stored `ELEMENT_INTPNT_DOF` value and `new_unknowns` is interpolated from the
  nodes (`elem.cc`); `new_hisv` now starts from `old_hisv`, so an unwritten
  variable adds no `(node - point)` term to the node at each of the element
  evaluations of a step. Kappa, kappa_shear and hshis use their own reset in
  `elem.cc`.
- Behaviour change for the laws that write only part of `new_hisv` (Cam clay
  writes it on the yield-rule path): their unwritten entries keep the old
  value instead of the interpolated nodal value.
- Suite inputs: `hisv_keep_yes`, `hisv_keep_no`.
