# group_beam_memory (developer)

## Implementation

- `beam.cc`, `beam_2d()` and `beam_local()`: `memory` starts at
  `-TOTAL_LINEAR` (default since F5 T2 V4d, 2026-11-02, owner decision
  BEAM-MEMORY-DEFAULT; `-UPDATED` before), the group record is read with
  `GET_IF_EXISTS`, `-TOTAL_LINEAR` and `-UPDATED_LINEAR` (2026-11-27) are
  mapped onto `-UPDATED_WITHOUT_ROTATION` and any other value than `-UPDATED` /
  `-UPDATED_WITHOUT_ROTATION` stops with `db_error`.
- `-UPDATED_WITHOUT_ROTATION`: the initial coordinates are used for the
  beam axes and length. `-UPDATED`: old coordinates = initial + old
  displacement, new = old + vel * dtime. `beam_local()` (every 3D beam)
  takes the local axes and the length L from the old coordinates, the
  geometry at the start of the step (BEAM-UPDATED-LINEAR, 2026-11-27,
  = Professional 02-08-2026 probes bul); `beam_2d()` keeps its old / new
  rotation matrices (no Professional 2D reference).
- `database.cc`: `GROUP_BEAM_MEMORY` (INTEGER, length 1, class BEAM).

## Tests

- `test-2026/group_beam_memory_default1` (no record: 0.24, Professional
  probe `mem_total_linear` element 3).
- `test-2026/group_beam_memory_updated1` (`-updated`, one step: 0.24;
  the Professional stops on this input), `group_beam_memory_updated_steps1/2`
  (10 steps, tip axial dof restrained / free), `group_beam_memory_updated_linear1`.

## Pending refactorings

