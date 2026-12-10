# point_search_prefilter

Faster point-in-element searches (BACKLOG B4, 2026-12-10). Remeshing
(`control_mesh_new_mesh`: mapping the old solution on the new mesh)
and element-target contact (`contact_*` with target elements) looked
for every node in every element. Elements far from the point are now
skipped with a bounding-sphere test before the exact search.

There is no input: the results are identical to the previous version,
only faster. Example: the sfnet test `examp24` (150 remesh and contact
cycles) runs 6.5 times faster: 508 s -> 78 s (20 cycles: 73 s -> 11 s).

## Differences with the Professional version

None: no result changes.
