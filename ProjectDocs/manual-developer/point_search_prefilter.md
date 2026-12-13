# point_search_prefilter (developer)

Bounding-sphere prefilter of the brute-force point-in-element searches
of the mesh mapping and the element-target contact (BACKLOG B4,
2026-12-10). Behaviour-preserving: the results are bit-identical.

## Where

- `map.cc`: `map_cache_build()` / `map_cache_free()` (called around
  `parallel_map_element` / `parallel_map_node` in `new_mesh.cc`, both
  mapping sites), `map_cache_may_contain()`, and the cached branches of
  `map_element()` / `map_node()`. The cache holds per old element its
  type, nodes, node coordinates (flat arrays with offsets), centroid and
  radius.
- `contact.cc` `parallel_contact()`: `contact_cache_centroid` /
  `contact_cache_radius`, built once per call with the coordinates the
  search uses (displacement and the explicit prediction added);
  the element-target branch `continue`s when the contacter is far.

## Rule

A target / old element is skipped when the point is farther than
`MAP_CACHE_FACTOR` / `CONTACT_CACHE_FACTOR` (1.1) radii (+1e-12) from
its centroid. Why that never rejects a point `point_el()` would accept:

- bars, quads, hexes, prisms: `point_el()` itself returns 0 beyond
  (1 + EPS_SIZE) radii, EPS_SIZE = 1e-6 in `point_el.cc`;
- tets and 2D triangles: the accepted region is the simplex enlarged
  by eps_iso (1e-3), within 1.004 radii of the centroid;
- triangles in 3D project the point on their plane: never skipped;
- contact element types the search refuses (anything but bar2, tria3,
  quad4, tet4, hex8) are never skipped, so its error stays.

The scan order (first element that contains the point), the
smallest-distance fallback (`map_always`: the centroid is the same sum
as the scan, coords/old_nnol in node order) and the weights of
`map_node` (the fallback still calls `point_el()` on the chosen
element) are unchanged.

## Evidence

- Differential runs, HEAD binary vs new, `.dbs` compared without
  `time_calculation` / `time_at_start`: examp9, ho_mech3, examp24 (3 and
  20 cycles) and the 30 validation inputs with contact or
  `control_mesh_new_mesh`: identical.
- examp24 with 20 `control_repeat` cycles: 73 s -> 57 s with the mapping
  cache, -> 11 s with the contact prefilter. Full examp24 (150 cycles):
  508 s -> 78 s, identical `.dbs`. gprof (3 cycles): the
  mapping `point_el()` calls fell from ~29 M per cycle to 37 thousand
  in total; the contact search made 38.9 M `point_el()` calls before.

## Pending

- The searches stay O(N_new x N_old) in the distance tests; a spatial
  index (grid / tree) would make them O(N log N). Not needed for the
  corpus after this change.
