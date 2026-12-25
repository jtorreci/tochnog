# point_search_prefilter

A bounding-sphere prefilter that speeds up point-in-element searches without changing the results.

**Status:** complete

## Description

Two searches look for a point in the elements of a mesh: the mapping of the old solution onto a new mesh (`control_mesh_new_mesh`) and the search of the target elements of element-target contact (`contact_target_element_group`, `contact_target_geometry`). Both keep the results of the full search and skip elements that cannot contain the point.

- For the mesh mapping, `map_cache_build()` in `map.cc` stores the centroid and the radius of every old element. `map_cache_may_contain()` skips an element when the point is farther than 1.1 radii from its centroid (`MAP_CACHE_FACTOR`).
- For element-target contact, `parallel_contact()` in `contact.cc` computes the same centroid and radius for the target elements and skips a target that is farther than 1.1 radii (`CONTACT_CACHE_FACTOR`).

The exact test itself, `point_el()` in `point_el.cc`, is unchanged.

## Syntax

None. The prefilter has no input record and no keyword. It acts in every run that maps a mesh with `control_mesh_new_mesh` or that searches target elements in element-target contact.

## Parameters

None. The two factors are fixed in the source: `MAP_CACHE_FACTOR` in `map.cc` and `CONTACT_CACHE_FACTOR` in `contact.cc`, both 1.1.

## Example

```tochnog
(
Element-target contact of a quad4 block (group 1) on a 3 x 2 block of
target quad4 elements (group 2): the contact search uses the centroid and
radius prefilter of the target elements.
)
echo -no
number_of_space_dimensions 2
materi_velocity
end_initia
mesh -follow_material -follow_material
timestep_predict_velocity -yes
node 1  0. 0.
node 2  1. 0.
node 3  2. 0.
node 4  3. 0.
node 5  0. 1.
node 6  1. 1.
node 7  2. 1.
node 8  3. 1.
node 9  0. 2.
node 10  1. 2.
node 11  2. 2.
node 12  3. 2.
node 13  1.25 1.99
node 14  1.75 1.99
node 15  1.25 2.5
node 16  1.75 2.5
element 1  -quad4 1 2 5 6
element_group 1  2
element 2  -quad4 2 3 6 7
element_group 2  2
element 3  -quad4 3 4 7 8
element_group 3  2
element 4  -quad4 5 6 9 10
element_group 4  2
element 5  -quad4 6 7 10 11
element_group 5  2
element 6  -quad4 7 8 11 12
element_group 6  2
element 7  -quad4 13 14 15 16
element_group 7  1
group_type 1  -materi
group_materi_density 1  1.e6
group_type 2  -materi
group_materi_density 2  1.e6
node_dof 13  0. -0.03
node_dof 14  0. -0.03
contact_target_element_group  2
contact_penalty_velocity  1.e10
control_timestep   10  1. 1.
target_item  1  -node_dof 13 -vely
target_value 1  -0.01 1.e-6
target_item  2  -node_dof 10 -vely
target_value 2  -0.02 1.e-6
end_data
```

The targets pass: node 13 ends with `vely` -0.01 and node 10 with -0.02, so the target element is found through the prefilter.

## Notes

- The result and the order of the search are unchanged.
- The contact cache covers the element types `-bar2`, `-quad4`, `-tet4`, `-hex8` and the 2D `-tria3`; 3D triangles and other element types are never skipped by the contact prefilter.
- In the mesh mapping, 3D triangles are never skipped; the other element types are skipped only outside 1.1 radii. The factor 1.1 has margin over the acceptance of `point_el()`, which rejects beyond 1 + 1e-6 radii for bars, quads, hexes and prisms, and the enlarged tet and 2D triangle stay within 1.004 radii.

## Differences with the Professional version

No known differences.

## History

- The prefilter was added (`B4`, 2026-12-10); the search order and the results are unchanged. The sfnet test `examp24` (150 remesh and contact cycles) runs 6.5 times faster.
