# refine_locally_bar2

Local mesh refinement with `control_mesh_refine_locally` supports `-bar2` elements.

**Status:** partial: `-bar3` passes the initial shape check but has no side-list branch, so it falls to the `-tet10` assert/branch.

## Description

`control_mesh_refine_locally` refines elements locally by splitting the elements around their sides. The element-shape dispatch in `refine_l.cc` (`refine_locally()`) supports `-bar2`, `-tria3`, `-tria6`, `-tet4` and `-tet10`. Element types outside that list are not supported: the initial check stops with the error `Error: illegal element for CONTROL_MESH_REFINE_LOCALLY detected.` except for `-bar3`, which passes that check but has no side-list branch (see Notes).

For a `-bar2` element the routine inserts a node at the midpoint of the element and replaces the element with two `-bar2` elements. A following correction pass also refines neighbours that received an extra node from a refined element.

There is no record named `refine_locally_bar2`. The feature is part of `control_mesh_refine_locally` and its companion records.

## Syntax

```
control_mesh_refine_locally <index> <percentage>
```

`index` is the control index at which the refinement runs and `percentage` is the share of elements with the largest residue that is refined. The element shape is selected by the element records; a `-bar2` element uses the bar branch of `refine_locally()`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index; no default. |
| `percentage` | DOUBLE, 0 to 100: an element is refined when its residue is at or above the quantile that leaves this percentage of the elements; 100 refines all eligible elements. No default. |
| element shape | The supported shapes are `-bar2`, `-tria3`, `-tria6`, `-tet4` and `-tet10`. |

## Example

Two `-bar2` elements with `control_mesh_refine_locally 0 100.`. The elements are refined locally and the run completes.

```tochnog
(
Local refinement of a bar2 mesh.
)
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
node 3 2.
element 1 -bar2 1 2
element 2 -bar2 2 3
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_time 0 0.
bounda_time 1 0.
control_mesh_refine_locally 0 100.
control_mesh_refine_locally_dof 0 -nothing
control_timestep 0 1. 1.
end_data
```

## Notes

The dispatch in `refine_l.cc` (`refine_locally()`) uses a chain of `else if` branches for the element shapes. The supported shapes are `-bar2`, `-tria3`, `-tria6`, `-tet4` and `-tet10`.

Warning: `-bar3` is not supported. The initial shape check admits it, but the side-list dispatch duplicates the `-bar2` branch and has no `-bar3` branch, so a `-bar3` element falls through to the `-tet10` assert/branch.

The companion records `control_mesh_refine_locally_unknown` (also accepted as `control_mesh_refine_locally_dof`), `control_mesh_refine_locally_only`, `control_mesh_refine_locally_not`, `control_mesh_refine_locally_geometry`, `control_mesh_refine_locally_minimal_size`, `control_mesh_refine_locally_only_method` and `control_mesh_refine_locally_not_method` select the residue item and the refined elements.

## Differences with the Professional version

No known differences.

## See also

- [element_geometry_selection](element_geometry_selection.md)

## History

- The element-shape dispatch was corrected so that a `-bar2` element no longer falls through to the tetrahedral branch and aborts the calculation.
