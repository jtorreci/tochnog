# contact_target_element_group (element-target contact)

## What it does

`contact_target_element_group group_0 group_1 ...` (manual Professional
6.105) makes the elements of the listed element groups act as contact
targets. A node of another element that penetrates a target element is
pushed back through the nearest boundary side of that element with the
penalty `contact_penalty_velocity * penetration`; the reaction goes to
the side nodes, so momentum (and, with the other penalties, pressure or
temperature) is exchanged between contacter and target.

A target side is used only when all its nodes are on the boundary of the
mesh (`node_boundary`, manual 6.875). Since 2026-10-07 the GNU generates
`node_boundary` itself when `contact_target_element_group` is given and
the input has no `node_boundary` record: a node is on the boundary when
it belongs to an element side that no other element shares. The generated
records are printed in the dbs file, as the Professional does.

## Why it is useful

Professional inputs (`contac1`, `contac4`, `axisym3`) rely on the
automatic boundary; before, the GNU found no boundary side and no contact
happened at all (the contacter flew through the target).

## Syntax

```
contact_target_element_group  group_0 group_1 ...
contact_penalty_velocity      penalty
```

| Parameter | Meaning |
|-----------|---------|
| `group_i` | Element groups whose elements are targets (`-bar2`, `-tria3`, `-quad4`, `-tet4`, `-hex8`). |

Hand-written `node_boundary index -yes` records (GNU 2014 inputs such as
sfnet `contac1`) are still accepted; then no boundary is generated.

## Example

1D, Professional test `other/contac1`
(`validation-suite/test-2026/contact_element_target_boundary1.dat`):

```
element 1  -bar2 1 2
element 2  -bar2 3 4
element 3  -bar2 4 5
element_group 1 1
element_group 2 2
element_group 3 2
node_dof 2 +0.03
contact_target_element_group  2
contact_penalty_velocity  1.e10
```

After one step node 2 has velx 0.02 and node 3 velx 0.01 (Professional
0.02 / 0.01). A 2D quad4 case is
`validation-suite/test-2026/contact_element_target_boundary2d1.dat`.

### Contact on a fixed mesh (2026-12-08, BACKLOG C173)

On the default `-fixed_in_space` mesh without `materi_displacement` the
node coordinates never move. The contacter and the target element are
then tested at their material position (node plus velocity times time
step) in every equilibrium iteration, not only in the first one.
Before, the contact was found in iteration 1 and lost in iteration 2, and
a contacter that only reached the target within the step kept its
velocity. Example:
`validation-suite/test-2026/contact_element_target_fixed_mesh1.dat` (quad4
falling at vely 100 on a 2x2 target block, 3 iterations): node 10 vely
-95.0951, target node 7 -19.3295, the same as the Professional
02-08-2026.

## Differences with the Professional version

- A target needs more than one layer of elements (manual 6.105). When a
  contacter node enters a target element whose nodes are all on the
  boundary of the mesh, both versions stop with "Error, a target element
  has all nodes on the boundary of the mesh." A single-layer target that
  no contacter enters does not stop the run (test
  `contact_element_target_single_layer1` / `_free1`).
- The Professional writes `node_boundary` and `element_boundary` in every
  run; the GNU only generates `node_boundary`, and only for element-target
  contact (DIVERGENCES MESH-BOUNDARY-DEFAULT, ELEMENT-BOUNDARY-ALL).
- hex8 targets: contact on the top, bottom and y faces equals the
  Professional (test `contact_element_target_hex8_1`). On the two x faces
  of a hex8 target the Professional finds no contact; the GNU treats them
  as every other face (DIVERGENCES class D HEX8-TARGET-X-FACE, test
  `contact_element_target_hex8_xface1`).
- Without `contact_target_element_group` and `contact_target_geometry`
  the Professional stops ("Error, either CONTACT_TARGET_GEOMETRY or
  CONTACT_TARGET_ELEMENT_GROUP should be specified."); the GNU accepts it
  for the 2014 inputs, and then every element can act as target. This is a
  deliberate GNU extension (DIVERGENCES class C CONTACT-TARGET-REQUIRED,
  2026-12-06); give a target record for inputs that must also run in the
  Professional.
