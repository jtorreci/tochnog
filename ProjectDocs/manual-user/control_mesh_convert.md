# control_mesh_convert

## Description

`control_mesh_convert` converts low-dimensional interface elements to
their isoparametric equivalent, creating the nodes of the opposite
interface side. This makes it easy to obtain a mesh with interface
elements between two blocks of material (e.g. between a pile and the
soil): generate a mesh with `-bar2` elements in the interface (with a
preprocessor like GID), add the interface group data, and use
`control_mesh_convert` to generate the interface elements.

Currently implemented (2D): `-bar2` -> `-quad4` (linear) and
`-bar3` -> `-quad6` (quadratic, 3+3 nodes). The quadratic case needs the
adjacent volume elements to be quadratic too (the Professional suite
uses `-quad8` solids, which are auto-converted to `-quad9`; the
interface bar3 sits on the shared edge).

3D prisms (since 2026-12-09, C133): `-tria6` -> `-prism12` interface
(two tria6 sides); every non-interface `-prism15` solid becomes a
`-prism18` (three tria6 layers, new lateral face centre nodes), and an
interface `-prism15` becomes a `-prism12` (its two triangles; the
vertical mid nodes are removed). Records and node numbers equal to the
Professional 02-08-2026 for the tria6 case; the Professional stops on a
`-prism15` interface input, the GNU follows the manual. A `-prism15`
interface without `control_mesh_convert` stops with "this element type is
not available as interface element".

3D: `-tria3` -> `-prism6`, `-quad4` -> `-hex8` (linear interfaces
between 3D solids) and `-quad8` -> `-hex18` (quadratic facial
interface: a `-quad8` face between two `-hex20`/`-hex27` solids, e.g.
the `interface_quad8_hex20` family, is lifted to the 18-node interface
with 2 quad9 sides; see [hex18](hex18.md)). The `-hex20` solids are
auto-converted to `-hex27` first, so the shared face centre node exists
when the quad8 face is converted.

## Uso

Place it in the data part, with the same `icontrol` index as the
`control_timestep` record:

```
element 1  -bar2 101 102
element_group 1  10
...
group_interface 10  -yes
...
control_mesh_convert 0  -yes
control_mesh_convert_element_group 0  0 1
```

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `0`       | Index of the control record. Must match the `control_timestep` index. |
| `-yes`    | Convert interface elements (`-bar2` -> `-quad4`, `-bar3` -> `-quad6`, `-tria3` -> `-prism6`, `-quad4` -> `-hex8`, 3D `-quad8` -> `-hex18`, `-tria6` -> `-prism12`, interface `-prism15` -> `-prism12`) and the `-prism15` solids to `-prism18`. |

## Related

- `control_mesh_convert_element_group index g_0 g_1 ...` — element groups
  located on ONE side of the interfaces; the elements of these groups
  receive the new nodes of the interface. Listed groups on both sides of
  an interface element, or on neither side, stop the run with "Error, an
  interface element could not be correctly generated for
  CONTROL_MESH_CONVERT."
- `group_interface` — marks an element group as an interface.

## Example

A bar2 interface shared by two blocks is converted to a quad4, creating
the second side of the interface and reconnecting the block on the other
side:

```
element 1  -quad4 1 2 3 4
element 2  -bar2 2 4
element 3  -quad4 2 4 5 6
element_group 1  0
element_group 2  10
element_group 3  0
group_interface 10  -yes
group_interface_materi_elasti_stiffness 10  1000.0 1000.0
control_mesh_convert 0  -yes
control_timestep    0  0.1 1.
```

## Which side gets the new nodes

The new nodes are coincident copies of the interface nodes (a
zero-thickness interface). Which block is reconnected to them only
changes the node numbering, not the results:

- with `control_mesh_convert_element_group`: the listed groups;
- without it: in 2D the block on the right of the `-bar2` direction (for
  `-bar2 3 4` along +x, the block below); in 3D the block on the side of
  the cross product of the first two face edges.

Side 1 of the converted interface element is the listed side, or without
a list the block of the lowest-numbered neighbouring element; the side-1
nodes keep the order of the input line or face. One exception, as the
Professional: when the lowest-numbered neighbouring element belongs to a
listed group that is not the first entry of
`control_mesh_convert_element_group` (`7 0` with element 1 in group 0),
side 1 is the original nodes. Only the record order changes; the results
are the same.

The conversion is done once, also in 2D runs with many time steps.

## Differences with the Professional version

- None known for the side order (C50-MULTIGROUP-SIDE1 closed 2026-12-06:
  the first-position rule above, measured on the Professional; tests
  `interface_convert_2d_group_order1`, `interface_convert_3d_group_order1`).

