# control_mesh_convert

Converts interface elements that share only one side with the surrounding mesh into two-sided interface elements.

**Status:** complete

## Description

The conversion duplicates the interface nodes, reconnects the volume elements, and gives the interface element two sides. It is useful when the input mesh represents an interface by a line or face shared with only one volume element.

Supported conversions include `-bar2` to `-quad4`, `-bar3` to `-quad6`, `-tria3` to `-prism6`, `-tria6` to `-prism12`, `-quad4` to `-hex8`, and `-quad8` to `-hex18`. Solid `-prism15` elements are converted to `-prism18` before the interface conversion.

## Syntax

```
control_mesh_convert index switch
control_mesh_convert_element_group index group_0 [group_1 ...]
```

The second record is optional.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index. The first active `-yes` record in the control range selects the index used by the conversion. |
| `switch` | `-yes` performs the conversion; `-no` disables it. |
| `group_n` | Integer element groups on exactly one side of each selected interface. These volume elements receive the duplicated nodes. |

Without `control_mesh_convert_element_group`, the conversion selects the adjacent sides automatically. If a group list is present, listing groups on both sides or on neither side of an interface is an error.

## Example

Convert the bar between two quadrilateral blocks into a four-node interface element.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
node 5 0. 2.
node 6 1. 2.
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element 3 -bar2 3 4
element_group 1 0
element_group 2 1
element_group 3 10
group_type 0 -materi
group_type 1 -materi
group_type 10 -materi
group_interface 10 -yes
control_mesh_convert 0 -yes
control_mesh_convert_element_group 0 1
end_data
```

The converted element 3 is a `-quad4`; the block in group 1 uses the new coincident nodes.

## Notes

Only elements in groups marked by `group_interface` are converted. The operation is performed once before the data calculations. The records are defined in `db_records.cc`; `interface_convert()` in `interface.cc` performs the conversion.

## Differences with the Professional version

None known.

## See also

- [group_interface](group_interface.md)
