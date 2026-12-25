# strain_volume_element

Prescribes a volume strain to a set of elements and reports the resulting volume increase of the set.

**Status:** complete

## Description

The `strain_volume_*` family (records `strain_volume_relative_time`,
`strain_volume_absolute_time`, `strain_volume_element`,
`strain_volume_element_group` and `strain_volume_geometry`) prescribes a
volume strain to a set of elements, for example for grouting, swelling or
thermal-like expansion of a region.

### Effect on the calculation

- A third of the volume strain eps_v is added to the normal strain in x, y and
  z (also in z in a plane-strain model) as a strain that the stress does not
  see:

  ```
  stress = D (eps - eps_v/3 I)
  ```

  The actual deformation depends on the boundary conditions. A fully fixed
  `hex8` with a volume strain of 3 per cent reports `sxx` = `syy` = `szz` =
  `-E/(1-2 nu) * 0.01`; a free element grows by eps_v.
- eps_v is the value of the time table at the current time point; it is not
  summed over the time steps. Outside the time range of the table it is 0.
- The relative table gives a percentage of the initial volume of the
  element: 100 doubles the volume.
- The absolute table gives a volume increase; it is divided by the initial
  volume of the whole selected set, so every element of the set receives the
  same strain.
- Only isoparametric elements of a `-materi` group can carry a volume strain.
  Beams, trusses, truss-beams, springs, contact springs and interface elements
  are never selected.

### The selected set

The elements of an index satisfy every selector that index gives:

- `strain_volume_element`: the element number is in the list;
- `strain_volume_element_group`: the element belongs to one of the listed
  element groups;
- `strain_volume_geometry`: all nodes of the element lie inside the geometry
  entity.

For example, an index with the element 1 in its element list and the groups 0
and 1 selects element 1 only. When no element satisfies all the selectors, the
set is empty and every result is 0. Without any of the three selectors, every
isoparametric element of a `-materi` group is in the set.

Exactly one of the two time tables is given per index; giving both is an input
error. An element that belongs to several indices takes the highest index that
has a table and contains the element.

The analysis must be a small-deformation one. A selected element whose group
has a large deformation memory (`-updated`, `-updated_without_rotation`,
`-total`, `-total_piola`) stops the calculation with the error `Error:
strain_volume needs a small deformation memory (-total_linear or
-updated_linear) in element group`. Use `-total_linear` or `-updated_linear`.

## Syntax

```
strain_volume_relative_time   <index> <time_0> <percentage_0> <time_1> <percentage_1> ...
strain_volume_absolute_time   <index> <time_0> <volume_increase_0> <time_1> <volume_increase_1> ...
strain_volume_element         <index> <element_0> <element_1> ...
strain_volume_element_group   <index> <element_group_0> <element_group_1> ...
strain_volume_geometry        <index> <geometry_item_name> <geometry_item_index>
```

The two tables are pairs of time and value; the value is interpolated linearly
between the pairs. The element, group and geometry records take a list of
selectors; `strain_volume_geometry` takes one geometry entity (for example
`-geometry_brick` and its index).

## Parameters

| Parameter | Meaning |
|---|---|
| `strain_volume_relative_time` | Pairs of time and volume strain as a percentage of the initial volume of the set (100 doubles the volume). |
| `strain_volume_absolute_time` | Pairs of time and volume increase; the increase is divided by the initial volume of the set. |
| `strain_volume_element` | List of element numbers in the set. |
| `strain_volume_element_group` | List of element groups in the set: the elements that belong to one of them satisfy this selector. |
| `strain_volume_geometry` | One geometry entity (`<geometry_item_name>` and `<geometry_item_index>`): an element satisfies this selector when all its nodes lie inside the entity. |

## Example

A free `hex8` block of 2 x 2 x 1 units (initial volume 4) gets an absolute
volume increase of 0.1234 at t = 3:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 2 0 0
node 3 0 2 0
node 4 2 2 0
node 5 0 0 1
node 6 2 0 1
node 7 0 2 1
node 8 2 2 1
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.e6
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 10 -ra 1 2 5 6 -ra -vely
bounda_dof 20 -ra 1 3 5 7 -ra -velx
bounda_dof 30 -ra 1 2 3 4 -ra -velz
strain_volume_absolute_time 10 0. 0. 3. 0.1234 1.e10 0.1234
strain_volume_element 10 1
control_timestep 10 1. 3.
target_item 0 -post_strain_volume_initial 10 0
target_value 0 4. 1.e-10
target_item 1 -post_strain_volume_absolute 10 0
target_value 1 0.1234 1.e-8
target_item 2 -post_strain_volume_relative 10 0
target_value 2 3.085 1.e-8
end_data
```

The set has the initial volume 4, its absolute volume increase is 0.1234 and
the relative increase is 3.085 per cent, its volume growing from 4 to 4.1234.

## Output

With the same index:

- `post_strain_volume_initial`: the initial volume of the set, computed from
  the input coordinates before the calculation;
- `post_strain_volume_absolute`: the summed actual volume increase, the
  integral of the strain trace over the set;
- `post_strain_volume_relative`: 100 times the absolute increase divided by
  the initial volume.

## Notes

- A table with a single time-value pair gives its value at all times. With two
  or more pairs the value is interpolated linearly and is 0 outside the range.
- An index that has selectors but no time table imposes no strain.
- The default memory of a group is `-total_linear` when the model has
  `materi_displacement` and `-updated_linear` otherwise; the record
  `control_materi_updated_apply -yes` makes the default `-updated`, which is
  refused for a selected element.
- The error for both tables in one index reads `Error: give either
  strain_volume_relative_time or strain_volume_absolute_time for index`.
- Test inputs of the suite: `strain_volume1`, `strain_volume_fixed1`,
  `strain_volume_plane1`, `strain_volume_all1`, `strain_volume_element_list1`,
  `strain_volume_group1`, `strain_volume_geometry1`, `strain_volume_index1`,
  `strain_volume_index2`, `strain_volume_error1`.

## Differences with the Professional version

Each item is a row of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). The rest of the
behaviour equals the Professional, measured to 1e-8 on the test inputs above.

- **Several elements in `strain_volume_element`**
  (`STRAIN-VOLUME-ELEMENT-LIST`). The GNU puts every listed element in the
  set, as the manual says. The Professional uses only the first listed
  element.
- **Both time tables in one index** (`STRAIN-VOLUME-BOTH-TABLES`). The GNU
  stops with the input error above, as the manual says. The Professional
  silently uses the absolute table.
- **Large deformation memory** (`STRAIN-VOLUME-LARGE-DEFORMATION`). The GNU
  refuses the input error above, as the manual says. The Professional runs and
  returns unreliable values.

## See also

- [post_strain_volume_initial](post_strain_volume_initial.md)
- [group_materi_memory_total_linear](group_materi_memory_total_linear.md)
- [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md)

## History

- `strain_volume_*` family implemented from the manual 6.1062-6.1066: F5 T5 U8.
- Several elements in `strain_volume_element` accepted, both tables refused,
  large deformation memory refused: owner decisions 2026-11-22 and 2026-11-23
  (`STRAIN-VOLUME-ELEMENT-LIST`, `STRAIN-VOLUME-BOTH-TABLES`,
  `STRAIN-VOLUME-LARGE-DEFORMATION`).
