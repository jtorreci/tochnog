# control_print_frd

> Since F5 W2 V2 `control_print_frd_freecad` / `control_print_frd_prepomax` and their global defaults are consumed: see [print_frd_freecad](print_frd_freecad.md) and [print_frd_prepomax](print_frd_prepomax.md).

## Description

`control_print_frd` writes the mesh and the nodal results in the
**CalculiX result format** (`.frd` file). The `.frd` files can be plotted
by CGX (the CalculiX postprocessor), FreeCAD and prepomax.

This is the CalculiX counterpart of `control_print_gid` /
`control_print_vtk` / `control_print_gmsh`: use it when the results are to
be viewed or post-processed in the CalculiX ecosystem or FreeCAD.

The file has the layout of the Professional version 02-08-2026 (BACKLOG
C27): the same blocks, names and number formats, so a script written for
a Professional `.frd` file reads the GNU one.

## Uso

Place it in the data part, with the same `icontrol` index as the
`control_timestep` record whose results you want to export:

```
control_print_frd 20 -yes
```

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `20`      | Index of the control record. Must match an active `control_timestep`. |
| switch    | `-yes`: single file `<base>.frd`; the first print of the run starts the file, later prints are appended, and ` 9999` closes it at the end of the run. `-separate_index`: file `<base>_<icontrol>.frd` with three digits (`excavation_020.frd`), rewritten by every print of that index. `-separate_sequential`: files `<base>_0000.frd`, `<base>_0001.frd`, ..., one per print. |

`-yes_sequential` is accepted by the GNU version as a synonym of `-yes`
(the Professional rejects it).

## Output

- **Header**: `1C`, `1UDATE` and `1UTIME` (date and time of the run),
  `1UPGM CalculiX`, `1UVERSION Version 9.99`.
- **Nodes** (`2C`): the Tochnog node numbers as they are (gaps kept),
  coordinates in `%12.5e`; z = 0 in 2D.
- **Elements** (`3C`): the Tochnog element numbers; every element is
  written as its linear corner element: tria3/tria6 as type 7, quad4/quad9
  as 9, tet4/tet10 as 3, hex8/hex27 as 1, prism6/prism18 as 2, bar2,
  truss, beam and spring2 as 11. quad16 and other types are left out; a
  model without any written element gives no file. The element line holds
  the `element_group`.
- **Result blocks**: one per field and print, each with its own `1PSTEP`
  line (running block number in the file, print number of the control
  index, number of control indices that printed so far; `0 0` in separate
  files) and `100CL` line (time, number of nodes). Order:
  1. scalar dofs, 2. vector dofs, 3. matrix dofs (each in dof order);
  4. one scalar per `post_calcul` value;
  5. `BOUNDA_X`, `BOUNDA_Y` (and `BOUNDA_Z` in 3D) with `materi_velocity`:
     1 where that velocity (or displacement) component is prescribed;
  6. three `BOUNDA_D` blocks for `beam_rotation` x, y, z;
  7. `BOUNDA_D` of `condif_temperature`, 8. `BOUNDA_D` of
     `groundflow_pressure` (1 where prescribed);
  9. `BOUNDARY`: 1 on the mesh boundary;
  10. `FORCE_GR` with `force_gravity`: density times gravity, averaged
      over the elements of the node;
  11. `REACTION` with `materi_velocity`: the nodal right-hand side
      (`node_rhside`) where the velocity is prescribed, else 0.

Result names: the dof type without its first prefix, upper case, 8
characters (`VELOCITY`, `STRESS`, `PRESSURE`, `PLASTI_K`, `DAMAGE`), with
`DISP` (`materi_displacement`, `materi_velocity_integrated`), `TOSTRAIN`
(`materi_strain_total`) and `NDTEMP` (`condif_temperature`) as in
CalculiX. Components: vectors `V1 V2 V3` plus `ALL` (the magnitude),
matrices `S11 S22 S33 S12 S23 S13`, scalars the first two letters.

## Example

```
control_timestep                        20  0.001 0.04
control_print_frd                       20  -yes
```

Produces `<base>.frd`. Open it in CGX (`cgx -v <base>.frd`), FreeCAD or
prepomax. Tests `test-2026/control_print_frd_layout1` to `_layout7`: the
files are byte-equal to the Professional output of the same input (except
the date and time lines).

## Differences with the Professional version

- **Layout** (BACKLOG C27, closed 2026-11-25 by following the
  Professional). Before, the GNU wrote no boundary/reaction blocks, the
  names `VELO`, `SXX`, `EXX`, 3-component vectors and renumbered nodes.
- **`derivatives`** (DIVERGENCES C27-FRD, class D): the Professional
  writes one block per value AND derivative, and the vector and matrix
  derivative blocks hold the values of other dofs. The GNU writes the
  value block only.
- **Matrix columns** (C27-FRD): the Professional writes the columns xx
  yy zz xy **xz yz** under the labels 11 22 33 12 **23 13**, so in 3D the
  shear stresses `S23` and `S13` are swapped. The GNU writes the CalculiX
  order xx yy zz xy yz zx (test `test-2026/control_print_frd_matrix1`).
- **Element count and tria6** (C27-FRD): the Professional leaves quad9
  and prism18 out of the `3C` count while writing them, and writes a
  tria6 with 4 nodes (first corner repeated). The GNU counts every written
  element and writes the 3 corners.
- **Negative zero** (C27-FRD): written by the Professional as a
  13-character field; the GNU writes `0.00000e+00`.
- **Beam rotation in 2D**: the GNU has `rotz` only (written as the third
  component of `ROTATION`); the Professional has `rotx`, `roty`, `rotz`.
- **`BOUNDARY` of tet10 and prism18 meshes**: the GNU mesh boundary does
  not cover these elements yet (all 0); the Professional marks the
  boundary nodes.
