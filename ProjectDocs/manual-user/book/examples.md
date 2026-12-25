# Worked examples

Worked examples taken from the input set distributed with the GNU Tochnog
manual. Each example has its own page with the model, the input explained
in parts, the complete input, what to inspect in the output and the result
of a run with the current program.

## Available inputs

There are 22 inputs in the 2014 GNU example set: examples 1 to 12, 14 to
20 and 22 to 24. There is no input for example 13 or for example 21. The
GNU manual describes example 13 (an embedded tendon with local mesh
refinement) in its chapter 4 but distributes no input file for it, and it
has no section for example 21. The inputs are the files `examp1.dat` to
`examp24.dat` of the `test` directory distributed with the GNU Tochnog 3.0
release (2014); they are not part of the validation suite of this
repository.

All 22 documented inputs run to completion. Four original inputs (4,
15, 16 and 20) carry target records that the current program meets. In
thirteen original inputs (1, 2, 3, 5, 6, 8, 10, 11, 12, 14, 17, 18 and
19) the target is not met; their pages state the expected value, the
tolerance and the actual value, and show the two original target lines.
The executable block on those pages omits only the two target records, so
the calculation is unchanged. Example 22 no longer reaches its time
stepping and is shown as a shortened variant without the time stepping and
the target records.

## How to read a page

Each page has the same parts:

- **Problem** and **Model**: the geometry, mesh, materials, physics, loads
  and constraints.
- **Input explained**: how the records of the input work together.
- **Complete input**: the whole input in one `tochnog` block that runs as
  it is.
- **What to inspect in the output**: the files the run writes and the
  values they hold.
- **Current result**: what the current program produces, including any
  difference from the GNU manual text.

Keyword records are linked to the reference part of this manual when a page
exists. Where no reference page exists, the record name is set in code font.
The overall input layout, the index and range conventions and the terms
used here are described in [Input file](../input_file.md),
[Conventions](../conventions.md) and [Glossary](../glossary.md); a first
complete model is in [Tutorial: elastic block](../tutorial_elastic_block.md).

## Fluid flow, transport and the wave equation

| Example | Topic | What it shows |
|---|---|---|
| [Example 1](example_01.md) | Backward-facing step | Creeping flow with a parabolic inlet profile and `geometry_bounda_factor`; the post point behind the step checks the recirculation velocity. |
| [Example 4](example_04.md) | Two-dimensional convection and diffusion | Heat convection and conduction on four distorted quadrilaterals; the boundary-layer value at a node meets its target. |
| [Example 11](example_11.md) | Propagation of a disturbance in the wave equation | One-dimensional `wave_scalar` / `wave_fscalar` problem with a prescribed flux at the right end and a post point at x = 0.55. |

## Heat conduction and thermomechanics

| Example | Topic | What it shows |
|---|---|---|
| [Example 8](example_08.md) | Residual remeshing near a heat spot | `control_mesh_remesh` moves interior nodes along the residue gradient while the temperature in the middle is held at 1. |
| [Example 12](example_12.md) | Contact frictional heat generation | Contact with friction between a block and a wall, with `contact_heatgeneration` feeding the temperature equation. |
| [Example 18](example_18.md) | Thermally induced stresses in a plate | Coupled `condif_temperature` and `materi_stress` with linear expansion, convection on three edges and plane stress. |
| [Example 20](example_20.md) | Three-dimensional local mesh refinement near a heat source | A sphere-guided HEX8 mesh split into tetrahedra and refined locally by the temperature residue. |

## Porous material and soils

| Example | Topic | What it shows |
|---|---|---|
| [Example 2](example_02.md) | Confined compression of fluid filled porous material | One-dimensional coupled solid and `groundflow_pressure` bar with a prescribed load and pressure history. |
| [Example 16](example_16.md) | Bearing capacity of a foundation | Half-domain Mohr-Coulomb plasticity with a prescribed downward velocity; the line average of `sigyy` meets its target. |
| [Example 22](example_22.md) | Constant volume cylindrical compression with Modified Cam Clay | Axisymmetric single-element undrained test; the original input stops with a Cam Clay error and is shown shortened. |

## Elastoplasticity and metal forming

| Example | Topic | What it shows |
|---|---|---|
| [Example 3](example_03.md) | Plasticity in plate with circular hole | von Mises plasticity with hardening on a quarter plate; the summed vertical reaction on the stretched edge is checked. |
| [Example 5](example_05.md) | Inverse modeling of indenter test | `inverse_iterations` adjust the Young's modulus until the post point displacement reaches the measured value. |
| [Example 10](example_10.md) | Shear of low-tension material (cracking) | `group_materi_plasti_tension` with a tension limit; principal stresses and plastic strain are computed on triangles. |
| [Example 14](example_14.md) | Continuous metal forming | Eulerian forming with a slip line, von Mises plasticity and virgin material entering at the left edge. |
| [Example 17](example_17.md) | Hertz contact | Quarter circle pressed onto a rigid contact line; the vertical stress at the contact point is checked. |
| [Example 19](example_19.md) | Nonlocal plasticity in softening bar | Tension softening with a viscoplastic power law, a nonlocal yield rule and a weak spot at the right end. |

## Impact, large deformation and remeshing

| Example | Topic | What it shows |
|---|---|---|
| [Example 6](example_06.md) | Impact of metal plate, local mesh refinement | Plate with an initial velocity against a rigid disk, residue-driven local refinement and a restart cycle. |
| [Example 9](example_09.md) | 2D impact of metal plate, rebuilding the mesh | Plate against a rigid sphere with `control_mesh_new_mesh` in every repeat cycle. |
| [Example 23](example_23.md) | Automatic local mesh refinement near a shear band | Specimen with a corner hole, Drucker-Prager plasticity, local refinement by plastic strain and an automatic restart. |
| [Example 24](example_24.md) | 3D impact of metal plate, rebuilding the mesh | The three-dimensional version of example 9 with `tet4` elements and `control_mesh_new_mesh`. |

## Mesh generation and geometry

| Example | Topic | What it shows |
|---|---|---|
| [Example 7](example_07.md) | Global mesh refinement over polynomial domain | A mesh-only model refined four times with new nodes placed on the two polynomials and the two vertical lines. |
| [Example 15](example_15.md) | Generation of two holes in a 2D mesh | A quad mesh refined four times, split into triangles and reduced by deleting two circular holes. |

## Sources

- GNU manual, chapter 4 ("Examples"), for the problem descriptions of
  examples 1 to 20, 22, 23 and 24.
- The example input set distributed with the GNU Tochnog 3.0 release (2014),
  for the 22 inputs.
- The program behaviour and result values reported on the example pages
  come from runs of the documented inputs with the current binary.
