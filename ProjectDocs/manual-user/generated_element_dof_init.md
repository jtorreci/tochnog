# generated_element_dof_init

The mesh generators store a zero-filled state template in every element they create.

**Status:** complete

## Description

Elements created by the mesh generators start with their integration-point state filled with zeros. The
generators are `control_mesh_generate_contactspring`, `control_mesh_generate_spring1` and
`control_mesh_generate_spring2`, `control_mesh_generate_truss`, `control_mesh_generate_trussbeam`,
`control_mesh_generate_interface` and `control_mesh_interface_triangle`. Each new element gets an
[element_intpnt_dof](element_intpnt_dof.md) record of zeros, in the same way as an element copied by
`create_element()` in `create.cc`.

The template buffer is zeroed with `array_set()` in `generate_spring()`, `generate_beam_truss()`,
`generate_interface()` and `generate_interface_triangle()` in `generate.cc`. Without that step the buffer came
from an uninitialised allocation and the printed `element_intpnt_dof` of a generated element held run-dependent
tiny values such as `6.9e-310`.

The calculation never read those positions, so the results were unchanged, but the printed database changed
from run to run. With the zero template the printed database of a model with generated elements is the same on
every run, so regression comparisons work. No input change is needed.

The per-element [element_dof](element_dof.md) record, which is derived from the integration-point state in
`element_dof_nodal_set()` in `miscel.cc`, is deterministic for the same reason.

## Syntax

None. The behaviour applies to every element that a mesh generator creates; there is no keyword and no record
to give.

## Parameters

None.

## Example

```tochnog
(
Three quad4 elements with a geometry line. control_mesh_generate_truss
creates three truss elements along the line. In the printed database
their element_intpnt_dof records hold zeros.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 3. 0.
node 5 0. 1.
node 6 1. 1.
node 7 2. 1.
node 8 3. 1.
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
geometry_point 1 0. 0. 0.01
geometry_point 2 3. 0. 0.01
geometry_point 3 2. 1. 0.01
geometry_set 1 -geometry_point 1 -geometry_point 2
geometry_set 2 -geometry_point 1 -geometry_point 2 -geometry_point 3
geometry_line 1 0. 0. 3. 0. 0.01
control_mesh_generate_truss 10 5 -geometry_line 1
end_data
```

The run exits normally. In the printed database, the `element_intpnt_dof` lines of the generated truss
elements 4, 5 and 6 are all zero, and two runs give the same file.

## Output

The printed database (`.dbs`) holds an `element_intpnt_dof` line of zeros for each generated element.

## Notes

- The generators write the same zero template as the other element records: `ELEMENT`, `ELEMENT_GROUP`,
  `ELEMENT_MACRO_GENERATE`, `ELEMENT_INTPNT_DOF` and `ELEMENT_DOF_INITIALISED`.
- The state of a generated element starts at zero, like the state of any element created by
  `create_element()` in `create.cc`.
- The four generator routines are in `generate.cc` and are called from `top.cc` at the control index of the
  generator record.

## Differences with the Professional version

No known differences.

## See also

- [element_intpnt_dof](element_intpnt_dof.md)
- [element_dof](element_dof.md)
- [control_mesh_generate_truss](control_mesh_generate_truss.md)
- [control_mesh_generate_interface](control_mesh_generate_interface.md)

## History

- The zero template replaced an uninitialised buffer in `generate.cc` (`F0 T4`, 2026-10-05). At that time the
  template was stored as the `element_dof` record; since the split into `element_intpnt_dof` and `element_dof`
  (`F5 T2 V5`, 2026-11-03) it is the `element_intpnt_dof` record.
