# control_mesh_macro_concentrate

Stores the mesh fineness concentration factors of a `-rectangle` macro. The record is accepted and kept, but it does not change the generated mesh.

**Status:** partial: the record is parsed and stored; no mesh generator reads it yet.

## Description

`control_mesh_macro_concentrate` attaches four real factors to a control index that carries a `control_mesh_macro` `-rectangle` record. The record is meant for a rectangle mesh whose element size varies along the two in-plane directions, with two factors per direction (one at the beginning and one at the end of the direction).

This program only stores the values. The input parser keeps the four numbers in the database, and neither the macro generator nor any mesh routine reads them, so `control_mesh_macro` produces the same uniform rectangle mesh with or without the record. The record exists so that inputs written for the Professional program, which carry it, are read without an input error. Graded rectangle meshes are pending.

## Syntax

```
control_mesh_macro_concentrate index factor_1 factor_2 factor_3 factor_4
```

The record has four real values after the control index and no other values (`db_records.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the `control_mesh_macro` record the factors belong to. |
| `factor_1`, `factor_2`, `factor_3`, `factor_4` | Four real numbers. They are stored as given; this program does not interpret them and applies no range check. |

The record is absent unless the input gives it, and no routine supplies a default for the four values.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
control_mesh_macro 11 -rectangle 0 3 3
control_mesh_macro_parameters 11 1. 1. 2. 2.
control_mesh_macro_concentrate 11 1. 7. 1. 1.
end_data
```

The run ends normally and the macro generates the same four equally spaced `-quad4` elements as it does without the concentration record.

## Notes

- `db_records.cc` declares the record as a fixed-length record of four real values in the control class.
- `macro()` in `macro.cc` builds every `-rectangle` mesh and does not query the record; no other routine reads it either.
- The four values stay in the database, so a later print of the database shows them unchanged.

## Differences with the Professional version

None known.

## See also

- [control_mesh_macro](control_mesh_macro.md)

## History

The record was registered as parse-only on 2026-09-04 (KEYWORDS BATCH C, convergence tracking list); the graded macro generation is pending.
