# control_mesh_gid_batch

Writes a GiD batch meshing script and optionally runs GiD to generate a mesh.

**Status:** complete

## Description

The `mesh_gid_*` records describe geometry and meshing conditions for GiD. At the selected control index, this record writes `GidMeshBatch.bch`. With GiD available on `PATH`, Tochnog runs it in batch mode and copies the resulting mesh to `<index>.dat`, where `control_input` can read it.

## Syntax

```
control_mesh_gid_batch index switch
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the batch operation runs. It also determines the generated file name `<index>.dat`. |
| `switch` | `-yes` writes the batch file and attempts to run GiD; `-no` does nothing. There is no default. |

## Example

Write a GiD batch script for a unit square and request mesh generation.

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
mesh_gid_point_coord 1 0. 0.
mesh_gid_point_coord 2 1. 0.
mesh_gid_point_coord 3 0. 1.
mesh_gid_point_coord 4 1. 1.
mesh_gid_line_point 1 1 2
mesh_gid_line_point 2 2 4
mesh_gid_line_point 3 4 3
mesh_gid_line_point 4 3 1
mesh_gid_surface_line 1 1 2 3 4
mesh_gid_surface_element_group 1 1
mesh_gid_size 0.25
control_mesh_gid_batch 10 -yes
end_data
```

The working directory holds `GidMeshBatch.bch` while GiD runs; the file is removed after a successful run. When GiD is not on `PATH`, or when the mesh cannot be copied, the batch file is kept and a warning is printed. If GiD and the Tochnog GiD problem type are installed, the generated mesh is also copied to `10.dat`.

## Output

`GidMeshBatch.bch` is the GiD command script. A successful GiD run produces `mesh_gid.gid/mesh_gid.dat`, which Tochnog copies to `<index>.dat` before removing the temporary GiD files.

## Notes

Running GiD requires its executable on `PATH` and the Tochnog problem type in GiD. If `gid` is unavailable, Tochnog keeps the batch file, issues a warning, and continues. The record is defined in `db_records.cc`; `mesh_gid_batch()` in `mesh_gid.cc` implements it.

## Differences with the Professional version

- Warning, error, and exit-code behavior differs for invalid `mesh_gid_*` input and for a missing GiD executable: [MESH-GID-BATCH-ERRORS](../DIVERGENCES-PROFESSIONAL.md#mesh-gid-batch-errors).

## See also

- [mesh_gid](mesh_gid.md)
- [control_input](control_input.md)
