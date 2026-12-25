# control_materi_plasti_hardsoil_gammap_initial

Adds an initial hardening contribution that places a hardening-soil material on its yield surface.

**Status:** complete

## Description

Use this control when the initial stress of a hardening-soil group has a deviatoric component. Without an
initial contribution, that stress can lie outside the yield surface and cause an immediate plastic return.
With `-yes`, the first step at the selected control index computes the contribution from the initial stress
and adds it to the hardening variable in later yield evaluations. The default is `-no`.

The value is stored as `element_intpnt_materi_plasti_hardsoil_gammap_initial`. The current implementation
stores one value per element.

## Syntax

```
control_materi_plasti_hardsoil_gammap_initial index switch
```

The record belongs in the data part. `index` selects the corresponding `control_timestep` index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index. It must match the timestep for which the initialization is requested. |
| `switch` | `-yes` computes the initial contribution once; `-no` leaves the hardening state unchanged. Default: `-no`. |

## Example

This oedometer model starts from zero stress, so the computed initial contribution is zero. The same input
form applies to a model with nonzero initial stresses.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_plasti_hardsoil_history
materi_stress
materi_strain_plasti_hardsoil
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated
group_materi_density 0 1.
group_materi_elasti_hardsoil 0 1000. 100. 0.3 0.5 3000. 100. 0.3
group_materi_plasti_hardsoil 0 0.523599 10. 0. 0.9
bounda_dof 0 -ra 1 2 -ra -vely
bounda_dof 1 -ra 1 3 -ra -velx
bounda_dof 2 -ra 3 4 -ra -vely
bounda_time 2 -0.001
control_materi_plasti_hardsoil_gammap_initial 0 -yes
control_timestep 0 0.05 0.2
control_timestep_iterations 0 8
end_data
```

Inspect `element_intpnt_materi_plasti_hardsoil_gammap_initial` to see the stored contribution.

## Notes

The formula uses the initial deviatoric stress and the hardening-soil moduli in `stress.cc` `set_stress()`;
`plasti.cc` `plasti_rule()` consumes the stored value. The control registration is in `db_records.cc`.

## Differences with the Professional version

None known.

## See also

- [group_materi_elasti_hardsoil](group_materi_elasti_hardsoil.md)
- [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md)
