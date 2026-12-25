# dof_element_dof

Print-only record that states, for every dof, whether the program keeps it in the element integration points or on the nodes.

**Status:** complete

## Description

`dof_element_dof` states the default classification of every dof. A value `-yes` means that the dof is stored
by the element in its integration points (the state that the material update remembers, see
[element_intpnt_dof](element_intpnt_dof.md)); `-no` means that the dof is a continuous nodal field.

The record is written to the database by `input()` in `input.cc` when the input has been read. A
`dof_element_dof` record given in the input is parsed and stored when its value count matches `nuknwn`, the
number of dofs, and is then overwritten by the values that `input()` computes from the dof types; the record is
print-only for printing and is not rejected as input. Look at its line in the printed database, for example
with `echo -yes`.

Use it to find out which values of the `element_intpnt_dof` and [element_dof](element_dof.md) records carry an
independent element state and which are recovered or interpolated from the nodes.

The dofs marked `-yes` are the integration-point states of the material update:

- the stresses `materi_stress` and the strains `materi_strain_elasti`, `materi_strain_plasti`,
  `materi_strain_total`, `materi_strain_intergranular`, `materi_strain_isa_c` and `materi_strain_isa_eacc`;
- the history variables `materi_history_variables`, `materi_plasti_camclay_history`,
  `materi_plasti_hypo_history` and
  `materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history`;
- `materi_plasti_kappa`, `materi_plasti_kappa_shear`, `materi_plasti_cap1_history`,
  `materi_plasti_hardsoil_history`, `materi_damage`, `materi_plasti_rho` and `materi_maxwell_stress`;
- the softening variables `materi_plasti_softvar_local` and `materi_plasti_softvar_nonlocal`;
- `materi_plasti_f` and `materi_work`.

Every other dof is `-no`: the velocities, the displacements, the temperature, the pressures, the void fraction,
the groundflow velocity and saturation, and the beam rotation.

The classification is taken from the dof type, so the derivative dofs that `derivatives` adds receive the value
of their base unknown. The record shows the default classification of the dofs: `global_element_dof_apply -no`
does not change it.

## Syntax

```
dof_element_dof dof_0 dof_1 ...
```

The record has one value per dof in `dof_label` order, so its length is the number of dofs including the
derivative dofs. It has no index. The record is defined as `DOF_ELEMENT_DOF` in `db_records_initialize()` in
`db_records.cc` (INTEGER, one value per dof, no index, print only). The routine `input()` in `input.cc`
computes the values from the dof types, overwrites any input record and stores it; `print_gmsh()` in
`print_gm.cc` reads it.

## Parameters

| Parameter | Meaning |
|---|---|
| `dof_i` | `-yes` when dof `i` is by default stored in the element integration points; `-no` when it is a continuous nodal field. Computed and written by the program; a value given in the input is overwritten. |

## Example

```tochnog
(
One quad4 with velocity, displacement, total strain, stress, kappa and
temperature. The printed database gives one dof_element_dof value per
dof of dof_label.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
materi_plasti_kappa
condif_temperature
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi -condif
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
bounda_dof 0 1 -velx -vely -temp
bounda_dof 2 2 -velx -vely
bounda_dof 3 3 -velx -vely -temp
bounda_dof 1 4 -velx
bounda_time 1 0.01
bounda_dof 4 2 -temp
bounda_time 4 10.
control_timestep 0 1. 1.
end_data
```

The printed `dof_element_dof` line has `-no` for `-velx`, `-vely`, `-disx`, `-disy` and `-temp`, and `-yes` for
`-eptxx` and the other total strains, for `-sigxx` and the other stresses, and for `-kap`.

## Output

The record appears in the printed database as one `dof_element_dof` line with the values in `dof_label` order.

## Notes

- The value list is fixed in `input()` in `input.cc`; the comparison uses the dof type.
- With `derivatives` the record is longer: every derivative dof also receives a value.

## Differences with the Professional version

- `materi_void_fraction` is `-no` in the GNU, which evolves the void fraction at the nodes. The Professional
  marks it `-yes`. The GNU keeps the start value of the void fraction and the Professional loses it. Id:
  `VOID-START-LOST`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [element_intpnt_dof](element_intpnt_dof.md)
- [element_dof](element_dof.md)
- [global_element_dof_apply](global_element_dof_apply.md)

## History

- `materi_plasti_f` and `materi_work` became `-yes` as in the Professional and are now remembered in the
  integration points and recovered to the nodes (`DOF-ELEMENT-DOF-SET`, 2026-11-25); their results changed
  slightly for models with a nonlocal yield function.
