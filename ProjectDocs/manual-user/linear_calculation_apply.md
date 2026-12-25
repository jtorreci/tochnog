# linear_calculation_apply

Skips the nonlinearities of the input so that the calculation is linear.

**Status:** complete

## Description

`linear_calculation_apply -yes` rewrites the database into a linear calculation before the time steps start. It is useful for testing an input and for a first problem search: the printed `post_node_rhside_ratio` of a linear calculation is very small.

The rewrite is done once by `linear_calculation_apply_transform()` in `general.cc`, which `top()` calls at the start of the run. It has three parts:

- Substitutions by linear elasticity, per element group.
- Switching off the nonlinearity switches.
- Deleting the nonlinear records.

The substitutions per element group:

| Input record | Becomes |
|---|---|
| `group_materi_elasti_hardsoil` | `group_materi_elasti_young` with the first value, Eref_50; the Poisson ratio is kept |
| `group_materi_elasti_young_power` | `group_materi_elasti_young` with the first value |
| `group_materi_plasti_hypo_wolfersdorff` | `group_materi_elasti_young` with the second value, h_s, and `group_materi_elasti_poisson` 0.2 |
| `group_spring_stiffness_nonlinear` | `group_spring_stiffness` with the stiffness at strain 0, interpolated linearly in the table; outside the table the nearest end value is used |

The switches:

- `control_plasti_apply` is deleted and `plasti_apply` is set to `-no`. Through `plasti_apply -no` the plasticity of trusses, beam hinges and contact springs is switched off too; `group_spring_plasti` is kept (see [plasti_apply](plasti_apply.md)).
- `mesh` (`options_mesh`) is set to `-fixed_in_space` for every space dimension.
- Every `group_*_memory` record (an INTEGER record whose name starts with `group_` and ends with `_memory`) is set to `-total_linear` when `materi_displacement` is initialised, and to `-updated_linear` otherwise. A group without a memory record keeps its default.
- `contact_apply` is set to `-no`.

The deleted records:

- every record whose name starts with `group_materi_plasti_` or `group_interface_materi_plasti_`;
- every `dependency_item` and its `dependency_diagram` whose record is a `group_*` record and whose dependency is a dof; a dependency on `-time_current` is kept;
- `group_interface_gap`, `group_truss_rope`, every record whose name starts with `group_materi_damage`, `group_materi_failure`, `groundflow_seepage_` or `contact_`.

## Syntax

```
linear_calculation_apply switch
```

`switch` is `-yes` or `-no`. The default is `-no`.

`linear_calculation_apply` is an INTEGER record of one value, data class CONTROL, without an index; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` rewrites the database to a linear calculation; `-no` (default) leaves it unchanged. |

## Example

```tochnog
(
A Mohr-Coulomb block pushed down; the plasticity is skipped.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_plasti_mohr_coul 0 0.5 0.001 0.
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0. 0. 1. -0.01
plasti_apply -yes
control_plasti_apply 0 -yes
control_timestep 0 1. 1.
linear_calculation_apply -yes
end_data
```

The top of the block is pushed down by 0.01. The Mohr-Coulomb criterion yields at once, but `linear_calculation_apply -yes` has removed it: `sigyy` of the block is -10, the elastic value E times the strain. Without the record the block yields and the stresses are plastic.

## Notes

- The database is rewritten before the start version is stored, so the printed `.dbs` shows `plasti_apply -no`, `options_mesh -fixed_in_space`, `contact_apply -no` and without the deleted records.
- The GNU has no records `group_materi_elasti_polynomial`, `group_groundflow_nonsaturated`, `group_interface_materi_hardening` and `group_interface_materi_elasti_stiffness_tangential_diagram`; the corresponding items of the manual are therefore not applied.
- A `group_spring_stiffness_nonlinear` table whose strain 0 lies outside the given range keeps the stiffness of the nearest end value.

## Differences with the Professional version

- With `group_materi_plasti_hypo_wolffersdorff` the GNU takes the second value h_s as Young's modulus and 0.2 as Poisson ratio, as the manual says; the Professional takes the first value. Id: `LINCALC-WOLFF`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- With `contact_*` records the GNU deletes them all and adds `contact_apply -no`, as the manual says; the Professional adds `contact_apply -no` and keeps the other contact records. The contact is off in both. Id: `LINCALC-CONTACT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [plasti_apply](plasti_apply.md)
- [mesh](mesh.md)
- [dependency_item](dependency_item.md)
