# materi_damage_effective_stress

The stress of a model with `materi_damage` is the damaged stress `(1 - d) * sigma_effective`.

**Status:** complete

## Description

With a damage model the stress dofs (`materi_stress`) hold the damaged stress:
the constitutive law acts on the undamaged, or effective, stress, and the
damaged stress is derived from it after every update:

    sigma_damaged = (1 - d) * sigma_effective

The effective stress is kept as a per-integration-point state of the material
and evolves with the ordinary law of the group (elastic, plastic, viscous).
The input of a model does not change: this page describes the meaning of the
stress that `materi_damage` produces. There is no keyword and no record for
the effective stress; the state is internal.

The consequences for a calculation:

- At constant strain the damaged stress stays constant: the damage does not
  accumulate over the time steps.
- The yield test of a plasticity law combined with damage acts on the damaged
  stress.
- A step with `materi_damage_apply -no` or `control_materi_damage_apply index
  -no` ignores the damage data: `dam` keeps its value and the stress increment
  of that step is added without the `(1 - d)` factor.

## Syntax

The entry takes no input of its own. A model that shows the behaviour
declares the stress, elastic strain, total strain and damage dofs, and gives
a damage record of the group:

```
materi_stress
materi_damage
materi_strain_elasti
materi_strain_total
end_initia
...
group_materi_damage_mazars 0  2.6e-4 1. 15000. 1.2 649. 1.05
```

## Parameters

| Record | Meaning |
|---|---|
| `materi_stress` | Stores the damaged stress (`sigxx` ... `sigzz`) in the `node_dof` records. |
| `materi_damage` | Stores the damage variable `dam`, clamped to the range 0 to 1. |
| `group_materi_damage_mazars` | Mazars damage law of the group; it derives the damaged stress from the effective stress. |
| `materi_damage_apply`, `control_materi_damage_apply` | Switch that ignores the damage data in the selected time steps. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_elasti
materi_strain_total
materi_stress
materi_damage
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_damage_mazars 0  2.6e-4 1. 15000. 1.2 649. 1.05
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.e-3
control_timestep 0  0.1 0.5
target_item 0 -node_dof 2 -dam
target_value 0 0.972676 1.e-5
target_item 1 -node_dof 2 -sigxx
target_value 1 2.73237e-5 1.e-9
end_data
```

The bar is stretched to a total strain of 5e-4 in five steps with E = 2.0.
`dam` reaches 0.972676 and `sigxx` is `(1 - 0.972676) * 2.0 * 5e-4`, that is
2.73237e-5. The elastic strain `epexx` is still 5e-4: the damage scales the
stress, not the strains. Look at the two targets of node 2.

## Output

The damaged stress in the `sig*` dofs and the damage in `dam`. The effective
stress is an internal state and is not written to the database.

## Notes

- Results of runs made before the effective stress was kept as a state must
  be recomputed. The earlier code multiplied the stress of the previous step
  by `(1 - d)` again at every step, so the damage compounded, a constant
  strain made the stress decay towards zero and the stress came out far too
  low (for the bar of the damage tests 1436.83 instead of 85598.32), while
  `dam` itself was correct.
- A restart from a printed database starts from the damaged stress dofs, so
  the first step after a restart behaves like the first step of a run.
- A model with damage evaluates the stress on the integration-point state
  instead of on the nodal stress dofs; in a non-uniform mesh the stress
  history is therefore not smoothed through the nodes. Homogeneous
  single-element models are not affected.
- Direct stress cut-offs (`materi_direct_full_mc`, `materi_direct_cutoff`,
  `materi_compression_cutoff`) act on the damaged stress.
- The triaxiality factor of the Mazars law is built from the xx, xy and xz
  stress components in both programs; it is not objective, so a compressive
  xx stress combined with xy or xz shear gives an orientation-dependent `dam`.

## Differences with the Professional version

- **Mazars equivalent strain** (`C7`, class A, deliberate divergence): the GNU
  uses `eps_eq = sqrt(sum <eps_i>+^2)` over the positive principal strains,
  as the theory states. The Professional program accumulates the positive
  principal strains in ascending order as `s = 2 s + eps^2`. The two agree
  when one principal strain is positive and differ when two or three are
  positive, also through a von Mises + damage path. Index and measurements:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## History

- The effective stress state was introduced to remove the compounding damage
  defect of the 2014 source, fixed on 2026-09-29; the divergence `C7` was
  decided by the project owner on 2026-10-12 (BACKLOG C7).
