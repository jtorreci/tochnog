# group_materi_plasti_tension

Tension cut-off plasticity with a Rankine limit on the principal stresses.

**Status:** complete

## Description

`group_materi_plasti_tension` adds a tension cut-off to an element group with tensile strength
`sig_t` in stress units. The default criterion is a Rankine cut-off on every principal stress:
with `sigma_1`, `sigma_2` and `sigma_3` the principal stresses (tension positive),

```
f = max(sigma_1, sigma_2, sigma_3) - sig_t
```

Compression is unlimited and the three principal directions do not interact: a principal
stress at or below the limit produces no plastic strain. The flow is associated with the
principal stress or stresses that reach the limit. This is the usual tension cut-off of soil and
rock mechanics. It has no biaxial interaction, no compression limit and no softening; for
brittle or concrete-like behaviour use a damage model or combine it with another surface.

When two or three principal stresses reach the limit together, or the limit and a Mohr-Coulomb
or Drucker-Prager surface are active together, `stress.cc` `multi_surface_dir()` computes a
joint return to all active planes in the first plastic iteration. The result is the analytic
corner state for associated tension flow and does not depend on the step count for a
proportional path inside one corner. The joint return is not attempted with the norm criterion,
with a named viscoplastic law, or with `group_materi_elasti_lade`; if the returned state still
violates a plane, the update drops the joint return and restarts one surface at a time. A
principal stress below the limit under the Rankine criterion stays elastic.

The GNU extension `group_materi_plasti_tension_norm index -yes` selects the former norm
criterion instead:

```
f = sqrt( <sigma_1>^2 + <sigma_2>^2 + <sigma_3>^2 ) - sig_t
```

with `<x> = max(x, 0)`. The norm criterion has biaxial interaction and the flow follows every
positive principal stress; equal biaxial tension yields at `sig_t / sqrt(2)`. The default for
the norm record is `-no`, which keeps the Rankine criterion.

The tension record is ignored when `materi_plasti_tension_apply -no` or
`control_materi_plasti_tension_apply -no` is active; see
[materi_plasti_tension_apply](materi_plasti_tension_apply.md). On a wall marked by
[group_materi_plasti_bounda](group_materi_plasti_bounda.md) or
[group_materi_plasti_mpc](group_materi_plasti_mpc.md), the tensile strength is multiplied by the
wall factor in `plasti.cc` `plasti_rule()` and in `stress.cc` `multi_surface_dir()`.

## Syntax

```
group_materi_plasti_tension index sig_t
group_materi_plasti_tension_norm index -yes|-no
```

The initialization part must contain `materi_stress` and `materi_strain_plasti` (`check.cc`
`check()`). `group_materi_plasti_tension_norm` requires `group_materi_plasti_tension` for the
same group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `sig_t` | Tensile strength in stress units. Choose units in which the strength is well above `1e-6`. |
| `-yes` | Select the norm criterion with biaxial interaction (GNU extension). |
| `-no` | Select the Rankine criterion; default. |

## Example

First example: equal biaxial stretch of a plane-strain quad4 with `E = 2`, `poisson = 0`,
tensile strength `1` and one time step of strain `1`. The Rankine cut-off caps both in-plane
principal stresses at `1` and gives `eppxx = eppyy = 0.5`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 -velx -vely
bounda_time 0 0.
bounda_dof 1 2 -vely
bounda_dof 2 3 -velx
bounda_dof 3 2 -velx
bounda_time 3 1.
bounda_dof 4 4 -velx
bounda_time 4 1.
bounda_dof 5 3 -vely
bounda_time 5 1.
bounda_dof 6 4 -vely
bounda_time 6 1.
bounda_time 1 0.
bounda_time 2 0.
group_type 0 -materi
group_materi_elasti_young 0 2.0
group_materi_memory 0 -total_linear
group_materi_plasti_tension 0 1.
control_timestep 0 1. 1.
target_item 0 -node_dof 4 -sigxx
target_value 0 1. 1.e-6
target_item 1 -node_dof 4 -sigyy
target_value 1 1. 1.e-6
target_item 2 -node_dof 4 -eppxx
target_value 2 0.5 1.e-6
target_item 3 -node_dof 4 -eppyy
target_value 3 0.5 1.e-6
end_data
```

Second example: the same stretch with `group_materi_plasti_tension_norm 0 -yes`. The norm
criterion yields at `1 / sqrt(2)` and gives `sigxx = sigyy = 0.7071068` and
`eppxx = eppyy = 0.6464466`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
bounda_dof 0 1 -velx -vely
bounda_time 0 0.
bounda_dof 1 2 -vely
bounda_dof 2 3 -velx
bounda_dof 3 2 -velx
bounda_time 3 1.
bounda_dof 4 4 -velx
bounda_time 4 1.
bounda_dof 5 3 -vely
bounda_time 5 1.
bounda_dof 6 4 -vely
bounda_time 6 1.
bounda_time 1 0.
bounda_time 2 0.
group_type 0 -materi
group_materi_elasti_young 0 2.0
group_materi_memory 0 -total_linear
group_materi_plasti_tension 0 1.
group_materi_plasti_tension_norm 0 -yes
control_timestep 0 1. 1.
target_item 0 -node_dof 4 -sigxx
target_value 0 0.7071068 1.e-5
target_item 1 -node_dof 4 -sigyy
target_value 1 0.7071068 1.e-5
target_item 2 -node_dof 4 -eppxx
target_value 2 0.6464466 1.e-5
target_item 3 -node_dof 4 -eppyy
target_value 3 0.6464466 1.e-5
end_data
```

## Output

The plastic strain is stored in `materi_strain_plasti`. With
[materi_strain_plasti_tension](materi_strain_plasti_tension.md) declared, the part of the plastic
strain produced by the tension law is stored in its own dof as well.

## Notes

- `db_records.cc` `db_records_initialize()` defines `group_materi_plasti_tension` as one
  `DOUBLE_PRECISION` value and `group_materi_plasti_tension_norm` as one `INTEGER` value; the
  norm record requires the tension record. `plasti.cc` `plasti_rule()` reads the strength,
  applies the wall factor, computes the Rankine or norm value and uses the same value for yield
  and flow. `stress.cc` `plasti_f_tolerance()` gives the tension law a yield tolerance of
  `max(1e-6, 1e-9 |sig|)`; below `1e-6` in the calculation units nothing is cut.
- `stress.cc` `multi_surface_dir()` uses the helpers `mohr_coul_law_data()` and
  `mohr_coul_principal()`; `plasti.cc` `yield_principal_stresses()` computes the principal
  stresses with a Jacobi rotation near equal values. The joint return handles sets of one, two
  and three active planes of the Rankine tension law, of Mohr-Coulomb (classic and
  hardening-softening) and of a Drucker-Prager cone in the same group, and skips the norm
  criterion and named viscoplasticity.
- With [group_materi_elasti_lade](group_materi_elasti_lade.md) the joint return is skipped. At
  a corner with two or three principal stresses at the limit the result can then depend on
  round-off and on the number of time steps; an integration point left off the yield surface
  prints the plastic-iteration warning at the end of the run and its result is unreliable. This
  is a known limitation, also for the reference Professional binary.
- When a group has several plasticity records (for example `_tension` and `_vonmises`), the
  stress update returns first to the surface with the largest yield value, evaluates all
  surfaces again and restarts while any is violated. The final state is admissible for every
  surface but is not always the closest-point multi-surface projection.
- The stiffness used by the joint return is condensed for `group_materi_membrane -yes` and
  includes the volumetric term of `group_materi_elasti_compressibility`; the joint return also
  applies in those cases.
- Validation inputs: `group_materi_plasti_tension_rankine1.dat`, `_rankine2.dat`,
  `group_materi_plasti_tension_norm1.dat`, `_norm2.dat`, `_vonmises1.dat`, `_small_stress1.dat`,
  `tension_corner_biaxial1.dat`, `tension_corner_mohr_coul1.dat` to `_3.dat`,
  `tension_corner_mohr_coul_hs1.dat`, `tension_corner_scale1.dat`, `tension_corner_lade1.dat`,
  `materi_plasti_tension_apply1.dat`, `_apply2.dat` and
  `control_materi_plasti_tension_apply_yield1.dat` in `validation-suite/test-2026/`.

## Differences with the Professional version

- [Joint return at a tension corner](../DIVERGENCES-PROFESSIONAL.md): this program returns to
  all active principal-stress planes at once, with the analytic corner state; the reference
  Professional binary returns to one plane at a time, which can end far from the analytic state
  and depends on the number of steps.
- [Tension corner with Lade elasticity](../DIVERGENCES-PROFESSIONAL.md): both programs can
  leave the admissible region at a corner; this program skips the joint return with Lade
  elasticity and the result is a known limitation.
- [Norm criterion as a GNU extension](../DIVERGENCES-PROFESSIONAL.md):
  `group_materi_plasti_tension_norm -yes` selects the former GNU norm criterion; the reference
  Professional binary stops with `I do not know : group_materi_plasti_tension_norm`.
- [Viscoplastic return with two surfaces in one group](../DIVERGENCES-PROFESSIONAL.md): with
  `group_materi_plasti_visco_power` and two plastic laws in one group this program returns
  along the most violated surface; the reference Professional binary differs.

## See also

- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_mohr_coul_hardening_softening](group_materi_plasti_mohr_coul_hardening_softening.md)
- [group_materi_plasti_druckprag](group_materi_plasti_druckprag.md)
- [materi_plasti_tension_apply](materi_plasti_tension_apply.md)
- [materi_strain_plasti_tension](materi_strain_plasti_tension.md)
- [group_materi_plasti_visco_power](group_materi_plasti_visco_power.md)
- [group_materi_elasti_lade](group_materi_elasti_lade.md)
- [group_materi_membrane](group_materi_membrane.md)

## History

The Rankine criterion became the default in November 2026 and the former norm criterion is
available with `_norm -yes`; the joint corner return was added in December 2026.
