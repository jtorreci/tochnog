# group_materi_elasti_hardsoil

Elastic branch of the Hardening-Soil model: stress-dependent Young modulus on first loading and on
unloading/reloading.

**Status:** complete

## Description

`group_materi_elasti_hardsoil` gives the elastic stiffness of the Hardening-Soil model. The Young
modulus follows a power law of the minor principal compressive stress (`sig3` in the compression
positive convention of the model), and two parameter sets are kept: `Eref_50`, `nu50` for first
loading and `Eref_ur`, `nuur` for unloading and reloading:

```
E50 = Eref_50 * ((sig3 + c cot(phi)) / (sigmaref_50 + c cot(phi)))^m
Eur = Eref_ur * ((sig3 + c cot(phi)) / (sigmaref_ur + c cot(phi)))^m
```

The stresses in this program are tension positive, so the minor compressive stress `sig3` is the
least compressive one, which is the largest algebraic eigenvalue of the stress tensor; the code
forms the base in the same way from that eigenvalue and the cohesion term. The cohesion `c` and the
friction angle `phi` of `c cot(phi)` come from
[group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md); if that record is absent, `c = 0`
is assumed and `cot(phi)` is not evaluated. If the base is not positive, or if `m = 0`, the modulus
is the reference value `Eref_50` or `Eref_ur`.

The loading/unloading decision uses the maximum pressure history of
[materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md), the `hshis` dof, which holds
the running maximum of `|p|` with `p = -(sig11+sig22+sig33)/3`. At the start of the step the history
maximum is read from that dof. The step pressure is estimated as `p_est = p_start + dp`, with `dp`
the elastic pressure increment of the step evaluated with the first-loading stiffness `E50`. The
material is on unloading/reloading (`Eur`, `nuur`) when both `p_est` and the pressure of the current
global iterate are more than 0.1 % below the history maximum, or when the pressure at the step start
is already more than 0.1 % below the maximum and `p_est` stays below it; otherwise it is on first
loading (`E50`, `nu50`). The `hshis` dof is raised at the end of the step to the `|p|` of the
returned stress.

When `group_materi_elasti_k0` exists and `control_materi_elasti_k0` is `-yes` for the control index
of the step, the K0 Poisson ratio `K0/(1+K0)` replaces both `nu50` and `nuur`; see
[group_materi_elasti_k0](group_materi_elasti_k0.md).

## Syntax

```
group_materi_elasti_hardsoil index Eref_50 sigmaref_50 nu50 m Eref_ur sigmaref_ur nuur
```

One record per element group with seven floating-point values. The record replaces the Young
modulus of the group; it does not add to `group_materi_elasti_young`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `Eref_50` | Reference secant stiffness for first loading at `sigmaref_50`; must be positive. |
| `sigmaref_50` | Reference confining stress for `Eref_50`. |
| `nu50` | Poisson ratio on first loading. |
| `m` | Stress exponent of the power law. |
| `Eref_ur` | Reference stiffness for unloading/reloading at `sigmaref_ur`; must be positive. |
| `sigmaref_ur` | Reference confining stress for `Eref_ur`. |
| `nuur` | Poisson ratio on unloading/reloading. |

The record has no default values. A non-positive `Eref_50` or `Eref_ur`, or a non-positive base
`sigmaref_50 + c cot(phi)` or `sigmaref_ur + c cot(phi)`, stops the run with a data error.

## Example

Four loading steps followed by two unloading steps of a laterally confined element with `m = 0`,
`E50 = 1000` and `Eur = 3000` (three times the first-loading modulus). The `hshis` history keeps the
peak pressure `0.3333`, and the unloading branch with `Eur` recovers to `sigyy = +0.2692`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_stress
materi_plasti_hardsoil_history
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 0 100 0
bounda_time 3 -0.002 -0.002 -0.002 -0.002 -0.002 0.002 0.002
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 2 4 -ra -velx
bounda_unknown 2 -ra 1 2 -ra -vely
bounda_unknown 3 -ra 3 4 -ra -vely
bounda_time_increment 3 0.05
control_timestep 0 0.05 0.2
control_timestep 1 0.05 0.1
control_timestep_iterations 0 8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_density 0 1
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_hardsoil 0 1000 100 0.3 0 3000 100 0.3
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigyy
target_value 1 0.2692 0.05
target_item 2 -post_point_dof 1 -hshis
target_value 2 0.3333 0.005
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the seven-value record. `check.cc` `check()`
  requires `materi_stress`, `materi_velocity` and `materi_plasti_hardsoil_history`.
- `stress.cc` `set_stress()` reads the record, finds the largest algebraic eigenvalue of the stress
  with `math.cc` `matrix_eigenvalues()`, builds `E50`/`Eur` and selects the loading branch; the
  matrix is then built with `elasti.cc` `C_matrix()`. The elastic block clears `C` and `Cmem` first,
  so this law is the Young modulus of the group.
- `plasti.cc` `plasti_rule()` uses the same base for the yield surface of the hardening-soil law and
  reads `phi` and `c` from `group_materi_plasti_hardsoil`.
- The 0.1 % band of the switch keeps a loading step with plastic dilatancy on `E50`; a very small
  unloading step can stay on `E50` until the pressure has dropped 0.1 % below the maximum.

## Differences with the Professional version

- [Hardening-soil stiffness base](../DIVERGENCES-PROFESSIONAL.md): this program sets `E50` and `Eur`
  from the confining stress `sig3 + c cot(phi)`, as the model defines them (triaxial compression
  with `m = 0.5` gives `q = 30.00` and `60.00`, the analytic values). The Professional behaves as if
  the base were the axial stress `sig1` (`q = 32.49` and `69.51`). With `m = 0` both agree.
- [Hardening-soil unloading switch in plastic loading](../DIVERGENCES-PROFESSIONAL.md): this
  program keeps `E50` on a point that is on its virgin loading path at the start of the step and
  takes `Eur` only after `|p|` has dropped 1e-3 below the history (`q = 24.749` with 1000 steps,
  analytic `24.756`). The Professional takes `Eur` in loading steps, and its `q` varies irregularly
  with the step size (`29.98`, `26.35`, `25.42` and `28.06` for 5, 20, 200 and 1000 steps).
- [Hardening-soil switch when the pressure stays at its maximum](../DIVERGENCES-PROFESSIONAL.md):
  the comparison uses a 1e-10 relative tolerance, so isochoric loading stays on `E50`
  (`sigxx = -92.3077`, analytic). The Professional switches to `Eur` on round-off
  (`sigxx = -88.469` with 1000 steps).
- [Hardening-soil strength beyond the tensile apex](../DIVERGENCES-PROFESSIONAL.md): when the base
  `-sig3 + c cot(phi)` is not positive, this program uses `E = Eref` and the hardening-soil law has
  no yield surface (use a tension cut-off there). The Professional yields erratically or diverges in
  that state.

## See also

- [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md)
- [materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md)
- [group_materi_elasti_k0](group_materi_elasti_k0.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)

## History

Earlier versions compared the pressure estimate with the history without the 0.1 % band and without
the iterate check, and updated the history from an estimate of an iterate; a non-converged loading
step could then take `Eur` and the result varied irregularly with the step size. The history is now
an integration-point state raised from the returned stress.
