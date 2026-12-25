# nonlocal

Averaging radius of the nonlocal plasticity, and the plasticity law it applies to.

**Status:** complete

## Description

`nonlocal` sets the radius over which the yield function of a plasticity law is averaged with its neighbours. The
averaged value replaces the local yield function in the plastic return, which regularizes softening: a material
point that softens spreads the loss of strength over its neighbourhood instead of localizing in one element.

The keyword is the short spelling of `options_nonlocal`, which is the same record. Two averaging forms exist:

- the nodal form, selected by `materi_plasti_f_nonlocal`: the averaged yield value of a node is the weighted mean
  of the yield values of all nodes within the radius;
- the integration-point form, selected by `materi_plasti_softvar_nonlocal` with `options_nonlocal_softvar`: the
  mean is taken over the integration points within the radius.

`nonlocal_name` restricts the averaged yield function to one plasticity law, so that a model with several laws
softens only the one that needs regularization.

## Syntax

```
nonlocal <radius>
nonlocal_name <plasticity_record>
```

and, for the integration-point form:

```
options_nonlocal_softvar <radius>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `radius` | Averaging radius, in units of length. No default: without the record the gradient form has a coefficient of 0. |
| `plasticity_record` | The plasticity record the averaged yield function applies to, for instance `-group_materi_plasti_tension`. |

Neither record takes an index. `nonlocal_name` accepts the record name with a leading minus sign.

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_plasti_f
materi_plasti_f_nonlocal
materi_stress
end_initia
node 1  0
node 2  0.5
node 3  1
element 1  -bar2 1 2
element 2  -bar2 2 3
nonlocal 0.6
nonlocal_name -group_materi_plasti_tension
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  3 -velx
bounda_time 1  1.
group_type 0  -materi
group_materi_elasti_young 0  200.
group_materi_memory 0  -total_linear
control_timestep 0  0.5 0.5
target_item 0 -node_dof 3 -sigxx
target_value 0 100. 1.e-4
end_data
```

The bar is elastic, so the target is the plain elastic stress `E*eps = 200*0.5 = 100`. The example shows the
records that a nonlocal run needs in the input; the averaging lists are built from the nodes within 0.6 of each
node.

## Notes

- The nodal form requires `materi_plasti_f` and `materi_plasti_f_nonlocal` in the initialization part, otherwise the
  run stops with `Error: materi_plasti_f should be initialized.` or
  `Error: materi_plasti_f_nonlocal should be initialized.`
- The integration-point form requires `materi_plasti_softvar_local` and `materi_plasti_softvar_nonlocal`, and
  `options_element_dof -yes`; without the latter the run stops with
  `Please set 'options_element_dof -yes' for nonlocal calculation`.
- Nodal weights: a node inside the radius contributes `1/sqrt(2*pi) * exp(-x*x/2)` with `x = 2*d/radius`; the node
  itself has weight 1. The weights are normalized to a sum of 1. The neighbour list is built once after every mesh
  change and has no size limit.
- Integration-point weights: a point inside the radius contributes `(1 - d*d/(radius*radius))**2` times its volume,
  also normalized to 1. A point at the same coordinates as another element's point counts only for its own element.
- The averaged yield value is taken from the nodal yield value and is kept fixed through the equilibrium iterations
  of a step, so a large time step can overshoot a strongly softening path; smaller steps give a more accurate path.
- The averaged value enters the plastic return of a viscoplastic law: the material group must carry
  `group_materi_plasti_visco_power` or `group_materi_plasti_visco_exponential`. A law without viscosity keeps its
  local yield function.
- The record also serves the gradient form of `materi_plasti_f`: with `derivatives`, the yield function receives
  `f += nonlocal * grad(f)`. That form is not restricted by `nonlocal_name`.

## Differences with the Professional version

`nonlocal_name` is optional here: without the record the averaged yield function applies to every plasticity law,
so older inputs without it keep running. The Professional stops with `Error detected for data item : nonlocal_name`
when the record is missing. This is the GNU extension `NONLOCAL-NAME-OPTIONAL` in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). With the record present only the named law is
nonlocal, as in the Professional.

## See also

- `materi_plasti_f`
- `materi_plasti_f_nonlocal`
- `options_element_dof`
