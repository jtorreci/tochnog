# group_materi_elasti_poisson

## Description

`group_materi_elasti_poisson` gives the constant Poisson ratio of the
isotropic linear elastic law of a material group. It is used together with
`group_materi_elasti_young`.

## Syntax

```
group_materi_elasti_poisson index  poisson
```

| parameter | meaning |
|---|---|
| `index` | element group index |
| `poisson` | Poisson ratio |

## Input check

A Poisson ratio of exactly 0.5, exactly 1 or exactly -1 stops the run in the
input check (0.5 and 1 as in the Professional 02-08-2026):

```
Error, illegal poisson ratio detected.
group_materi_elasti_poisson index  0
```

Before 2026-12-15 (C194) the GNU version accepted these values and the
stresses became `nan`; -1 gave `nan` until 2026-12-17. A group that no element uses is not checked, as in
the Professional. Other values are accepted as in the Professional,
also outside the physical range -1 < poisson < 0.5 (for example 0.6 or
-1.5). Use a value slightly below 0.5 (for example 0.4999) for a nearly
incompressible material.

## Example

```
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
```

## Differences with the Professional version

- Poisson ratio exactly -1: the GNU version stops with the error above, the
  Professional runs on with zero stresses (class A). The shear modulus
  E/(2(1+nu)) divides by zero, so there is no elastic answer.
  The check looks only at the value: a used group stops also when another
  record replaces the Poisson ratio (for example
  `group_materi_elasti_poisson_power`).
  Listed in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)
  (ELASTI-POISSON-MINUS-ONE).
