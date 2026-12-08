# nonlocal / nonlocal_name

## Description

`nonlocal` (manual Professional 6.897) and `nonlocal_name` (6.898)
configure the nonlocal plasticity:

```
nonlocal 0.8
nonlocal_name -group_materi_plasti_mohr_coul_hardening_softening
```

- `nonlocal <radius>` is the short alias of `options_nonlocal`: the
  radius of the gaussian averaging region for the nonlocal yield rule
  `f_n` (initialized as dof by `materi_plasti_f_nonlocal`).
- `nonlocal_name <name>` selects the plasticity model that is treated
  nonlocal.

## Usage

```
materi_plasti_f
materi_plasti_f_nonlocal
end_initia

nonlocal 0.8
nonlocal_name -group_materi_plasti_mohr_coul_hardening_softening
```

## Notes

- `nonlocal_name` (since 2026-12-09, C164): the averaged yield function
  (`materi_plasti_f_nonlocal`) replaces the local one only for the
  plasticity law the record names, as in the Professional 02-08-2026
  (its `validation_12` with the name of another law leaves the tension
  law local and it diverges; tests `nonlocal_name_law1`,
  `nonlocal_name_other_law_error1`). Without the record the GNU applies
  it to every law (older inputs, such as the 2014 `examp19`, have none);
  the Professional rejects a nonlocal input without `nonlocal_name`
  (DIVERGENCES NONLOCAL-NAME-OPTIONAL, class C).
- The gradient form (`materi_plasti_f` with derivatives,
  `f += nonlocal * grad(f)`) is not gated by `nonlocal_name`.
- The classic nonlocal path (`materi_plasti_f_nonlocal`) builds the
  node averaging lists (`NODE_NONLOCAL`) once per mesh change: the call
  to `nonlocal_set()` is restored in the equilibrium iteration loop
  (top.cc), guarded by the same mesh fingerprint flag as the
  integration-point (softvar) branch. `validation_12` (nonlocal
  tension, two material zones with kap hardening) passes its kap
  target.
- slope_nonlocal_refine uses these records and now parses; the run
  hits a pre-existing buffer bug of the legacy nonlocal machinery
  (nonloc.cc, `NONLOCAL_ITEM_SIZE` overflow for dense meshes) - see
  SEGUIMIENTO.
