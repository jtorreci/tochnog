# control_distribute (developer)

## Files and functions

- `tochnog.h` — new enums
  `CONTROL_DISTRIBUTE_CORRELATION_DISTANCE/LENGTH`,
  `CONTROL_DISTRIBUTE_MINIMUM_MAXIMUM`, `CONTROL_DISTRIBUTE_PARAMETERS`,
  `CONTROL_DISTRIBUTE_SEED`, switch enum `LOGNORMAL`.
- `database.cc` — registrations (see control_distribute.md for the user
  view) + switch name `lognormal`.
- `distri.cc` — `distribute()` (called from `step_start`, top.cc): the
  record layout discriminates the path:
  - length 4 → Professional layout (new);
  - length multiple of 3 → GNU legacy triplets (`ho_othr4`
    regression);
  - `distribute_element_set()` — replace-or-append of one per-element
    pair (C216).

## Professional path design

1. Seed: `distribute_ran = -(labs(seed))-1`; a negative idum makes the
   numerical-recipes ran1 reinitialize deterministically
   (`math.cc scalar_ran_uniform`), so equal seeds reproduce fields.
2. Parameters: mean/std OF THE VALUE. Lognormal uses the standard
   transformation to the underlying normal:
   `sigma_ln = sqrt(ln(1+(std/mean)^2))`, `mu_ln = ln(mean)-sigma_ln^2/2`,
   `draw = exp(mu_ln + sigma_ln*z)`.
3. Entities: group targets → elements filtered by `ELEMENT_GROUP`
   (specific index) or all elements whose group has the record (`-all`);
   node-like targets → the record indices (`-all` or one).
4. Spatial correlation: entity coordinates are element centroids
   (group path) or node coordinates (NODE-class items). Standard normals
   z_i are drawn independently, then for non-constant correlation
   `v_i = Σ_j w_ij z_j / sqrt(Σ_j w_ij²)` with
   `w_ij = exp(-d_eff_ij)`, `d_eff` the distance scaled per direction by
   the correlation lengths; pairs with physical distance beyond the
   correlation distance (default 4·L) get zero weight. The
   normalization keeps unit variance. Correlation length > 1.e12 →
   constant field (all entities share z_0).
5. Clamp to [min,max] on the drawn value.
6. Application:
   - group: `delta = draw - record_value` stored in
     `ELEMENT_DISTRIBUTE_VALUES`; the `+=` in `get_group_data`
     (group.cc) yields exactly the drawn effective value. The value of
     the record's (item, number) pair is replaced at every
     `distribute()` call (redraw per step), see "Several distributions"
     below.
   - node-like: the drawn value REPLACES `dval[number]` of the record
     (manual examples: nodal temperatures, y coordinates).

## Several distributions per element (C216, 2026-12-21)

- Records: `ELEMENT_DISTRIBUTE` (INTEGER, `data_length` 2) holds the
  (item, number) pairs and `ELEMENT_DISTRIBUTE_VALUES` (DOUBLE,
  `data_length` 1) the deltas, one per pair, in the same order. Both are
  `variable_length` with `fixed_length` 0 (`database.cc`): the dense slot
  keeps the first pair / delta (memory per element and the dense stride
  unchanged, single-distribution models byte-identical), longer records
  live in the long-record store (`db_long_int` for the pairs, `db_long`
  for the deltas), see `db_buffer_contract.md`.
- `distri.cc` `distribute_element_set( element, name, number, delta )`:
  reads both records whole (`db_get_vec_if_exists`), replaces the delta of
  the pair with the same (name, number) or appends the pair, then puts
  both records. Both paths (Professional layout and GNU legacy triplets)
  use it; the global `db_delete( ELEMENT_DISTRIBUTE / _VALUES )` at the
  start of each path is gone. A pair count that does not match the delta
  count stops with `db_error( ELEMENT_DISTRIBUTE )`.
- Before C216: each record deleted the per-element records of every
  element (only the last distribution survived, rc 0, no message) and
  the pair was written at `element_distribute[length*2]` with `length`
  already counted in longs, past a two-long stack buffer when a record
  existed.
- `group.cc` `get_group_data` (hot, per integration point, in parallel
  loops) reads the pairs and deltas with `db_int` / `db_dbl` pointers and
  `db_len`: no copy, no heap allocation; the error handling is unchanged.
- `create.cc` `create_element` copies every element record whole with
  `db_get_vec` (an integer record longer than its `data_length` is no
  longer read into a `data_length` buffer).
- GNU legacy layout: a record with several group triplets stopped before
  C216 ("Length too small" of `element_distribute`); it now works, and two
  triplets on the same (item, number) in one record keep the last delta.
- Test `validation-suite/test-2026/cdist_two_records1.dat`: young (index
  10, seed 7) and poisson (index 11, seed 9) on the same two elements;
  targets on both pairs of `element_distribute_values` and on sigyy
  (analytic plane strain, lateral contraction free). RED on the C215
  binary (element 1 pair 0 = 0.21342, the poisson delta; sigyy 2.08314
  with E = 1000 in the second step), GREEN after. The targets pin both
  pairs in record order (value 0 young, value 1 poisson) with the GNU
  values.
- Verified against the Professional 02-08-2026 (coordinator run on omen,
  2026-12-21; `cdist_normal` with `bounda_dof`, `-updated`, no options or
  targets, plus `control_distribute 11 -normal
  -group_materi_elasti_poisson 0 0`, `_parameters 11 0.2 0.01`, `_seed 11
  9`): both distributions kept, in record order:
  `element_distribute 1 -group_materi_elasti_young 0 0
  -group_materi_elasti_poisson 0 0`, `element_distribute_values 1
  1.012669004500e+03 1.994145641848e-01` (element 2: 9.701678752899e+02
  1.873066115379e-01); young only: `element_distribute 1
  -group_materi_elasti_young 0 0`, values `1 1.012669004500e+03`.
- Existing layout difference, kept (DIVERGENCES DISTRI-RECORDS): the
  Professional stores (name, index, number) triplets and the absolute
  drawn values; the GNU stores (name, number) pairs and the deviations
  from the record value (added in `get_group_data`), from its own random
  stream (DIVERGENCES DISTRI).

## Verification (suite 70/70)

- `cdist_normal`: two elements of one group, N(1000,50) seed 7 →
  per-element deltas read directly from `element_distribute_values`
  (generic targets): +35.4136 / -21.3726 — distinct draws, exact for the
  seed (reproducibility), group filtering by index exercised.
- `cdist_corr`: same model + `correlation_length 2e12` → both deltas
  IDENTICAL (35.4136) although the elements are 25 length units apart;
  with independent draws they differ (previous test).
- `cdist_clamp`: N(1000, 1e6) + `minimum_maximum 995 1005` → deltas
  exactly +5 / -5 (both draws cut to the bounds).
- `ho_othr4` (GNU layout) unchanged: 70/70 suite.

## Limitations

- Correlation smoothing is the exponential-kernel weighted average
  (O(n²) with distance cutoff), not a spectral/FFT method; adequate for
  the element/node counts of typical GNU models.
- distribute() fires per STEP of the owning control block: the field is
  redrawn at each step (matches GNU behaviour; use one-step blocks for a
  single draw).

## Differences with the Professional version

- **Per-element records `element_distribute(_values)`** (DIVERGENCES
  DISTRI-RECORDS): Professional (name, index, number) triplets with the
  absolute drawn values, GNU (name, number) pairs with the deviations.
  Internal records (not read from input); both keep every distribution in
  record order (C216).

- **`control_distribute -normal` random sequence (`distri2`)** (GNU
  extension / input dialect; BACKLOG C32). GNU: Valid N(1, 2e-3) from the
  GNU generator (0.998933). Professional 02-08-2026: Its own generator
  (0.999774); the target encodes it. Status: Not a defect; no fix. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
