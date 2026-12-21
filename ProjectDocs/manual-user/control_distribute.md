# control_distribute

## Description

Apply a random number, based on a `-normal` or `-lognormal` distribution,
to the selected data item records (manual Professional 6.127):

```
control_distribute <index> <distribution_type> <data_item_name> <data_item_index> <data_item_number>
```

- `data_item_index` selects the record index, or `-all` for all existing
  indices.
- `data_item_number` selects the value inside the record (0 for the first
  value, 1 for the second, ...); for dof-based records a dof label like
  `-temp` can be used.
- `control_distribute_parameters` (same index) gives the mean value and
  standard deviation of the distributed value itself.
- `data_item_name` can be `group_*` or `node_*`. For a `group_*` item the
  record itself is NOT changed: each element using the record gets its own
  drawn value (per-element data). For node items the drawn value REPLACES
  the selected number of the record (e.g. nodal initial temperatures, or
  node coordinates).

Optional companions (same index):

- `control_distribute_seed` — makes the random sequence reproducible:
  equal seeds give identical fields.
- `control_distribute_correlation_length` — spatially correlated field
  (1..ndim values, one per direction). A length larger than 1.e12 gives a
  CONSTANT field (all components the same value). Data further apart than
  the correlation distance are not correlated; the distance defaults to
  4 times the correlation length (`control_distribute_correlation_distance`
  overrides it).
- `control_distribute_minimum_maximum` — cut-off bounds for the drawn
  values (e.g. keep a void ratio inside the range required by a
  hypoplasticity law).

The distribution fires at every timestep of the `control_timestep` block
with the same index (the field is redrawn per step); it should be placed
BEFORE any `control_reset_dof` records (lower index).

### Several distributions on the same elements

The Professional manual shows several blocks in one input
("control_distribute 10 ... distribute something / control_distribute 20
... distribute something else"). Several `control_distribute` records on
`group_*` items are combined: each element keeps one drawn value per
(data item, value number), so a Young modulus drawn at index 10 and a
Poisson ratio drawn at index 11 both stay active. A later record on the
same data item and value number (or the same record redrawn at the next
step) replaces the earlier value of that element; it does not add to it.
Before 2026-12-21 (BACKLOG C216) every record silently removed the
values of the earlier records.

```
control_distribute             10  -normal -group_materi_elasti_young 0 0
control_distribute_parameters  10  1000. 50.
control_distribute_seed        10  7.
control_timestep               10  0.1 0.1
control_distribute             11  -normal -group_materi_elasti_poisson 0 0
control_distribute_parameters  11  0.2 0.01
control_distribute_seed        11  9.
control_timestep               11  0.1 0.1
```

During index 11 each element uses its own drawn Young modulus (from
index 10) and its own drawn Poisson ratio (test `cdist_two_records1`).

### Differences with the GNU legacy layout

The GNU keyword of the same name uses a different record layout
(triplets with `-uniform`/`-normal` plus a `control_distribute_values`
record of deltas, added to the current values). Both layouts are
supported: a 4-value record is the Professional layout, triplets are the
GNU one. New models should use the Professional layout.

## Example

```
control_distribute             10  -normal -group_materi_elasti_young 0 0
control_distribute_parameters  10  1000. 50.
control_distribute_seed        10  7.
```

Every element of group 0 gets Young = a draw from N(1000, 50), identical
across reruns (seed 7).

See also the tests `cdist_normal`, `cdist_corr`, `cdist_clamp`
(validation-suite/test-2014) and `cdist_two_records1`
(validation-suite/test-2026, several distributions).

## Differences with the Professional version

- Several `control_distribute` records on the same elements (C216):
  verified against the Professional 02-08-2026, both distributions are
  kept, in record order. The internal per-element records differ in
  layout (the Professional prints `element_distribute` triplets and the
  absolute drawn values; the GNU keeps pairs and deviations) and in the
  random values (DISTRI below); index: DISTRI-RECORDS in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

- **`control_distribute -normal` random sequence (`distri2`)** (GNU
  extension / input dialect; BACKLOG C32). GNU: Valid N(1, 2e-3) from the
  GNU generator (0.998933). Professional 02-08-2026: Its own generator
  (0.999774); the target encodes it. Status: Not a defect; no fix. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
