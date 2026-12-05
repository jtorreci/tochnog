# groundflow_pore_pressure_groups

## Description

Which elements carry the ground water pore pressure on the soil skeleton
when the `groundflow_pressure` dof is active (coupled materi + groundflow
models). The total stress is

```
total stress = effective stress + factor * p_total,   p_total = h - rho*g*z
```

(`factor` = `groundflow_pressure_factor`, `h` the `pres` dof).

- A continuum element adds the pore pressure only when the `group_type` of
  its group holds `-groundflow` (manual: "This will only be done for
  isoparametric finite elements which have groundflow data specified"). A
  `-materi` group without `-groundflow` carries the effective stress only,
  also next to groundflow groups.
- An interface group with both `-materi` and `-groundflow` loads its faces
  with the pore pressure of each facing node pair (the mean of the total
  pressures of the two nodes), whether the interface is open or closed. The
  pressure pushes the faces apart; the interface stress output
  (`element_interface_intpnt_stress`) stays the contact stress `kn * u`.
  On an opened interface `group_interface_groundflow_total_pressure_tension`
  may replace it by a larger static pressure.
- An interface group without `-groundflow`, or without `-materi`, gets no
  face pressure.

## Usage

No record of its own: the behaviour follows from `group_type`.

```
groundflow_pressure
...
group_type 0  -materi -groundflow      (soil: pore pressure on the skeleton)
group_type 1  -materi                  (concrete: effective stress only)
group_type 10 -materi -groundflow      (interface loaded by the water)
group_interface 10 -yes
```

## Example

`validation-suite/test-2026/groundflow_pore_pressure_groups1.dat`: six
interface + block columns (no pore pressure anywhere; water in the
interface only; different heads on the two sides; closed interface; water
in both; water in the block only), targets = the Professional.

## Differences with the Professional version

- None known: rule measured on the Professional 02-08-2026
  (GF-PORE-PRESSURE-GROUPS, 2026-12-05). Before, the GNU added the pore
  pressure in every `-materi` group and never on interface faces.
- The Professional stops on a `-groundflow` group without any
  `group_groundflow_*` data ("Error, no GROUP_GROUNDFLOW_* data detected for
  group"); the GNU runs it.
