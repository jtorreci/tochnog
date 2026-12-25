# print_frd_freecad

Sets the default that restricts the frd files to models that FreeCAD can read.

**Status:** complete

## Description

`print_frd_freecad` is the global default of the record
`control_print_frd_freecad <index> <switch>`; a control record for the index
of a `control_print_frd` print overrules it for that print. The switch is
read by `print_frd()` in `print_fr.cc`.

FreeCAD reads only frd files that hold displacements, stresses and total
strains. With `-yes` the writer therefore checks the initialization part of
the model at every print: unless the model has displacements
(`materi_displacement` or `materi_velocity_integrated`), `materi_stress` and
`materi_strain_total`, the routine returns before it opens the file and no
`.frd` file is written at all. The run itself continues normally and ends
with exit status 0.

When those three fields are present, or the switch is `-no`, the ordinary
frd file is written. With `-yes` its content is unchanged; the switch only
decides whether the file is written.

## Syntax

```
print_frd_freecad -yes
print_frd_freecad -no
```

The global record takes no index. With a control record:

```
control_print_frd_freecad <index> -yes
```

The index is the one of the `control_print_frd` record whose prints are
steered. The record is accepted at input even without a `control_print_frd`
record, but it only acts on an frd print.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write frd files only when the model has displacement, stress and total strain. |
| `-no` | Write frd files without that check (default). |

## Example

The same elastic model, which has no total strain, with `-yes`:

```tochnog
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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_print_frd 0 -yes
print_frd_freecad -yes
end_data
```

The run completes with exit status 0 and no `example1.frd` appears: the
model has no `materi_strain_total`. Add `materi_strain_total` to the
initialization part of the same input and `example1.frd` is written.

## Differences with the Professional version

- **Result names of `post_calcul` fields**: the GNU frd writer writes a
  `post_calcul` result under its own name in upper case, up to 8 characters
  (for example `TO_PRES` for `post_calcul -groundflow_pressure
  -total_pressure`). The Professional writes the name `PEEQ` for that result
  when `print_frd_freecad` is `-yes`.
- The remaining content and layout of the file are those of
  [control_print_frd](control_print_frd.md); its layout rows, in particular
  `C27-FRD`, apply here too. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_print_frd](control_print_frd.md)
- [print_frd_prepomax](print_frd_prepomax.md)

## History

The global record and the control record were added with the global print
defaults of the frd writer; the check of the three required fields was
measured equal to the Professional.
