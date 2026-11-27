# include

## Descripción

`include filename` reads another data file from within the data part and
processes it exactly as if its content were typed inline. This is useful to
keep big or generated input out of the main file: meshes produced by
pre-processors, material libraries, and repeated parts of the input.

The words of the included file are read in place of the `include` line,
so `include` may also stand inside a record: `bounda_time 40 include
acc.txt` reads the values of the `bounda_time` record from `acc.txt` (the
Professional earthquake examples). After the `end_data` of the included
file the main file goes on: its records after the `include` are read.
Since C129 (2026-11-27) this equals the Professional 02-08-2026; before,
the GNU ended the data part at the `end_data` of the included file (the
records after the `include` were lost) and did not accept `include`
inside a record.

Restrictions:

- The included file must end with the `end_data` keyword, and the main
  file must end with its own `end_data` too: a main file whose last line
  is an `include` stops with `Unexpected end of input detected` (as the
  Professional; before C129 the GNU accepted it).
- A record value that is the word `include` starts an include.
- The included file may NOT contain another `include`.
- The included file should not contain comments.

## Uso

Place it in the data part, as a keyword line with the file name:

```
include <filename>
```

Inside a record, after the record name and index:

```
bounda_time 40 include acc.txt
bounda_time_increment 40 0.01
```

The file name is relative to the working directory and keeps its upper
and lower case. The content of the
included file is parsed by the same data-part loop, so every keyword it
contains must be a valid Tochnog keyword.

## Parámetros

| Parameter | Meaning                                                    |
|-----------|------------------------------------------------------------|
| `filename`| Name of the file to include. It is read from the working directory and its records are processed as if they were part of the main input. |

## Ejemplo

Data part that reads the mesh, the materials and an acceleration table
from separate files:

```
include mesh.dat
include materials.dat
bounda_dof 40 2 -velx
bounda_time 40 include acc.txt
bounda_time_increment 40 0.01
control_timestep 10 0.5 20.
end_data
```

Where `mesh.dat` contains the `node` and `element` records,
`materials.dat` the `group_*` records and `acc.txt` only numbers, each
file closed with its own `end_data`.

Self-checking inputs in `validation-suite/test-2026/` (equal to the
Professional 02-08-2026):

- `include_continue1.dat`: the records after an `include` are read
  (velx 1.5).
- `bounda_time_long1.dat`: a `bounda_time` table of 2500 values read with
  `include` inside the record (velx sin(20) = 0.912945).
