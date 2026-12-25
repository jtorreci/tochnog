# mrange

Maximum length of a range in the data part, given in the initialization part.

**Status:** complete

## Description

`mrange` sets the largest number of numbers that a range `-ra ... -ra` may hold. It is an initialization keyword, not a data record: it belongs to the initialization part, where it is read by `input()` in `input.cc`, and the database repeats it as an initialization record.

The keyword is useful in two ways. A small value catches a typing error in a range at once, because a range that expands to more numbers than expected stops the run with `Error: mrange exceeded.` A value that states the size an input needs documents and protects the intended ranges of the model.

Without `mrange` the compiled limit `MRANGE` applies, which is 500000 (`tochnog.h`).

## Syntax

```
echo -no
number_of_space_dimensions 2
mrange 1000
end_initia
```

## Parameters

| Parameter | Meaning |
|---|---|
| value | Integer larger than 0 and at most `MRANGE` (500000). Default `MRANGE`. |

`mrange` needs one integer and has no other words. Errors, all of which stop the run with exit status 1:

- a word that is not an integer: `Error in initialization part.` and `An integer value is expected after : mrange`;
- a value below 1: `Error in initialization part.` and `The value should be larger than 0 for : mrange`;
- a value above `MRANGE`: `Error in initialization part: mrange <value> exceeds the compiled maximum 500000.` and `Else, increase MRANGE in tochnog.h and recompile.`

### What is counted

Two different counts are checked against the limit:

- An **index range** counts every word from the first `-ra` to the closing `-ra`, markers included. The index range `-ra 0 1 2 -ra` needs `mrange` 5, and `-ra -from 1 -to 3 -ra` needs 6. The numbers the range expands to are checked as well, so `mrange` must hold the larger of the word count and the expanded count.
- A **value range** counts its expanded length when it is used. The value list `-ra 1 2 3 4 -ra` in the values of a record needs 4, and the block `-ra -from 4 -to 8 -step 4 -ra` needs only 2.

The expanded count is taken when the record is read for an index range, and when the range is expanded for a value range. A value range in the values of a record that is never expanded is not checked; this holds for a range in the values of `geometry_set`. A plain list of node numbers in `bounda_dof`, such as `bounda_dof 1 4 5 6 7 8 -velx`, is used as a node list without the range check.

Over the limit the run stops with `Error: mrange exceeded.` and `Increase it in the initialisation part.` A range that exceeds the compiled `MRANGE` stops with `Error: maximum MRANGE in tochnog.h exceeded.` for an index range or `Error: maximum range length MRANGE in tochnog.h exceeded.` for an expanded range.

## Example

A square `-quad4` element of elastic material, with `mrange 4`. The value range of the four nodes of `bounda_dof 0` holds exactly four numbers and is accepted.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
mrange 4
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.
bounda_dof 0 -ra 1 2 3 4 -ra -velx
bounda_dof 1 -ra 1 2 -ra -vely
bounda_dof 2 -ra 3 4 -ra -vely
bounda_time 2 0 0 1 -0.01
control_timestep 0 1 1
end_data
```

The run completes and the top nodes move down by 0.01; changing `mrange 4` to `mrange 3` stops the run with `Error: mrange exceeded.` because the first value range expands to four numbers.

## Notes

- `mrange` counts expanded numbers, so `-ra -from 1 -to 100000 -ra` needs a limit of 100000 although the record text has only six words.
- The compiled `MRANGE` is checked on the data structures of a range in `range_scan()` and `range_expand()` in `range.cc`; the value of `mrange` is kept in the run state of `input.cc`. The keyword name is registered in `db_records.cc` and the value is stored in the initialization record, so the database repeats `mrange <value>`.
- [mstring](mstring.md) is the companion keyword of the initialization part; it limits the number of words of a `start_define` block. Both keywords are accepted anywhere in the initialization part after the number of space dimensions.

## Differences with the Professional version

- A `mrange` value above the compiled `MRANGE` (500000) is an input error in the GNU version that names the constant to raise; the Professional version accepts 100000000: [MRANGE-COMPILED](../DIVERGENCES-PROFESSIONAL.md#mrange-compiled).

## See also

- [mstring](mstring.md)
- [ranges](ranges.md)

## History

The keyword was added in the wave that introduced the initialization limits, with the compiled limit enforced. The counting of value ranges on their expanded length, and the count of an index range with its two markers, follow the Professional binary of 02-08-2026 (2026-12-08).
