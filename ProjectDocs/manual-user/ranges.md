# ranges

A range `-ra ... -ra` gives several integer numbers at once, as a record index or in the values of a record.

**Status:** complete

## Description

A range replaces a list of integer numbers. It is written between two `-ra` delimiters and can be used in two places:

- **as the index of a record**: `element_group -ra ... -ra 1` puts every element of the range in group 1;
- **in the values of a record** that takes node or element numbers: `bounda_dof 0 -ra ... -ra -velx` prescribes every node of the range.

Inside a range a single number, a block `-from a -to b` and an optional `-step s` may be written, in any order and any number. The block `-from 1 -to 4 -ra` is the four numbers 1, 2, 3 and 4.

The important distinction: **`-ra a b -ra` is a list of the numbers `a` and `b`, never the interval from `a` to `b`.** `-ra 1 4 -ra` means 1 and 4 only. Write a sequence of consecutive numbers with `-from` and `-to`, and keep plain lists for scattered numbers.

The ranges are read by `range_scan()` and expanded by `range_expand()` in `range.cc`; [mrange](mrange.md) limits their length.

## Syntax

```
<record> -ra <items> -ra <values>          range as the index of a record
<record> <index> ... -ra <items> -ra ...   range in the values of a record
```

## Parameters

| Form | Meaning |
|---|---|
| `n` | The single number `n`. |
| `-from a -to b` | Every number from `a` to `b`. `a` must not be larger than `b`; `a` equal to `b` gives the single number `a`. |
| `-from a -to b -step s` | `a`, `a + s`, `a + 2 s` and so on up to `b`. `s` must be larger than 0. The value `b` is part of the range only when it is reached exactly: `-from 1 -to 8 -step 2` gives 1, 3, 5 and 7. |

Inside the delimiters a range may hold any number of the three forms in any order, for example `-ra 1 -from 5 -to 9 12 -ra`. Every number is an integer; the values themselves are in the same units as the record they belong to.

Every word of a range is read like any other input word: a `start_define` word can stand for a number, and comments and include files work inside a range. An arithmetic word is not a number and is refused, as in the Professional version.

Errors, all of which stop the run with exit status 1:

- a word of a range that is not an integer: `Error in range reading: <word>`; inside a value range the message is `Error in range, a -from should be followed by a number, -to and a number.` or `Problem reading <record>`;
- a descending block `-from 7 -to 5`: `Error in range, a -from is larger than a -to`;
- a step of zero or a negative step: `Error in range, a -step should be larger than 0: <word>` for an index range and `Error in range, a -step should be a number larger than 0.` for a value range;
- an empty index range `-ra -ra`: `Error in range, the range is empty.`;
- a number with a decimal point inside a range, such as `9.0`: an input error, with the reading message above;
- `-all` in the index position: `Illegal index : -all`; `-all` is accepted only in the values of a record.

## Example

A bar of four `-bar2` elements. The index range puts elements 1 and 3 in group 1 with a different Young modulus; the value range `-ra 1 2 -ra` prescribes the two left nodes.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
node 3 2.
node 4 3.
node 5 4.
element 1 -bar2 1 2
element 2 -bar2 2 3
element 3 -bar2 3 4
element 4 -bar2 4 5
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_memory 0 -total_linear
group_type 1 -materi
group_materi_elasti_young 1 2000.
group_materi_memory 1 -total_linear
element_group -ra -from 1 -to 4 -step 2 -ra 1
bounda_dof 0 -ra 1 2 -ra -velx
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 5 -velx
bounda_time 1 0. 0. 10. 0.01
control_timestep 0 1. 1.
end_data
```

The database lists `element_group 1 1` and `element_group 3 1` only, and `bounda_dof 0` prescribes nodes 1 and 2; nodes 3 and 4 stay free between them and node 5.

## Output

No output of its own: a range expands at the position where it is written and the record receives the numbers.

## Notes

- An index range is validated where it is read, in `range_scan()` in `range.cc`, and expanded in `range_expand()`; a value range is validated and expanded at the moment the record is used, so an invalid value range in a record that is never used is not noticed.
- A range in the index position applies the record to every number of the range: `element_group -ra 1 2 -ra 1` gives two `element_group` records.
- A plain list of node numbers in `bounda_dof`, for example `bounda_dof 1 4 5 6 7 8 -velx`, is read as a node list of that record and not as a range.
- The same expansion is used for a record index and for values; the difference is only the word `-ra` count that [mrange](mrange.md) checks.
- [conventions](conventions.md) summarizes the record conventions of the input language.

## Differences with the Professional version

- The wording of some range error messages differs, and the GNU version stops with exit status 1 where the Professional version prints the message and exits with status 0: [ERROR-EXIT-STATUS](../DIVERGENCES-PROFESSIONAL.md#error-exit-status).
- An integer value written with a decimal point outside a range, such as `bounda_dof 0 9.0 -velx`, is read as 9 by the GNU version; the Professional version refuses it: [INT-DOT](../DIVERGENCES-PROFESSIONAL.md#int-dot).

## See also

- [mrange](mrange.md)
- [conventions](conventions.md)
- [input_file](input_file.md)

## History

The range syntax and its errors were aligned with the Professional binary of 02-08-2026 on 2026-10-12: the index `-step`, a block `-from a -to a`, several blocks in one range, a descending value block, a number with a decimal point in a value range, and the reading of range words through the normal word reader. The optional `-step` of an index range had expanded to wrong indices before that date.
