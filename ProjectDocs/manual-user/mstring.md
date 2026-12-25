# mstring

Maximum number of words in a `start_define` block, given in the initialization part.

**Status:** complete

## Description

`mstring` sets the largest number of words that a define block `start_define ... end_define` may hold. It is an initialization keyword, not a data record: it is read by `input()` in `input.cc` in the initialization part, and the database repeats it as an initialization record.

A define block works as a short macro: its words replace its name wherever the name is used in the data part. The limit stops a block that is left open before the end of the input, and states how large a define the input needs.

[`mrange`](mrange.md) is the companion keyword that limits the length of a range.

## Syntax

```
echo -no
number_of_space_dimensions 2
mstring 50
end_initia
```

## Parameters

| Parameter | Meaning |
|---|---|
| value | Integer larger than 0 and at most 799: one less than the compiled constant `MSTRING` (800) in `input.cc`. Default 799. |

`mstring` needs one integer and has no other words. Errors, all of which stop the run with exit status 1:

- a word that is not an integer: `Error in initialization part.` and `An integer value is expected after : mstring`;
- a value below 1: `Error in initialization part.` and `The value should be larger than 0 for : mstring`;
- a value above 799: `Error in initialization part: mstring <value> exceeds the compiled maximum 799.` and `Else, increase MSTRING in input.cc and recompile.`

A define block that holds more words than the limit stops with `Error: maximal number of strings is <limit>`, then `Error detected for define: : <name>`, `Maybe the define is not correct.` and `Else, increase mstring in the initialisation part.`

The limit in the first line is the `mstring` value when the keyword was given. Without `mstring` the message prints 800, while the effective limit is 799 words; the last line then reads `Else, increase MSTRING in input.cc and recompile.`

## Example

A four-word define `top_node` stands for `node 4 1 1`, the coordinates of the fourth node. With `mstring 4` the block is accepted.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
mstring 4
end_initia
start_define
  top_node node 4 1 1
end_define
node 1 0 0
node 2 1 0
node 3 0 1
top_node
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

The run completes and the fourth node is at (1, 1); with `mstring 3` the same input stops with `Error: maximal number of strings is 3`.

## Notes

- The words of a define block are counted as they are read: a number counts as one word, and a define name inside another block counts as one word as well.
- The `start_define ... end_define` reader is `input_read_string()` in `input.cc`; the limit is stored in the run state of `input.cc`. The keyword name is registered in `db_records.cc` and the value is stored in the initialization record, so the database repeats `mstring <value>`.
- A nested `start_define`, a `start_arithmetic` inside a define block, and the words `plus`, `minus`, `multiply` and `divide` inside a block are input errors, independently of `mstring`.

## Differences with the Professional version

- The Professional binary of 02-08-2026 rejects every `mstring` record, whatever its value or position, with `Error in initialisation part, double declared: mstring`; the GNU version implements the keyword as its manual describes: [MSTRING-PRO](../DIVERGENCES-PROFESSIONAL.md#mstring-pro).

## See also

- [mrange](mrange.md)
- [ranges](ranges.md)

## History

The keyword was added in the wave that introduced the initialization limits, following the Professional manual section 4.56 against the Professional binary, which rejects the record.
