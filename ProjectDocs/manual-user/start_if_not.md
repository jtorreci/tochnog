# start_if_not

Conditional block of the data part that is read only when a `start_define` word is `false`.

**Status:** complete

## Description

`start_if_not <word> ... end_if_not` is the negated form of the conditional block `start_if <word> ... end_if` of the data part. The records between the two words are read only when the `start_define` word is `false`; with `start_if` they are read only when it is `true`.

The pair of forms lets one define switch between two variants of a boundary condition, a load or a whole part of the input without editing the records. The example of the manual is a define `use_damping_boundary`: a `start_if` block carries the damping support, and a `start_if_not` block carries the plain boundary condition used when the damping support is not wanted.

A define block `start_define <word> true|false end_define` provides the value. The data part, between `end_initia` and `end_data`, is where the conditional is read; the initialization part has no conditionals.

## Syntax

```
start_define
  <word> true|false
end_define

start_if_not <word>
  <records>
end_if_not
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<word>` | The name of a define of an earlier `start_define` block. The value of the define must be `true` or `false`. |

The block is written where a record of the data part would start; a conditional also ends a record whose values are being read. The words inside a block that is not applied are skipped one by one without being interpreted. The conditionals `start_if`, `start_if_not`, `end_if` and `end_if_not` are recognized by the word reader in `input_read_string()` (`input.cc`), so they also work inside an included data file.

### Errors

Errors of a conditional block, all of which stop the run with exit status 1:

- a word that no `start_define` block defines: `Error, start_if cannot find: <word>`;
- a define whose value is neither `true` nor `false`: `Error, illegal value for : <word>` and `Use either true or false.`;
- a second conditional inside an open one: `Error, start_if cannot be nested.`;
- a comment, that is a word starting with `(`, inside or directly after the conditional words: `Error, comment not allowed inside start_if ... end_if`;
- a block that is never closed before the end of the input: `Error: start_if not closed.` at the end of the data part, or `Error in data part.` with `Unexpected end of input (internal location g).` when the skipped block runs into the end of the file.

## Example

A bar whose right end is displaced by 0.01 when the define `free_top` is `false`. The `start_if_not` block holds the time record of the displacement.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
start_define
  free_top false
end_define
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 2 -velx
start_if_not free_top
  bounda_time 1 0. 0. 10. 0.01
end_if_not
control_timestep 0 1. 1.
end_data
```

The database lists `bounda_time 1 0 0 10 0.01` and node 2 is displaced by 0.001 after the single step of 1 time unit. With the value of the define changed to `true` the block is skipped, there is no `bounda_time` record for boundary 1, and node 2 stays free.

## Notes

- The terminator kind is not checked: an applied `start_if_not` block may be closed by `end_if`, and an applied `start_if` block by `end_if_not`. When a block is skipped, the first `end_if` or `end_if_not` ends the skip.
- The skipped words are read by the plain word reader, so a define name inside a skipped block is not expanded, an include directive is not followed, and the token `end_data` inside a skipped block is treated as content: the block must be closed before `end_data`.
- A conditional cannot be nested; an error names `start_if` for both forms.
- The two block kinds share one flag in the reader, so an `end_if` or `end_if_not` that closes nothing stops the run with `I do not know : end_if`.
- The parser handling is in `input_read_string()` in `input.cc`; `using_if` and `using_if_not` hold the open-block state.

## Differences with the Professional version

None known.

## See also

- [input_file](input_file.md)
- [ranges](ranges.md)

## History

The `start_if ... end_if` form existed in the original program; the negated form `start_if_not ... end_if_not` was added for the corpus tests `dynamic6` and `dynamic7` of the Professional test suite, which use both forms with the same define.
