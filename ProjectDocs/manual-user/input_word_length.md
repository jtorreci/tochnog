# input_word_length

Limit of 99 characters on the words read from the input files, with the exception of words inside a comment.

**Status:** complete

## Description

The input files are read word by word; words are separated by blanks, tabs and line ends. `input_word_length` is not a data record: it is a rule of the parser, described here because a long word stops the run.

A word read outside a comment may have at most 99 characters. That is `MCHAR - 1`, with `MCHAR` equal to 100 in `tochnog.h` (the parser buffer including its terminating zero). The limit holds for every word of every input file: record names and keyword values, numbers, file names such as that of an `include` record, the words of `start_define` and `start_arithmetic` blocks, the words of included files, of the `.run` runtime file and of the file read by `control_input`.

Inside a comment, from `(` to the matching `)`, a longer word is allowed. It is read in pieces of at most 99 characters and skipped with the rest of the comment, and the parenthesis counting of the comment sees every piece, including a closing parenthesis beyond character 99. This is what allows a long URL or another long string in the header comment of an input file.

Anywhere else a word of more than 99 characters is an input error and the run stops, exit status 1:

```
Error in input file.
Word too long, it starts with : <first 99 characters of the word>
maximum allowed length is : 99
```

Nothing has to be written in the input file to activate the rule.

## Syntax

There is no record and no syntax for this rule. A comment may contain words of any length:

```
( https://example.org/a/very/long/path/that/goes/on/past/the/character/limit/of/the/parser/buffer/index.html )
```

## Parameters

| Limit | Value | Meaning |
|---|---|---|
| word outside a comment | 99 characters | Longest word accepted by `input_word()` in `input.cc`; a longer word stops the run. |
| word inside a comment | no limit | Words read while a comment is skipped are taken in pieces of at most 99 characters. |
| name of a defined or arithmetic word | 59 characters | The name given in `start_define` and `start_arithmetic` has the tighter limit `MCHAR_WORDS - 1`, with `MCHAR_WORDS` equal to 60 in `input.cc`. A longer name stops the run with `Word to long : <name>` and `maximum allowed length is : 59`. |

## Example

```tochnog
( a long word inside a comment is allowed:
  https://example.org/a/very/long/path/that/goes/on/and/on/well/past/the/hundred/character/limit/of/the/parser/buffer/index.html )
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 0.01 100. 0.01
control_timestep 0 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 10. 1.e-6
end_data
```

The URL in the header comment is longer than 99 characters and is accepted because it lies inside the comment `( ... )`. The run ends normally; the `target_value` check confirms a horizontal stress `sigxx` of 10 at node 2.

## Notes

- `input_word()` in `input.cc` reads each word with a field width of `MCHAR` characters (99 plus the terminating zero) and then looks at the next character of the stream. A character that is not white space means the word was split. The split is accepted when the word is read while a comment is skipped or when it begins with `(`; otherwise the input error is raised. `input_skip_comment()` in `input.cc` reads the following pieces with the skip flag set, so the parenthesis count sees every character of the comment.
- Every word read of an input file goes through `input_word()`: the initialization part (`input()`), the data part (`input_read_string()`), comments (`input_skip_comment()`), the runtime file and `control_input` (`input_simple_records()`), and the skipped section words of a gmsh mesh file (`input_gmsh_read()`).
- `input_abaqus_read()` and `input_feflow_read()` in `input.cc` read whole lines with a buffer of `MCHAR` characters instead of words; a line of 100 characters or more ends the read loop, so that line and the rest of the file are not read.
- Validation inputs in `validation-suite/test-2026/`: `input_long_comment_word1` (long words in comments, including one that closes the comment) and `input_long_word_error1` (a record name of 150 characters, expected error `Word too long`).

## Differences with the Professional version

- Any error stop, a too long word included, ends the GNU run with exit status 1; the Professional returns exit status 0 after an error stop: [ERROR-EXIT-STATUS](../DIVERGENCES-PROFESSIONAL.md#error-exit-status).

## See also

- [include](include.md)
- [input_file](input_file.md)

## History

The 99-character bound was introduced on 2026-10-11 (F4 T6a, BACKLOG C56): before, a longer word was written past the parser buffer, which corrupted memory or crashed the run.
