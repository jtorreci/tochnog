# tochnog_version

Holds the build date of the running binary as the three values day, month and year.

**Status:** complete

## Description

`tochnog_version` is a record written by the program at the start of the calculation. `top()` in `top.cc`
parses the compiler date string (`__DATE__`) into day, month number and year and stores the three values
with `db_put()`. The record therefore always describes the running binary; a value given in the input is
overwritten at start-up.

The record is read by `top()` itself for the introduction message and can be queried with `target_item`
(the name resolution is in `exit_tn()` in `miscel.cc`).

## Syntax

```
tochnog_version 0 <day> <month> <year>
```

The program writes one record at index 0 with three integer values: day of the month, month number and year.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Record index; must be 0. |
| `day` | Day of the month of the build date, an integer. Written by the program. |
| `month` | Month of the build date, 1 to 12. Written by the program. |
| `year` | Four-digit year of the build date. Written by the program. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
end_initia
control_timestep 1 1. 1.
target_item 10 -tochnog_version 0 2
target_value 10 2026. 0.5
end_data
```

The target reads index 0, value number 2 (the year) and compares it with the given value.

## Output

The record `tochnog_version` at index 0 in the database, and the build date in the introduction message
(day-month-year) unless `message -no` is given.

## Notes

`target_item` takes the record name, index 0, and the value number: 0 is the day, 1 the month, 2 the year.
The example target year matches the build date of the reference binary; adapt it to the binary you run.

## Differences with the Professional version

No known differences.

## See also

[message](message.md)
