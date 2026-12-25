# processors_partition

Accepted for input compatibility; the number of element partitions has no effect.

**Status:** partial: the record is accepted and ignored.

## Description

`processors_partition` is registered in `db_records.cc` (INTEGER, one value, no index) and accepted by
the input parser. No routine reads it.

The element loop partitions the elements statically: `parallel_element_loop()` in `elem.cc` calls
`parallel_sys_next_of_loop()` (`sysposix.cc`, `sysother.cc`), which gives each thread one contiguous
block of `1 + max_element / nthread` elements. The partition size of `processors_partition` does not
change this.

## Syntax

```
processors_partition 1
```

No index, one integer value. The value is ignored.

## Parameters

| Parameter | Meaning |
|---|---|
| `npartition` | Integer. Accepted and ignored. |

## Example

```tochnog
(
One quad4 bar with an ignored processors_partition record.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
check_combination -no
processors_partition 1
end_data
```

The run gives the same result as without the record.

## Notes

The thread count is set by [processors](processors.md) and [processors_maximum](processors_maximum.md).

## Differences with the Professional version

No known differences.

## See also

[processors](processors.md), [processors_maximum](processors_maximum.md)
