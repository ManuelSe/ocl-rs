# Large order-statistic indices

The bundled Smile implementation uses zero-based upper quartile rank
floor(3n/4) and a partition midpoint floor((lo + hi)/2). Four overloads
share these computations. These are direct API checks. They do not imply
that any chemistry application uses an array of this size.

## Full-size observations

Use a separate 64-bit JVM with enough physical memory. Run each example
in its own process with `-Xmx8g`. Import `smile.sort.QuickSelect`.

```java
System.out.println(QuickSelect.q3(new int[715827883]));
```

```java
System.out.println(QuickSelect.select(new int[1500000000], 1499999999));
```

All elements are zero, so every valid rank must return zero. The first
array length is the smallest positive integer for which three times the
length exceeds the signed int limit. The second example forces a later
right-hand partition with bounds 750000001 and 1499999999.

| Build | Quartile | Final rank |
| --- | --- | --- |
| Pin, release and development snapshot, each | Index −536870911 | Index −1022483648 |
| Isolated quickselect-001 | 0 | 0 |
| Combined build 184 | 0 | 0 |

Both failures are ArrayIndexOutOfBoundsException. The draft widens the
quartile multiplication and uses unsigned right shift for the sum of two
nonnegative array indices. The maximum possible sum fits in 32 unsigned
bits. The corrected indices are 536870912 and 1125000000 respectively.
Only the int overload was exercised at full allocation size.

## Routine checks

`QuickSelectLimitTest` calls all four real overloads for every valid
rank of arrays of lengths 1 through 64. Independently sorted copies
with repeated values give the order statistics. This is 2,080 selections
per overload plus 64 quartiles. The small tests also compare the
intercepted quartile and midpoint with arithmetic on these lengths.

For the multi-gigabyte boundaries the routine check uses the project's
existing ASM library on separate copies of the loaded int methods. It
substitutes the length and the lower bound in the pinned local-variable
layout. The rank argument to select and the pivot argument to the first
swap are returned before accessing storage. No transformed class is used
for actual selection. The independent full-size observations above anchor
the intercepted indices. A future bytecode layout change requires review.
The corrected branch also probes several lengths through the int maximum
minus eight, with both odd and even partition sizes.
