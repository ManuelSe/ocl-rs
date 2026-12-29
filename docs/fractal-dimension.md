# Fractal dimension reports and collected fragments

[FractalDimensionTest](../validation/java/src/test/java/FractalDimensionTest.java)
adds ten checks for the [fractal dimension calculator](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/properties/fractaldimension)
and adjacent fragment statistics. The command-line program calls
`process` with ring helpers, then writes one heading and one tab-separated
row per parsed molecule. The two tag-list methods include a success
field that the text writer omits. They are checked as distinct interfaces.

## Independent expectations

For a path, every connected selection of k bonds is a contiguous string
of k + 1 atoms. Identify that string with its reverse. The peak helper
checks enumerate all 496 C/N strings of lengths four through eight.
Inputs to the helpers have increasing sizes. The first occurrence of the
largest count determines the inclusive prefix used for the sum.

| Graph | Unique counts by size, excluding the whole molecule | First peak size | Sum through peak |
| --- | --- | --- | --- |
| CCNO or ONCC | 3, 2 | 1 | 3 |
| CCCC | 1, 1 | 1 | 1 |
| CCCO | 2, 2 | 1 | 2 |
| Cyclohexane | 1, 1, 1, 1, 1 | 1 | 1 |
| CCCCNNC or CNNCCCC | 3, 3, 4, 3, 2 | 3 | 10 |
| CC(C)C(C)O | 2, 2, 4, 3 | 3 | 8 |

In the branched alcohol the three-bond choices are two stars and two
paths. Each shape occurs with and without a terminal oxygen. Removing
one leaf gives three four-bond graphs because two methyl groups on the
same centre are equivalent. The later maxima give ln(4)/ln(3), or 1.262
at three decimals. The 1e−15 tolerance allows different log bases and
floating point division. For a first maximum at one bond the calculator
explicitly defines the dimension as zero. A historical comment suggests
an alternative denominator. The live formula and zero rule are preserved.

Fast complexity separately uses ln(unique count) divided by the
selected length. Standardized paths cover the short-input return, half
the bond count rounded down and the seven-bond cap. Bond-mask hashing
is checked for reset and agreement with the factory across positions
0, 63, 64 and 127. This last check verifies interoperability only.

## Pending findings

- **fractal-001**. Both output columns are named `AtomCountNonH_Structure`.
  The row for CCNO contains four atoms and three bonds. The bond getter
  uses the atom constant. The proposed heading is `BondCountNonH_Structure`.
  Both suffix variants and the tag lists were checked.
- **fractal-002**. CCNO has edge types CC, CN and NO, and two longer
  paths CCN and CNO. The result identifies a one-bond peak in its
  message yet reports −1 for size, maximum count and sum. Store the
  computed values 1, 3 and 3 independently of the zero-dimension case.
  No separate sentinel policy was found. The −1 fields and NaN dimension
  remain for inputs below three bonds or above 128 bonds. This affects
  the report writer and result copies. The [summary calculation](fragment-peaks.md)
  uses a different path.
- **fragmentids-001**. With collection enabled, processing CCCCN to
  three bonds stores CCCC and CCCN in the three-bond list. Processing
  ethanol to two bonds leaves both there. Fresh and equal-size requests
  have empty higher lists. Clear every bucket and retain the bounds
  check before workers start. The index used for storage is bond count.
  No in-tree caller enabling this optional collection was found. The
  case uses sizes three and two to avoid the earlier
  [one-bond generation issue](fragment-generators.md).

## Verification and limits

The upstream statistics class constructs an empty HashSet with capacity
200 million. Its first insertion requires a large allocation even for
small molecules. For routine JUnit runs, a local reflection helper
replaces only the empty `hsIdCode` with an ordinary empty HashSet before
generation. The enclosing calculator exposes no statistics accessor.
The test restores both logging flags. A bounded child runs the CLI with
a below-limit molecule and records its output in a temporary directory.

The allocation workaround was checked separately with unmodified
instances under a 3 GiB heap. The five-row CLI input was CCNO, CCCC,
CCCCNNC, CC(C)C(C)O and CCO, with capacity argument 5. The pooled report
fix changed only the bond heading and the three count fields for CCNO
and CCCC. All three Java 8 examples were also checked across original,
individual and combined builds with the original allocation.

| Build | Characterization | Corrected expectations |
| --- | --- | --- |
| Pin 8b796f0e | 10/10 twice | 7/10 |
| Comparison 4a80692d | 10/10 | 7/10 |
| Combined 174e89ac | 10/10 | 7/10 |
| Each single change on comparison | — | 8/10 each |
| Both report changes together | — | 9/10 |
| All three changes on comparison | — | 10/10 |
| All three on combined, either order | — | 10/10 each |

The pin ran with one and four active processors. JUnit used assertions
and a 256 MiB heap. Adding the corrected fragment generator, pipeline,
fragment statistics and bond selection controls gave 28/28 on the
combined build with all three fixes. The two patch orders produced
identical sources. Large-fragment memory limits and statistical
estimation beyond the small graphs remain outside these checks.
