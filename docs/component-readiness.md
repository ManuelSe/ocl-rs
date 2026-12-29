# Independent review queue for Java components

See the [extended queue](#extended-review-queue-at-4c8a7d9) for the first eleven groups and [MDHIndexTables](#flexophore-index-tables) for the twelfth.

The [matched method panel](method-windows.md) now covers 48
dependency-free groups. The [full panel](method-panel.md) also checks
child processes and the two command-line programs. The [MMFF and prediction checks](leaf-behavior.md)
address the original review requests below for PeriodicTable, SortedPair
and ParameterizedStringList, including the helium comment and narrowing.
See [AtomicFloat](atomic-float.md) for the latest addition. Historical
tables describe their named snapshots.

## Initial seven groups

Snapshot at `fd0ef4f` on OpenChemLib `8b796f0e9e24d0e216baf42419806ed62f863ccf`.
These seven [scope groups](../reports/scope.json) have no declared component
dependencies. All 92 public callables have a [resolved test call](../inventory/test-api.json)
and an execution hit. The two signals can come from different tests.
The [API inventory](../inventory/generated.json) gives full signatures.
No component is signed off here. Rust remains blocked.

| Pinned source | Callables | Class lines | Branches | Targeted mutations detected |
|---|---:|---:|---:|---:|
| [ParameterizedStringList](../upstream/openchemlib/src/main/java/com/actelion/research/chem/prediction/ParameterizedStringList.java) | 5 | 8/8 | none | 1/1 |
| [SortedPair](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/SortedPair.java) | 5 | 20/21 | 18/20 | 1/1 |
| [PeriodicTable](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/PeriodicTable.java) | 2 | 23/25 | 33/36 | untested |
| [IsotopeHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsotopeHelper.java) | 4 | 16/16 | 10/10 | 2/2 |
| [Coordinates](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Coordinates.java) | 52 | 183/190 | 69/78 | 3/3 |
| [CanonizerBaseValue](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerBaseValue.java) | 6 | 35/35 | 17/18 | untested |
| [DescriptorEncoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorEncoder.java) | 18 | 270/276 | 119/128 | 2/2 |

Class counters include internal paths. See [domain coverage](../reports/domain-coverage.json)
and the local JaCoCo XML at `reports/local/jacoco.xml` for the unlisted PeriodicTable.
The [mutation report](../reports/domain-mutations.json) measures nine specific
changes across five classes. A hit anywhere in the suite counts.

## Small contracts to review first

**ParameterizedStringList.** [LookupPanelTest](../validation/java/src/test/java/LookupPanelTest.java)
checks the empty constructor, `add(String,int)`, `getSize()`, `getStringAt(int)`
and `getStringTypeAt(int)` after appends. IDCode, text and double have exact
tags 1, 2 and 3. Order, duplicates, null, empty and Unicode strings survive.
Tags 4 and −1 expose a two-bit mask. Review index failures and whether unpaired
UTF-16 surrogates belong in the compatibility contract. The list stores opaque
text. [CLogPPredictor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/prediction/CLogPPredictor.java#L287)
supplies the interpretation.

**SortedPair.** `SortedPair(int,int)` puts the larger index first.
[Separation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Separation.java#L66)
uses diagonal pairs too. [ElectrostaticTest](../validation/java/src/test/java/ElectrostaticTest.java)
checks 256 inputs yielding 136 distinct keys, reversal, null and type rejection,
lexicographic comparison, comma formatting and XOR hashing. The collision
(2,1) versus (3,0) must preserve both keys. The constant-hash mutant was caught.
Add self-equality and equal-first, unequal-second comparisons. Check signed
extremes before relying on comparator arithmetic.

## Conventions requiring reviewer judgment

**PeriodicTable.** [MmffDefaultsAuditTest](../validation/java/src/test/java/MmffDefaultsAuditTest.java)
samples main groups and the two transition ranges. `row(int)` gives zero-based
periods through xenon for [Dfsb](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Dfsb.java#L70).
[Bond](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Bond.java#L172)
uses `rowtm(int)` with hydrogen 0, otherwise one-based periods through xenon,
multiplied by ten for 21–30 and 39–48. Helium returns 1 while the comment says
2. Confirm the intended parameter key independently. Cover each boundary and
mutate 30/31. A zero fallback alone gives no evidence for supported chemistry.

**IsotopeHelper.** [LookupPanelTest](../validation/java/src/test/java/LookupPanelTest.java)
checks fresh `getIsotopeList(int)` arrays, `getAbsoluteMass(int,int)` and
`getNaturalPercentage(int,int)` against 2,922 source rows. Missing masses
yield NaN. Carbon-12 anchors the mass scale. [Peak-relative abundances](lookup-panel.md)
reach 100 in 83 blocks and remain zero in 26. Division by 100 and replacing
a missing mass with zero were detected. Review table provenance and vintage
before claiming independent numerical accuracy. Check valid atomic numbers
and [formula use](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolecularFormula.java#L328).

**Coordinates.** [CoordinateTest](../validation/java/src/test/java/CoordinateTest.java)
and its [derivations](coordinates.md) cover mutable x, y, z, allocating and
in-place operations, 16 directions, row-vector rotations, 31 signed torsions
and unfitted RMSD over the shorter array by default. The bounded examples
allow absolute error 2e−13 in Cartesian units or radians. The suite detects
reversed cross products, inverted torsion sign and a changed squared-cross
reflection threshold (0.05 in length to the fourth power). Review degenerate
and nonfinite inputs, signed zero and the distinction between strict L1
distance below 1e−6 for equality and exact lexicographic ordering. Cover
both zero normalizations, the zero second angle operand and both sides of
each box and comparison axis.

## Known discrepancies on the pin

**CanonizerBaseValue.** The constructor sizes the word array. `init(int)`
resets it and sets the atom returned by `getAtom()`. Distinguish accumulation
by `add(long)` from packing by `add(int,long)`. [CanonicalAuditTest](../validation/java/src/test/java/CanonicalAuditTest.java)
checks concatenation into 63-bit words. The pin loses bits in 496 of 3,969
field pairs. Review [canonical-001](canonical-audit.md), the 2,047/2,048-atom
identity boundary and persisted IDCode compatibility. Add a split-field
mutation and exercise the equal-word-count assertion in `compareTo`.
[PR 247](upstream-review.md) was merged upstream.

**DescriptorEncoder.** [CodecPanelTest](../validation/java/src/test/java/CodecPanelTest.java)
compares independently packed bytes before decoding, including 384 count
cases and 240 pair widths. [Six-bit layout](lookup-panel.md) covers right
padding and run compression. Both the altered pair header and altered minimum
width were detected. Exercise empty and truncated records separately from
encoded empty arrays. Review [descriptor-004](publication-audit.md) under
concurrent first use with separate instances. [PR 245](upstream-review.md)
was merged upstream. Safe publication alone cannot establish concurrent
reuse of a mutable encoder.

## Supplemental checks outside the baseline counters

On JDK 21 with assertions enabled, two fresh JVM runs of the six linked test
classes against the pin each passed 27 tests with zero skips. Passing includes
characterizations of pinned discrepancies. Run `python3 scripts/project.py test-java`
for the repository suite.

Additional one-off probes used the pin and `4a80692d978b4b6fa38967e702209d8f57c986aa`.
These observations are leads for regression tests. They carry no gate credit.

- Append i zero bits then j one bits for i,j in 1–63. Split the arbitrary
  precision integer 2^j − 1 by quotient and remainder at divisor
  2^max(0,i+j−63). The pin differed in 496 pairs and the second revision
  in zero. Unequal word counts triggered AssertionError on both.
- Both returned null for zero bytes in decode, decodeLong, decodeCounts,
  decodeIntArray, decodeIntArray2D and decodePairs, and for empty strings
  in the five available string forms.
- All 625 pair comparisons from the fourth Cartesian power of {int minimum,
  −1, 0, 1, int maximum} agreed with max-then-min order, equality and XOR.
  Null annotations retained minimum, zero and maximum integer tags.
- Both MMFF keys matched the implementation conventions above for 1–54
  and returned zero for −1, 0, 55 and 118. Isotope list lookup threw
  NullPointerException at 0 and ArrayIndexOutOfBoundsException at −1 and 110.
- All 125 integer triples in [−2,2]³ agreed with inclusive unit-box
  membership and ordering against the origin. The zero vector normalized
  to +x by copy with `unitC()` and in place with `unit()`. The angle of
  +x to zero returned 0.

## Follow-up on December 26

[BoundaryAuditTest](../validation/java/src/test/java/BoundaryAuditTest.java)
and [CanonicalAuditTest](../validation/java/src/test/java/CanonicalAuditTest.java)
now exercise rank widths, pair comparisons, empty descriptor inputs, MMFF
row keys, coordinate ordering, bounding boxes and zero-vector fallback.
The integrated [coverage report](../reports/domain-coverage.json) records
all lines of the seven classes and all branches except three in
DescriptorEncoder. The [rank split](canonical-audit.md) still fails on
the pin. Neither branch coverage nor the exploratory checks settle the
scientific questions above.

## Extended review queue at 4c8a7d9

The [scope report](../reports/scope.json) now lists eleven groups with
no declared dependencies and explicit calls and entries for every public
callable. The seven above account for 92 signatures. The additional four
bring the total to 120. Across these eleven classes the counters total
719/719 lines and 393/396 branches.

| Additional group | Callables | Class lines | Branches | Review focus |
|---|---:|---:|---:|---|
| [SortedStringList](ordered-keys.md) | 9 | 65/65 | 40/40 | Duplicate rejection and UTF-16 order |
| [SortedList](ordered-keys.md) | 15 | 68/68 | 46/46 | Comparator equivalence, negative gap encoding |
| [IntArrayComparator](radius-keys.md) | 2 | 11/11 | 16/16 | Prefixes, null last and signed extrema |
| [VDWRadii](radius-keys.md) | 2 | 4/4 | 4/4 | Missing measurements, fallback and direct array consumers |

### Three branches outside the integrated run

Inspect the source lines in [DescriptorEncoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorEncoder.java)
and their missing branch counters in the pinned JaCoCo XML.

- Line 61 checks the sentinel again after acquiring the monitor. The
  unobserved path needs another thread to publish between checks. The
  separate [first-use reproduction](publication-audit.md) demonstrates
  a publication hazard. It does not furnish this branch counter.
- Line 63 would fail the alphabet capacity assertion. Six bits fit the
  fixed 64-character alphabet.
- Line 435 handles width zero in the long overload. Its only caller at
  line 162 supplies 64. Zero-width integer fields use the int overload.

Retain all three in the denominator. The first warrants a concurrency
review. The other two would require changing constants or bypassing the
public call path on the pin. None of the eleven groups is approved.

## Flexophore index tables

[MDHIndexTables](flexophore-index.md) adds three calls without a
declared component dependency. This brings the total to 123 signatures
across twelve groups. The first sweep covered 39/39 lines and 11/12
branches. The remaining branch at line 56 returns an already created
instance. The consuming DistHist class still has uncovered methods.

The [cluster panel](flexophore-clusters.md) now also checks a repeated
lookup on one thread, reaching 12/12 branches in MDHIndexTables. The
twelve groups total 758/758 lines and 405/408 branches. No concurrency
claim follows from that identity check.
