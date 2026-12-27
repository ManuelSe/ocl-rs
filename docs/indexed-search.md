# Indexed substructure search

[IndexedSearchTest](../validation/java/src/test/java/IndexedSearchTest.java)
contains 15 tests on the Java pin `8b796f0e9e24d0e216baf42419806ed62f863ccf`.
Run `python3 scripts/project.py test-java` after inventory integration.
The targets are [SSSearcherWithIndex](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/SSSearcherWithIndex.java),
its [graph matcher](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/SSSearcher.java)
and the optional [AllFragFp handler](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/DescriptorHandlerAllFragmentsFP.java).
The synthetic structures require no external data.

## Search expectations

- Eight query and target pairs cover single bonds in a path, star, cycle and
  disconnected graph, C–O in both directions, a carbonyl and disconnected
  C and N. Count each matching C–C edge twice for ordered embeddings and
  once for overlapping matches. A C–O bond has just one compatible orientation.
  The wrong order and disconnected atoms cannot supply the requested bond.
- Each side is supplied as a molecule, IDCode string or IDCode bytes, with
  and without a precomputed fingerprint. Cross all six routes on both sides
  for the current long and deprecated int representations. These 576 settings
  use matching word widths. Compare screening, direct and indexed counts,
  and the lazy target accessor. Compare identities with an explicit Canonizer
  because decoded molecules may have no coordinates. Retain input object
  identity for the molecule overload.
- For each of 512 positions, a single bit missing from the target must identify
  the corresponding 32- or 64-bit block and stop the search before a graph
  is needed. Equal keys pass the screen. Two narrow words must reproduce the
  corresponding wide word with the first in the high half. Missing targets,
  repeated setter calls and restart after stop are covered.
- Check all 16 masks of the four-atom star across the 12 setter routes.
  Masking the centre removes every embedding. Otherwise each unmasked
  leaf allows two orientations. Verify the returned indices, bonds,
  uniqueness and unchanged mask. In cyclopropane all three bonds share a
  symmetry class. The counts in existence, first, separated, overlapping,
  rigorous and unique mode are 1, 1, 1, 3, 6 and 1.
- Exclude each of the six carbon positions of benzene in turn. Five
  consecutive aromatic carbons remain. Pyridine satisfies the path without
  the excluded closure. Benzene supplies the forbidden closure, pyrazine
  has too few carbons and cyclohexane lacks aromatic bonds. The query must
  retain its atoms, bonds and exclusion flag after both index builders.
  Check cyclic invariance and unit self-similarity at both word widths.

## Discrepancies

### indexed-001 · Constructor match flags

`constructorMode` starts a fresh search for each count. With atomic mass or
charge matching requested, the unindexed count still accepts unspecified C
against carbon-13 methane or neutral N against ammonium. In the opposite
direction, allowing a double bond to match a delocalized bond still gives
zero for C=C in benzene. The six bonds give six overlapping matches and
twelve directed matches. Greedy separation permits either two or three
disjoint bonds. `modeControls` checks explicit flags, indexed counts and
existence with and without screening.

The one-argument unindexed count hard-codes the global match flags.
Forwarding the constructor flags corrects the first call. This requires
neither the matcher reuse of [search-001](search.md) nor the count-mode
transition of [substructure-001](substructure-audit.md).

### indexed-002 · Static key access before construction

`coldKeyAccess` loads a fresh copy of the class for each boundary. The count
is 512 but retrieving key 0 or 511 throws NullPointerException until a
searcher has been constructed. Those keys have three and two atoms
respectively. Sharing the synchronized initializer with the static accessor
removes this ordering dependency. `keyControls` compares all 512 keys with
their decoded IDCodes and checks both out-of-range boundaries.

### indexed-003 · Case and validity of hexadecimal digits

`hexDigits` observes 42 for the final digit a, 16 for G and 10 for a colon.
The value of a must be 10. The proposed readers reject invalid ASCII digits
with null, matching the existing invalid-length convention. Both String and
byte input are covered at both word widths, including the legacy FFP512
descriptor decoding path. `uppercaseControls` checks every valid uppercase
digit at every position. An additional local sweep substituted each byte
0 through 255 in each of 16 positions of an otherwise zero word. The pin
misread 90 of 352 valid spellings and accepted all 3,744 invalid ones.
After correction all agreed with the ASCII hexadecimal alphabet.

### indexed-004 · Isolated query atoms in AllFragFp screening

`isolatedQueryAtoms` requires one match for N in formamide, two for C in
ethane, one for O in dimethyl ether and two for Cl in dichloromethane.
Two disconnected queries also exercise mixed isolated and bonded atoms.
The graph search finds the expected atoms. Screening rejects all six cases
because AllFragFp adds an element bit only for an isolated atom. A query
atom may have neighbours in the target. `allFragmentControls` covers an
explicit ban on extra neighbours, isolated targets, bonding and no-hit cases.

The proposed searcher clears unsafe requirements on a private copy of the
query index and retains the specific element bit for an explicitly isolated
atom. No fingerprint generation, similarity calculation or caller-owned
array is changed. A cached AllFragFp query supplied as IDCode is decoded
when set. The graph search may need to check more candidates. In a local
sweep over every C/N/O chain of length one through five, each of three
singleton queries was tried both unrestricted and with additional neighbours
forbidden. Count the target atoms of the requested element and, when
restricted, require a one-atom chain. On 2,178 cases the change corrected
893 wrong counts. Negative cases reaching graph verification increased
from 7 to 193. No corresponding claim is made for arbitrary descriptors.

### indexed-005 · Ring size inferred through an excluded atom

`excludedRingSize` removes one carbon of a saturated n-membered ring from
the required subgraph. The remaining path fits exactly once in a chain
of length n−1 and twice in a chain of length n. The excluded atom cannot
close either path. Both graph and indexed search return zero for sizes
three through seven. The fingerprint screen passes. A second intact
three-membered ring is tested separately. `closureControls` verifies a
forbidden carbon closure, an allowed nitrogen closure, a short chain,
an eight-membered example and an explicit ring-size requirement.

In SSSearcher the inferred ring sizes were taken from the full query even
after the reduced atom and bond features were restored. Mapping the inferred
sizes from the reduced query as well fixes the path tests. The exclusion
step and explicit query flags remain in place. A local sweep crossed every
excluded position at sizes 3 through 10 with neighbour, ring, parity, CIP
and all-helper preparation. The five targets were chains of lengths n−1,
n and n−2, a nitrogen closure and a carbon closure. Of 1,300 cases per
build, 250 had the wrong count before the change and none afterwards.

## Scope and checks

The focused pin run with JaCoCo 0.8.13 covered all 41 compiled methods,
286 executable lines and 178 branches of SSSearcherWithIndex. All 38
public constructor and method signatures are represented in the source
mapping. Neither mixed-width search inputs nor mismatched fingerprint
lengths are treated as a supported interchange format. No concurrent
cancellation guarantee is inferred from the restart control.

The three comparison points are the pin, 2026.12.2 (`fca222ea`) and the
`4a80692d` snapshot. The tracked tests preserve the pin observations.
The corrected expectations and draft examples were checked separately
against the unchanged and isolated patched classpaths. These comparisons
are engineering evidence pending independent review.

On each build the corrected suite detected all five witnesses on unchanged
code and exactly the other four on each isolated fix. With all corrections
applied, all 15 tests passed. Applying the patches in reverse order produced
identical Java source. All five draft examples were compiled from their
fenced text and run on each baseline, its isolated fix and the combined
classes. In a disposable pin copy, reversing the bit order within each
64-bit fingerprint word caused five of the 15 tests to fail.
