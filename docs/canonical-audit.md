# Canonical ranking fields

[CanonicalAuditTest](../validation/java/src/test/java/CanonicalAuditTest.java)
records canonical-001 on the Java pin. Run
`python3 scripts/project.py test-java` after setup. The corrected test
in the review app uses the same two methods with the expected values
for wide fields. The independent expectation is exact bit concatenation.

## Boundary

[CanonizerBaseValue](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerBaseValue.java)
packs fields into 63-bit words in order. After 62 zero bits a 33-bit
field containing 2 places its high zero in the first word and the
remaining 32 bits in the second. The value must be [0,2]. On the pin it
is [0,0], indistinguishable from packing zero. Both inputs fit the
specified widths and use a fresh two-word buffer initialized with
the same atom. No molecule or helper arrays are involved.

When splitting a field the expression `(1 << bits) - 1` uses an int.
Only the lowest five bits of the shift count are used, so for 32 the
mask becomes zero. A long literal retains all six bits of the count.
With positive field widths through 63 the split can leave at most 62
bits in the next word. The existing exact-boundary path is unchanged.

## Checks

For every pair i,j from 1 through 63, append i zeros then j ones.
Construct the reference string directly and parse the first 63 bits
or fewer as binary, and the remaining string as a second word or zero.
Of 3,969 pairs, 496 differ exactly when i is less than 63 and i+j is
at least 95. All 3,473 other cases agree. These results matched on
8b796f0e, 24c640de and 45b1a43f. The patch on 24c640de and a class
override on 45b1a43f passed all pairs. The pinned test also checks
reuse, carry at the exact boundary, comparison and atom ownership.

The query example uses the field widths from the bond query pass in
[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java).
After a 12-bit atom rank, append six descending neighbor ranks with
23 query bits each. This occupies 222 bits, leaving 33 in the fourth
word. Changing the last query field from 0 to 2 should distinguish the
two rank keys. The pin compares them equal. This is a constructed
ranking input. No end-to-end molecular IDCode collision is claimed.

Adding the patched class to the previous combined comparison build
passed 326 portable methods with corrected expectations and reproduced
52 state traces and 36 pilot cases. Future ranks can differ where the
lost bits matter. The serialized format is unchanged.

## Molecular example added after the field test

Create a disconnected query with two C–C bonds, an SF₆ component and
a C/N chain. Draw the chain atoms with Java Random seed 47, using C
for true and N for false. Require one of the two C–C bonds to be in
a ring. Moving that constraint to the other component exchanges two
isomorphic orderings of the same query. It must preserve identity.

With 2,048 non-hydrogen atoms, 12-bit ranks and maximum degree six,
each C–C end is padded with five empty neighbor fields. The ring
constraint is in the last field. The two components get the same
symmetry rank on the pin and the IDCode changes after exchange.
[PR 247](https://github.com/Actelion/openchemlib/pull/247) distinguishes
the ranks and restores a single IDCode. This is a split of one query
across two IDs. Testing the same setup at 2,047 atoms gives 11-bit
ranks and matching IDs even before the fix.

The broader local sweep used both sizes, SF₄ and SF₆, no constraint,
ring or non-ring, and normal or stereo-suppressed symmetry ranking.
Of 24 comparisons, only the four constrained cases at 2,048 atoms and
degree six split on the pin and 45b1a43f. All 24 matched on the patch
and with the patched class loaded ahead of 45b1a43f. The committed
witness retains the ring requirement with normal symmetry ranking.

## Public IDCode path and helper settings

In a separate local check, replace the explicit Canonizer in the fixture
with two consecutive calls to `StereoMolecule.getIDCode()`. Compare the
results for the two component orders using a fresh molecule each time.
Before the first call, either request no helpers or call
`ensureHelperArrays` with one of `cHelperNeighbours`, `cHelperRingsSimple`,
`cHelperRings`, `cHelperParities`, `cHelperCIP`, `cHelperSymmetrySimple` or
`cHelperSymmetryStereoHeterotopicity`. Keep SF₆, both atom counts and
three choices of bond constraint (none, ring and non-ring).

All 48 comparisons per build gave repeatable IDs within each input.
The 16 constrained comparisons at 2,048 atoms split on both 8b796f0e
and 45b1a43f, regardless of helper preparation. No other comparison
split. All 48 matched on both the isolated patch and the combined
comparison build. The source of the split is rank packing even when
helper preparation is left to the public entry point.

## Second boundary with maximum degree four

Replace SF₆ by CF₄ and grow the same random chain to reach 8,191
and 8,192 total atoms. Leave helper preparation to `getIDCode()`.
Use the same three choices of bond constraint. At 8,191 atoms, the
13-bit rank and four 36-bit fields occupy 157 bits, leaving 31 in
the third word. With one extra atom the 14-bit rank and four 37-bit
fields occupy 162 bits, leaving 36 in that word.

The ring and non-ring cases both split at 8,192 atoms on 8b796f0e
and 45b1a43f. The other four cases matched. All six matched on
the patch. On all three builds `new IDCodeParser(false).getCompactMolecule(id)`
preserved the atom and bond counts, fragment flag and count and value of
bond constraints in each ordering. These artificial boundary cases do
not estimate how often such queries occur.

## Rank field boundaries

For all 3,969 ordered pairs of field widths from 1 to 63, pack two
all-ones fields. An independent arbitrary-precision concatenation gives
the expected 63-bit words. The pin disagrees on 496 splits where the
first field leaves space and the second field has at least 32 bits
left over. All pairs agree on the 2026.12.2 release. This is additional
evidence for canonical-001. It does not establish how often the defect
is reached from molecule canonicalization.
