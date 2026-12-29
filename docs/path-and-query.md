# Recursive SMARTS, byte parsing and bond-order paths

These checks use the Java pin 8b796f0e. The two candidate corrections
are pending review. Neither changes the pin or the accepted observations.

## Atom transfer and byte ranges

[SmilesByteTest](../validation/java/src/test/java/SmilesByteTest.java)
uses a small subclass to exercise the protected token readers through
their extension API. As in `SmilesParser.parse`, each atom has a new
parser, the initial cursor is just past the first label character, and
the end offset is exclusive. Normal atoms go through `addParsedAtom`.
A positive recursive expression supplies a complete fragment instead.

The token checks cover two-letter halogens, hydrogen count, charge,
map number, both tetrahedral senses, the aromatic wildcard and a negative
element list. The temporary hydrogen label on methylammonium is checked
before transfer to the final molecule. The complete parser consumes the
label. A comma in the negative list is rejected by this reader. The
supported conjunction uses a semicolon. Malformed recursion is rejected.

The public byte overloads reuse a destination across a mapped chiral
molecule, a slice excluding two halides, a read without coordinates or
stereo, the opposite configuration and an unmapped chain. Reaction bytes
include a metal-ligand arrow in the reactant, two catalyst records and
a subsequent catalyst-free reaction. Arrow-only, missing-separator and
extra-separator controls must fail. See the [reaction tests](reaction-smiles.md)
for other mapping and stereo paths.

## Recursive group attachment (smiles-012)

[RecursiveGroupTest](../validation/java/src/test/java/RecursiveGroupTest.java)
compares explicit SMARTS and automatic detection with public `SSSearcher`
matches. In `N[$(C=O)]` the first atom of the recursive expression is
the carbonyl carbon. The nitrogen must be adjacent to it. Formamide
and N-methylacetamide qualify. The targets `NCC=O` and `N.C=O` do not.
The reverse spelling `[$(C=O)]N` and the ordinary query `N-C=O` agree.
An explicit dot permits separate components. Negative recursion excludes
amide nitrogens while retaining a more distant amine.

On the pin only the carbonyl bond survives when the recursive group
follows nitrogen. Both false positives are observed. The incoming bond
is attempted from the preceding atom to itself. The invalid bond index
also causes an array exception for `N~[$(C-O)]`. The proposed change
uses the first appended atom and records recursion as a SMARTS feature.
The latter keeps `isSmarts()` consistent with the atom reader, including
for a leading recursive expression. A subsequent ordinary read resets
detection. The any-bond case then accepts `NCO` and `N=CO` and rejects
`NCCO` and `N.CO`. Branch and continuation controls exercise both sides
of the attachment. General overlap between recursive and outer matches
is outside these checks.

## Path lifetime and bond orders (graphwalker-001)

[GraphWalkerTest](../validation/java/src/test/java/GraphWalkerTest.java)
uses the six possible paths of at least three atoms from the methyl end
of methylcyclobutane. The score is ten times path length in atoms plus
the final atom index. Paths cannot revisit an atom. Restricting the
first step from the substituted ring carbon to atom 4 leaves two paths.
The default callbacks accept the sole path in methanol with score zero.

A separate walk on NCCO accepts only an oxygen endpoint. After a hit
from N, the walk from carbon 1 towards N misses. Its score is NaN but
the original four-atom path is returned. A successful retry followed by
an unrestricted miss also leaves the last path. The proposal clears the
path on each search and initializes the score to the documented NaN.
An array saved by the caller before a retry remains unchanged.

The public `BondOrderCalculator` reuses a walker in `correctForgottenSP2`
and flips orders on any non-null path. Two disconnected synthetic groups
exercise this caller. Each centre has three neighbours in a plane at
120° intervals. In the first, two C–C distances are 1.52 Å and the third
ranges from 1.43 through 1.47 Å in steps of 0.01 Å. The second has two
C–F distances of 1.34 Å and a 1.37 Å carbon neighbour whose next bond
points out of plane. The centres are 8 Å apart. All input bonds are single.

The invariant is independence from the order and presence of the distant
group. The first group's short bond is assigned double in isolation and
when the distant group precedes it. Appending the distant group makes
the bond single on the pin at all five distances. With the correction
it stays double. At 1.34 and 1.52 Å the double and single assignments
respectively are stable in both orders. This synthetic comparison gives
no estimate of the frequency of this geometry in experimental structures.

[PdbBondGeometryTest](../validation/java/src/test/java/PdbBondGeometryTest.java)
also compares automatic and explicit connectivity on two carbon atoms.
At 3.6 Å neither procedure adds a bond. The current calculator assigns
single at 1.54 Å and double at 1.34 Å. The deprecated
`BondsCalculator.calculateBondOrders` leaves both single. Its terminal
atom classification and stricter promotion criteria differ from those
of its successor. The short-pair difference is retained as a legacy
observation. A two-atom input has no angular evidence and the old API
does not guarantee the same inference as its replacement. Both aromatic
ring overloads require all six edges of a carbon hexagon to be marked
before assigning a π bond at each carbon.

## Verification

The four classes passed 11/11 JUnit tests twice on the pin and once on
2026.12.2, 4a80692d and the prior combined build. Temporary incorrect
expectations failed all 11. The corrected tests on the pin, parent and
prior combined build failed only `previousPath` and `groupAttachment`.
Each isolated Java 8 patch passed its own class on 4a80692d. Both overlays
together passed 11/11 on the parent and prior combined build. The Java 8
examples gave the original results on all three unchanged builds and
the corrected results in isolation and combination.

Nine adjacent parser and search classes passed 76/76 on the pin before
and after both overlays. Replaying their pin expectations on 4a80692d
gave 70/76 both before and after the overlays. The same six pre-existing
changes appeared in both runs, namely `uniqueAfterOverlap`, `mixedStereo`,
`combinedBondModes`, `mappedAlanine`, `excludedElements` and `chargeSigns`.
See [search observations](substructure-audit.md) and
[SMILES observations](smiles-audit.md). The new tests add 28 previously
unmapped public calls. The parser diagnostic main, debug ligand selector
and unused constructor of the static utility remain outside this scope.
