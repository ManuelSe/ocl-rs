# Relative configurations behind the 448 remaining comparisons

The [single-group sweep](canonizer-api.md) found 448 directed differences
after the change in [#329](https://github.com/Actelion/openchemlib/pull/329).
All 448 were reproduced from independently constructed 3D coordinates.
**The two different IDs still describe the same pair of configurations**
in every such case. This can split exact-identity lookups or deduplication.
There was no observed loss of configuration information in those IDs. A
further ranking experiment is incomplete and remains outside the PR.

## Two minimal witnesses

[RelativeOrbit](../validation/regression/RelativeOrbit.java) builds
Cl–(CHF)ₙ–Cl with explicit fluorine branches and implicit H. At each
site use the ordered neighbours left, F, right, H. Each bit of s specifies
the local handedness in that order. Membership mask g selects the sites
in one relative group. Site zero is the first carbon from the left.
All other sites are absolute. The two alternatives are s and s XOR g.
Exchanging them leaves their unordered pair unchanged, whether both are
present (AND) or one is present (OR). The type is kept separate. See the
[Molecule ESR contract](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3766-L3774)
and [Canonizer's explicit default OR equivalence](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L84-L91).
Neither opt-in OR distinction nor absolute enantiomer normalization is used.

The coloured path has just two traversals. Reversal exchanges left and
right at **every** carbon, so reverse the bit string and complement it.
The smaller of these two integers names an absolute configuration here.
Apply this operation separately to each alternative before sorting the
pair. A bare complement generally represents a different absolute
configuration. An arbitrary permutation of equal-element sites is invalid.

| n | Input s values | Input g | Decoded (s, g) on #329 | Absolute alternatives after traversal |
| --- | --- | --- | --- | --- |
| 3 | 0 and 2 | 2 | (0,5) and (2,5) | {0,2} in both |
| 4 | 0 and 6 | 6 | (0,9) and (6,9) | {0,6} in both |

For n = 3 the outer sites in these drawings give enantiomorphic arms
at the middle. Its configuration is meaningful despite possible
pseudoasymmetry. Inverting only that middle site exchanges two
diastereomeric alternatives. In the decoded version, toggling both ends
has the same effect up to reversal. For n = 4 each site has arms of
different lengths, so the two inner sites unambiguously carry the group.
The two ungrouped ends stay fixed. Inverting either inner site alone,
or either end alone, yields a different pair. All eight single-flip
controls across AND and OR gave distinct IDs. The four-site case also
rules out an explanation specific to a single-member group.

## Independent reconstruction and controls

The backbone coordinates are (i, i mod 2, 0), starting at i = 0 for
the left Cl. Place each F directly above or below its carbon. The signed
determinant of the vectors from the left neighbour to F, right and centre
is 2 × (−1)ⁱ⁻¹ × z. The sign determines the tag. The fixture tests local
orientation only. No conformer model or SMILES parser generates the input.

Only an odd-length path can have two equal arms at a carbon. Reading both
arms outwards reverses one traversal, so complementary opposite tags at
every pair give identical arms. Exclude that redundant middle site by
excluding such drawings on either side. Equal opposite tags throughout
give enantiomorphic arms. A mixture gives diastereomorphic arms. These
tests concern ligand interchange and avoid depending on a library's
choice of pseudo flags or CIP names.

| Arm types for the two drawings | Directed failures on #329 |
| --- | ---: |
| Even length, no midpoint | 208 |
| Enantiomorphic on both sides | 112 |
| Diastereomorphic on both sides | 64 |
| Enantiomorphic to diastereomorphic | 32 |
| Diastereomorphic to enantiomorphic | 32 |

Before encoding, the probe verifies local parity, group type, group number
and site membership after CIP preparation on a separate copy. It encodes
fresh molecules and compares traversal reversal and a cyclic permutation
of atom and bond storage. For each ID it decodes without coordinate
invention, follows the carbon chain from a chlorine and corrects the
index-based parity by the number of inversions in (left, F, right).
The decoded group can move. Its resulting unordered pair must match the
independently calculated input pair. The parser supplies the decoded
fields, so this does not independently certify the wire format.

The pin 8b796f0e, release fca222ead and parent 4a80692d9 had 752 directed
inversion failures in 9,696 eligible starts. The paired #329 changes on
the parent and canonical-006 alone had 448. All eligible IDs matched the 21,328-row
SMILES capture for the same overlay. All five builds gave zero reversed-traversal differences,
zero storage-permutation differences, zero mismatches of input or decoded
configurations and zero IDs shared by distinct pairs within a size and
group type. Directed counts include both starts. Symmetry can further
relate starts, so halving a count does not count unique substances.

## Source diagnosis and rejected shortcuts

Tracing [Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L370-L447)
on the two witnesses shows the meso helper putting the absolute ends in a
new group and removing the lower-ranked group containing the middle sites.
The surviving group has tied ranks with opposite parities. There is no
unanimous orientation for #329 to choose. At n = 3 the middle parity is
initially unavailable. At n = 4 both middle parities are available and
opposite. Their values are exchanged by inversion.

In [the recursive ranking loop](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L957-L1039)
the guard on unresolved parities is commented out. Raw, still unnormalized
endpoint parities can split ranks before the absolute middle determines
orientation. Group normalization later cannot undo that rank choice.
The five-site all-relative example (g = 31, s = 1 versus 30) takes another
path. The group stays intact, but the central site's parity is unavailable
in the first round. The outermost rank pair has unanimous parity while
the inner pair is opposed. The implementation waits for every member,
allowing the unresolved group's drawn orientation into ranking.

In scratch, simply restoring the guard reduced the 448 to 32 but left
144 eligible starts with missing encoded stereocenters and produced
cross-configuration collisions. That change is unsafe. A second experiment
used only provisional ranking values. It oriented pending groups by their
highest unanimous known rank when possible. Otherwise it withheld their
parity for one round if a tied pair of known opposite absolute parities
could split ranks. It left final parity assignment to the existing algorithm.

- In the full SMILES sweep this changed 184 IDs and reduced 448 differences
  to 80 with no newly failing inversions or previously equal IDs split.
  The independent 3D controls and decoded pairs all passed. The three-site
  witness remains unresolved. The four-site witness was corrected.
- In a separate 77,712-start AND panel of length 7 and 8, directed
  differences fell from 2,528 to 128. Both builds preserved traversal
  reversal and all decoded alternatives. This longer panel omits cyclic
  storage permutations.
- An exploratory 20,576-start test with two disjoint AND groups, length
  4 through 6, inverted the lower numeric group mask. Differences fell
  from 748 to 608. Neither build merged unequal configuration sets in
  that panel.

The experiment looks for an absolute split anywhere in the molecule.
A split in an unrelated component need not orient the pending group.
The test space does not establish general safety on disconnected graphs,
rings, mixed AND/OR semantics, axes or arbitrary ranking ties. Existing
stored IDs may change. Keep #329 limited and the residual issue open.

## Replay

Use Java 21 with a pinned JAR and the desired overlay first on the runtime
classpath. Use 752 in place of 448 on unchanged builds. The second
argument to the numbered replay is optional and checks agreement with the
corresponding direct and warmed TSV from the single-group sweep.

```sh
mkdir -p "$OUT"
javac -cp "$PIN" -d "$OUT" validation/regression/RelativeOrbit.java
java -ea -cp "$OUT:$CP" RelativeOrbit mini
java -ea -Xmx320m -cp "$OUT:$CP" RelativeOrbit 448 "$TSV"
java -ea -Xmx320m -cp "$OUT:$CP" RelativeOrbit extended
```

The numeric mode checks an observed discrepancy count alongside invariant
assertions. The extended mode reports the inversion count and checks the
invariants. The exploratory ranking variants remain local and are excluded
from the reference builds.
