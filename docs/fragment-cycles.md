# Relative stereo across a cycle of meso components

This is a further check of [canonical-group-010](review-groups.md).
The [probe](../validation/differential/RelativeFragmentCycles.java)
distinguishes a split in a canonical identifier from a change to the
set of absolute configurations that the identifier represents.

## Independent classes

Use two to four disconnected chains CH₃–(CHX)₄–CH₃. Each chain has a
different halogen X, in order F, Cl, Br and I. This labels the chains
without ordering the two ends of any one chain. These are synthetic
graphs with no assertion about stability or preparation.

For each of the four centres use the ordered neighbours left, halogen,
right, implicit H. Use one sign for both outside centres and one for
both inside centres. A reversal exchanges left and right at every site.
Thus reversing a chain complements the reversed four bits. Exactly two
meso forms remain. They are distinguished by agreement or disagreement
between the two signs. In a four-bit integer the two representatives
are 0 and 6.

For n components, give the outside pair of component j to group j and
the inside pair to group (j + 1) modulo n. All groups have the same
type. Check AND and OR separately with default canonicalization.
Flipping a group toggles agreement on its two incident components.
Hence the parity of the total number of disagreements cannot change.
Conversely, a sequence of adjacent flips along a path toggles just
its two ends. Pairing up any even set of components realizes that
change. There are exactly two classes within each type, with
2^(n−1) absolute alternatives each.

## Procedure

Compile the Java probe against the pin. Run the same bytecode on each
classpath. Use original for the two reference builds and corrected
for the isolated proposal and combined build.

```sh
javac -proc:none -cp "$PIN" -d "$OUT" validation/differential/RelativeFragmentCycles.java
java -ea -cp "$OUT:$PIN" RelativeFragmentCycles original
java -ea -cp "$OUT:$PARENT" RelativeFragmentCycles original
java -ea -cp "$OUT:$ISOLATED" RelativeFragmentCycles corrected
java -ea -cp "$OUT:$COMBINED" RelativeFragmentCycles corrected
```

Enumerate every starting pair of signs on each fragment. Cross all
component permutations with all group renamings at n = 2 and 3.
For n = 4 cross four specified permutations with those same four
renamings. Check the input after CIP preparation. Then decode the
IDCode without inventing coordinates. Reconstruct the ordered paths
from the methyl ends, verify the graph and translate the stored
parities using the permutation sign of the explicit neighbours.
Enumerate independent flips of the actual groups, preserving the type.
Reduce each path under reversal and compare complete alternative sets
with the independent result. A second decode uses default coordinates
and checks re-encoding.

When both signs are zero everywhere, also move the first component's
outside pair into its inner group. This forces agreement on that
component in every alternative. The damaged set must differ from the
prescribed one. The 112 controls span both types, all orders and names.

## Results

| Components | Drawings per type | Pin and parent IDs | Draft and combined IDs | Expected classes |
|---:|---:|---:|---:|---:|
| 2 | 64 | 4 | 2 | 2 |
| 3 | 2,304 | 8 | 2 | 2 |
| 4 | 4,096 | 16 | 2 | 2 |

Each build checked 12,928 drawings. The pin at 8b796f0e and review
parent 4a80692d split the two classes. The existing isolated draft
b91ead6a and combined tree d84ca23b matched the predicted partitions.
All builds preserved the absolute alternatives, separated the two
classes, ignored renumbering and re-encoded without drift.
The extra splits extend the existing relative stereo finding. The
test makes no claim about mixed group types, interchangeable components,
connected ring systems or the optional OR distinction.
