# Relative stereochemistry on nested branches

[RelativeMirrors](../validation/differential/RelativeMirrors.java) checks
the interaction between [relative parity](relative-parity-order.md) and
[mirror matching](nested-mirrors.md). These are supplemental probes for
canonical-008 through canonical-010 and chirality-005. Counts of open
findings and fast JUnit tests are unchanged.

## Why 24 classes are expected

Four CHF leaves are attached in pairs through methylene groups to two
chlorinated centres. The two arms meet at a carbon bearing Br and I.
Fix the order of the arms at each branch by its drawn configuration.
Exchanging its children and reversing the marker preserves that order.
The three branch points give eight traversals. Track a leaf by its path
in the original tree, independently of the indices after parsing.

For each of the three pairings of four leaves, choose either two AND
groups or two OR groups. A four-bit word records the terminal hands.
Inverting both members of either pair leaves its relative configuration
unchanged. The four independent combinations of inversions therefore give
four representatives of each class. The orbit key is the smallest word
among these four. Numeric labels carry no chemistry. The expected count
is 3 × 2 × (16 / 4) = 24. Each orbit is checked for splits and every
observed ID for collisions across orbits. The check also validates the
terminal parities and the equivalence relation between group members
before encoding. This expectation is specific to this family.

## Reproduction

Compile with Java 21, setting `JAR` to the build under test. Use
`observe` after the class name on the original builds for diagnostic
counts. The strict command below rejects any split, collision, unstable
round trip or change of group labels that affects identity.

```sh
classes=$(mktemp -d)
javac -proc:none -cp "$JAR" -d "$classes" validation/differential/RelativeMirrors.java
java -ea -Xmx384m -cp "$classes:$JAR" RelativeMirrors
```

Each run covers 3,072 inputs including four group numberings. Compare
labels within each traversal, and compare each traversal's first naming
to traversal zero for each of the four names. The two round trips use
invented coordinates and the original encoded coordinates respectively.

| Build | Label differences | Traversal differences | Unstable per coordinate option | IDs | Split orbits | Collisions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8b796f0e, 2026.12.2 and 4a80692d | 1,152 | 256 | 128 | 92 | 20 | 0 |
| Earlier three-part proposal 6cd51851 | 64 | 128 | 448 | 32 | 4 | 0 |
| Revised four-part proposal 8338529e | 0 | 0 | 0 | 24 | 0 | 0 |
| Combined tree c7951815 | 0 | 0 | 0 | 24 | 0 | 0 |

The earlier proposal reduced splits but increased round-trip errors.
Giving preliminary ranks less influence over the first meso choice
removed label dependence in a smaller screen. Some real centres were
still lost while rank ties were pending. Recovering these centres alone
left failures on another pairing. The revised proposal also orders the
relative groups before drawn parity during preliminary ranking and
checks the parity of the actual neighbour correspondence in a mirror
match. The protected helper constructor is preserved.

The new draft and combined tree also passed OrGroupPaths,
RelativeGroupChains, ThreeRelativeGroups and ReviewMirrors. The master
reference and accepted outputs remain unchanged. Broader fragment, ring,
axial, mixed absolute and relative cases and migration of stored IDs need
separate review. This is not independent scientific sign-off.
