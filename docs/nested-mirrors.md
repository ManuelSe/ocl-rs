# Nested mirror partners and canonical identity

[NestedStereoTest](../validation/java/src/test/java/NestedStereoTest.java)
uses three levels of branch points above eight CH(F)CH3 ends. Each branch
has one incoming bond, a halogen and two children. Indices are assigned
before varying the traversal order. Exchanging either pair of children
and reversing that atom's marker preserves its configuration.

## Independent expectation

Record each terminal hand as one bit. At a branch with distinct children
there are two orientations. Their order records that choice. For identical
children the two orders coincide. Therefore each level squares the number
of distinct forms, from two to four to sixteen to 256. The center count is
the sum of child counts plus one exactly when the children differ.

Reflection flips every terminal bit and reverses the order at every
branch. A full key is fixed exactly when the right half is the reflected
left half. This gives 16 meso forms. The other 240 occur in mirror pairs.
This classification does not use CIP assignments or a toolkit identifier.
As a separate comparison, RDKit 2025.09.3 canonical isomeric SMILES were
compared with those of the drawings with every marker reversed. All 16
fixed keys and all 256 identities agreed in the three-order panel.

## Observed deviation

For chirality-005, shorten the example by leaving a methylene only
between the iodine-bearing and chlorine-bearing branches. Exchange
the two arms at the first iodine-bearing carbon and reverse its marker.
Two IDs result. The source configurations are absolute.

In the regular three-order panel the pin produces 257 IDs. It misses
25 meso assignments and reports two possible forms for one other
drawing. Decoding the additional ID produces three relative centers.
At two levels all 16 identities are retained in all eight orders.

When both potential partners are disconnected after the current
fragment is excluded, the first can be chosen even when the next
stereocenters are incompatible. The first experimental correction
recovered the larger mirror but allowed overlapping temporary AND
groups. A second attempt required every center in the molecule to be
covered and failed with a separate chiral component. The proposed
correction skips duplicate normalization only inside a containing
absolute fragment. Eight spacer patterns were checked with no spectator,
water and a separate CHBrClF center, each in 128 orders.

## Complete sweep

Compile [NestedMirrorSweep](../validation/differential/NestedMirrorSweep.java)
and NestedStereoTest with Java 21, JUnit Platform standalone and the
OCL JAR on the classpath. Run with assertions enabled. stdout is a
tab-separated row per drawing after the header. stderr summarizes
exceptions to the independent expectations. Example with jar locations
provided as environment variables follows.

```sh
out=$(mktemp -d)
javac -proc:none -d "$out" -cp "$JUNIT:$OCL" \
  validation/java/src/test/java/NestedStereoTest.java \
  validation/differential/NestedMirrorSweep.java
java -ea -cp "$out:$JUNIT:$OCL" NestedMirrorSweep > "$out/sweep.tsv"
sha256sum "$out/sweep.tsv"
```

| 32,768 drawings | Pin and 4a80692d | Isolated and combined correction |
| --- | ---: | ---: |
| Distinct IDs | 258 | 256 |
| Wrong category or count | 1,024 | 0 |
| ID differs from first order | 32 | 0 |
| IDs with a changed decoded result | 2 | 0 |
| IDs with relative groups on decoding | 2 | 0 |

The first-order IDs survived for every key. Only extra IDs from keys
105 and 150 disappeared. The pinned and unmodified comparison TSVs
both hash to `cfc6b2f4c03abbe3b4c3867b0a8e2bbfeca0a220d8492df36fcaf89b4f6d82cc`.
The isolated and 451-proposal TSVs both hash to
`1857dea2368461bfa0fe9b95a21487a7b79d137072a5fb5cbd78cee023066a36`.
The result is limited to this family. Cycles, unspecified stereo and
mixed enhanced stereo groups still need independent review.
