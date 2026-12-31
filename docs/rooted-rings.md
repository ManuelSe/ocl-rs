# A single chlorine fixes the origin of a fluorinated ring

[RootedRingTest](../validation/java/src/test/java/RootedRingTest.java)
uses a saturated carbon ring of size n. Each carbon bears one H and
one halogen. Site zero has Cl, the others F. The 3D fixture puts the
ring in the xy plane with each substituent above or below. These are
stereochemical graph checks. No stability or preferred geometry is implied.

Let w be the binary word of heights. Reflection in the ring plane
complements every bit. A different choice of traversal exchanges
predecessor and successor at **every** carbon. As the chlorine fixes
the origin, the only other encoding of w is the complement of r(w),
where r fixes position zero and reverses positions 1 through n−1.
No word can be fixed by that action because bit zero would change.
This gives 2ⁿ⁻¹ identities. A mirror is superimposable exactly when
w = r(w). After dividing those words into pairs there are
2^floor(n/2) meso identities.

## The two positions on the axis

The sites fixed by r are zero and, for even n, its antipode. Suppose
that each exchanged pair has opposite signs. Changing every fixed
position together then leaves the identity unchanged. With odd n,
the single marker is redundant. With even n, changing either marker
alone gives a different identity. The pin reports pseudo flags at
the fixed sites in both cases, with zero parity at the lone site
and two nonzero parities in the paired case. The opposite-sign
condition differs from the equal signs that imply meso symmetry.

The SMILES check takes predecessor, substituent, successor and H as
the local order. The triple product of the first three vectors from
the carbon is positive for an upward substituent along the increasing
traversal. This gives @. The initial implicit H and the terminal ring
closure each introduce one odd permutation at their respective
sites. Reverse traversal flips all signs. The initial generator used
the opposite determinant sign. That negative control gave mismatches
on 1,800 of 2,032 traversals for sizes 3–9, exactly the chiral cases.
Repeat it by swapping @ and @@ in the two output strings in text().

## Reproduce

The three JUnit methods check the partitions, axis flags and closures
in the routine panel. The [larger sweep](../validation/differential/RootedSweep.java)
uses both directions and all words through size 12. Use Java 21,
the prepared classpath and the [RDKit comparison environment](chains.md).

```sh
CP=$(cat validation/java/target/cp)
mkdir -p "$WORK"
javac -proc:none -cp "$CP" -d "$WORK" validation/java/src/test/java/RootedRingTest.java validation/differential/RootedSweep.java
for flag in ea da
do
    java -"$flag" -Xmx512m -cp "$WORK:$BUILD:$CP" RootedSweep >"$WORK/$flag.tsv"
done
cmp "$WORK/ea.tsv" "$WORK/da.tsv"
.cache/comparison/bin/python scripts/rooted_sweep.py "$WORK/ea.tsv"
```

All six captures on the pin, master 46b34fc3 and combined tree b00f31fb
agreed byte for byte. Java IDCodes and RDKit canonical isomeric SMILES
gave the predicted partition. Both analyses gave the same [report](../reports/rooted-rings.json)
for 8,184 words, 4,092 identities and 186 meso identities. Removing
the unique chlorine introduces [additional symmetries](uniform-rings.md).
