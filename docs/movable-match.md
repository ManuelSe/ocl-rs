# Movable atom matching after edits

[StructureMovableMatchTest](../validation/java/src/test/java/StructureMovableMatchTest.java)
records a false positive and a false negative for the public
`StructureCalculator.getFragmentMatches` method. The N–O query is
directional only through the element types. In the target, the nitrogen
and ¹⁸O are movable. ¹⁷O is rigid. Exactly one N–O bond is present.
Only a bond to ¹⁸O can satisfy this query. The atom masses distinguish
the sites in the test and are not query constraints.

The lookup of the movable count may sort the atoms after neighbours
have been prepared. The resulting atom indices refer to different
neighbours. The bond endpoints, read directly from the graph, still
identify the correct site. The error persists in both query directions
with neighbours, rings, CIP and all helpers. Sorting **before** rebuilding
helpers restores the correct matches. Controls include carbon as a
wildcard, an unflagged movable atom, overlapping rigid and ligand flags,
all rigid atoms and an empty target.

## Order and cache interaction

[MovableSelectionSweep](../validation/differential/MovableSelectionSweep.java)
enumerates six insertion orders, eight masks, two possible bonded
oxygens, three helper levels and two cache histories. The warm case
requests the movable count before copying in the third atom. Atom maps
identify the atoms even if they were reordered at that point. The
expected result is determined by the two endpoint bits of the input
mask. A returned pair must identify those exact endpoints. The order
comparison starts immediately before matching.

```sh
tmp=$(mktemp -d)
javac -proc:none -cp "$OCL_JAR" -d "$tmp" validation/differential/MovableSelectionSweep.java
java -ea -cp "$tmp:$OCL_JAR" MovableSelectionSweep >"$tmp/panel"
awk '{print $6, $7}' "$tmp/panel" | sort | uniq -c
```

| Build | Correct | False hits | Misses | Target reordered |
| --- | ---: | ---: | ---: | ---: |
| Pin 8b796f0e, release fca222ea or parent 4a80692d | 492 | 12 | 72 | 180 |
| Parent with molecule3d-005 or molecule3d-group-001, or combined d7b712ed4 | 504 | 24 | 48 | 252 |
| Each of the six above with structureselection-001 | 576 | 0 | 0 | 0 |

Comparing the individual rows shows that invalidating the cached count
after append fixes 24 misses but turns 12 previously correct results
into false hits. The invalidation is needed for other consumers of the
count. The proposed matcher enumerates non-rigid indices once instead.
This keeps the original indices, including for callers that previously
observed a sorted target. It uses linear temporary storage and preserves
the existing wildcard and bond order conventions. Callers still need
to prepare helpers. No library call site was found outside this public
entry point. The panel measures a particular risk, not its prevalence.

All three observation tests passed on the pin twice and on the release,
parent and combined build. The corrected expectations fail at
`swappedOxygens` without the matcher patch and pass on all six patched
builds. The six existing StructureSelectionTest controls also passed
on the patched combined build with their corrected expectations.

## Reusing a cleared destination

During review of the same [Molecule3D](molecule3d.md) group, a second
integration check was run in isolation. Set a carbon rigid, assign it
a name and a partial charge, clear the molecule and use a plain
`StereoMolecule` as the source of `copyAtom` to insert oxygen. On the
parent the call to clear recurses. After just the recursion correction,
the new oxygen inherits all three fields. This copy path bypasses the
usual initialization in `Molecule3D.addAtom`. The proposed addition to
the clear correction resets flags, partial charges and information
slots across the allocated capacity, including previously deleted
positions. The cost is linear in capacity.

The reuse check covered atom copy, molecule addition, whole copy and
both atom and bond selections. An oxygen-18 label survived all five.
Direct addition, a typed source, repeated clearing and preservation of
the original source were controls. With the extended reset and matcher
change, 11 focused tests and all 576 search cases passed on both the
isolated group and combined build. The reset check concerns explicit
clearing only. These are local proposal checks pending review.

[Molecule3dReuseTest](../validation/java/src/test/java/Molecule3dReuseTest.java)
pins the exact `StackOverflowError` for a grown destination and a copy.
Both checks passed on the pin twice, the release and parent. The
corrected typed path also requires the atom-transfer fix for the PPP
array. After a typed transfer, editing the destination's atom name and
PPP values and clearing again must leave the source unchanged. This
checks array independence after `copyAtom`. Clearing a copy made by the
constructor must drop its references without changing the original
array contents. The constructor's existing shallow copy of nested
values is outside the change. With the matcher fix but without the
extended reset, 10 of the 11 corrected checks pass in each group.
The remaining failure is `Molecule3dReuseTest.plainSource`, which sees
flags 129 where zero is expected.

The negative run on the pin initially stopped at the unhandled stack
overflow because the truncated JVM stack had no test frame. The corrected
path uses `assertDoesNotThrow` on each clear call to identify the exact
test site. The pin still requires the exact exception type. No stack
limit, expected product or comparison rule was changed.
