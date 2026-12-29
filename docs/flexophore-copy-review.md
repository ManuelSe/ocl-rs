# Flexophore copies and parent indices

The [copy-chain probe](../validation/regression/FlexCopyChain.java) exercises
the public APIs behind [visual subsets](subflexophores.md) and compact
descriptors in one sequence. The visual path warrants a single review of
`moldisthist-group-003`, `moldisthist-group-007` and `subflex-group-001`.
Keep `moldisthist-group-001` separate. Its compact atom rows are independently
observable after encoding and copying, and self-copy has a different contract
question. Retain the member grades. In particular the evidence for a switched
mandatory point or wrong parent is stronger than the inference about the
intended treatment of self-copy. The panel tests ordinary distinct copies.

## Independent expectations

A synthetic chloride salt has a connected component `O=C(N)CC[NH2+]C`.
The four sites are oxygen, amide nitrogen, the carbon next to the carbonyl
in the chain and charged nitrogen. Their original atom indices are 1, 3, 4
and 6. The hard labels are supplied explicitly. Only the third site is
lipophilic and only the first has the acceptor label. Two independent ruler
fixtures place the sites at 0, 4, 6, 11 and 0, 4, 7, 12 half-ångström steps.
Absolute differences give the bins, with 50 samples per ruler. These abstract
tables exercise annotation bookkeeping without making a conformer prediction.

For each ordered three-site selection, the probe copies the parent into a
plain destination, extracts a fragment and checks that each parent slot has
the same atom as the point. It then assigns weights 1, 1.5, 2 and 2.5 by site,
requires the oxygen and lipophilic site when present, attaches both tables,
copies the fragment, swaps points and projects back to a compact graph.
Every point is identified by its original atom and type. The two axes of
each table, both directions of every edge and all weights and constraints
must refer to the same sites. Neither reordering the copy nor editing the
request may change the original. The fragment is explicitly annotated after
selection. The probe makes no assumption about inheriting a query's weights
when a new subset is created.

The selected connected path must have four atoms if the charged site is
absent, six if the lipophilic site is omitted, and five otherwise. Element,
charge and edge counts distinguish a shifted path from the intended tree.
The chloride and terminal methyl lie outside every path. For compact
storage the probe supplies atom rows after projection, as in
`DescriptorHandlerFlexophore.createDescriptor` with `includeNodeAtoms`.
The codec must preserve them independently of the interaction histograms.
A decode, copy and second codec pass check these rows and their ownership.
No assertion is made about storing hard mode or query weights in that wire
format. The matcher `ObjectiveBlurFlexophoreHardMatchUncovered` uses visual
copies and mandatory positions. The probe checks these inputs directly,
without inferring an effect size on an end-to-end score.

## Differential observations

The unchanged pin `8b796f0e`, release `fca222ead` and comparison parent
`4a80692d9` agreed. Four original review groups were overlaid on the parent
in all 16 combinations using these bit values.

| Bit | Original group | Members |
| --- | --- | --- |
| 1 | moldisthist-group-001 | 001, 002 |
| 2 | moldisthist-group-003 | 003, 004 |
| 4 | moldisthist-group-007 | 007, 008, 009 |
| 8 | subflex-group-001 | 001, 002 |
| 16 | Additional destination-copy hunk for subflex-001 | checked separately |

Each row below gives the number of selections with a mismatch. The required
bits describe the smallest passing combination observed across the original
16 builds, plus the reuse checks with the extra hunk. Counts in different
rows can refer to the same selection. They are not separate defects.

| Check | Unchanged | Required bits | All nine original fixes | With extension |
| --- | ---: | --- | ---: | ---: |
| Hard roles on plain target | 24/24 | 2 + 4 | 0 | 0 |
| Hard roles on mask copy | 24/24 | 2 + 8 | 0 | 0 |
| Hard roles after target copy and selection | 24/24 | 2 + 4 + 8 | 0 | 0 |
| Selection array independence | 24/24 | 8 | 0 | 0 |
| Parent mapping after swap | 20/24 | 8 | 0 | 0 |
| Copied annotations after swap | 24/24 | 2 + 4 | 0 | 0 |
| Source annotations after compact projection | 24/24 | 4 | 0 | 0 |
| Roles, mapping and annotations together | 24/24 | 2 + 4 + 8 | 0 | 0 |
| Copied compact atom rows | 24/24 | 1 | 0 | 0 |
| Selected path | 24/24 | 4 | 0 | 0 |
| Copy into another fragment | 18/18 | 8 + 16 | 18 | 0 |

The original path failures include 12 index exceptions in
`StructureCalculator.getAtomsOnPath`. Recanonicalization can undo a temporary
permutation, so the swapped state must also be checked before projection.
Reversing application order of all nine patches gave identical Java sources.
The focused build and combined review build `union45` agreed before and after
the extra hunk. No new failures appeared on the tested combinations.

## Fragment destination extension

[FragmentDestinationTest](../validation/java/src/test/java/FragmentDestinationTest.java)
separates the inherited `copy(MolDistHistViz)` overload from `copy()`. The
former documents writing the source into the destination. The existing copy
constructor and no-argument copy both preserve the map. Yet copying parent
slots 1 and 2 into a fragment previously containing slots 0 and 1 leaves
the latter pair attached to the new points. A fresh fragment has no mapping
at all and a shorter source can leave a longer mapping. These occur even
with sorted input. No direct internal use of this destination overload on
two fragments was identified. Its production frequency is unknown. Treat
this as a linked B-confidence extension to the existing mapping review.

The proposed helper copies the fragment's private array directly and clears
unrelated mappings for plain or unmapped sources. It is package-private and
final because the base copy runs during construction. No subclass accessors
are called on a partially initialized destination. The existing public
getter still exposes the owned array. An external source subclass overriding
the copy method without calling the base implementation is outside this
check. The extension alone leaves 15/18 wrong assignments when selection has
already misordered the source. With the original index fix all 18 are right.

On pin, release, parent, the subflex pair, the three visual groups, all nine
fixes and union45, all four pinned checks passed before the extension and all
four corrected checks passed after it. Cross-running the expectations on the
parent and extended combined build failed exactly `freshFragment`,
`reusedFragment` and `unrelatedMapping`. The constructor, guarded subclass,
independent arrays and plain target control passed throughout.

## Replay

Compile with Java 21 against the pin. For comparison builds put the compiled
overlay ahead of its matching JAR in `CP`. Omit the mask to survey a new build.
Use 0 for the original pin, 14 for the original visual triple, 15 for union45,
30 for the extended visual triple, and 31 with compact copying included.

```sh
mkdir -p "$OUT"
javac -cp "$PIN" -d "$OUT" validation/regression/FlexCopyChain.java
java -ea -cp "$OUT:$CP" FlexCopyChain "$MASK"
```

For JUnit use the pinned file unchanged on the original builds and a temporary
copy with `PIN = false` on the extended builds. The probe supplies supplemental
evidence only. Central gate and proposal tracking are maintained separately.
