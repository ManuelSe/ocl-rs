# Flexophore point identity after selection and reordering

## hidden-007

[VisibleModeTest](../validation/java/src/test/java/VisibleModeTest.java)
uses formamide, O=C–N, with an explicit carbonyl acceptor and amide donor.
The label is supplied by the caller. No feature predictor or conformer
generator is involved. The backing molecule is connected and supplied on
both paths. Hide the nitrogen and obtain the deep copy with
`MolDistHistVizHiddenPPPoints.getMolDistHistVizSkipHidden()`. The oxygen
still belongs to atom zero and carries the acceptor ID. Its classification
changes from true to false. Leaving both points visible reproduces the loss
without any deletion or renumbering.

The destination constructor defaults to soft interaction types. Adding
a point then replaces its mode with the destination mode, so acceptor
ID zero is read as an atom type. The proposed correction sets the mode
before adding any points. The standalone change includes the same getter
as the [subfragment change](subflexophores.md). Merging these changes
leaves a single getter. The soft-mode control retains each site's type,
original atom and applicable donor or acceptor behavior. This review
does not infer a hard-mode wire format for compact descriptors.

## vizhelper-004

[VisibleWeightTest](../validation/java/src/test/java/VisibleWeightTest.java)
uses one point per atom of formamide. Assign the oxygen category 2
(mandatory), carbon category 1 (normal) and nitrogen category 0 (low).
Exchange the oxygen and nitrogen with the public `swapNodes` method
before calling `MolDistHistVizHelper.setWeightsFromCategory`. The oxygen
receives weight 0.5 while the nitrogen receives weight 2 and becomes
mandatory. The atom indices and input categories are unchanged.

The helper reads the category from the correct atom but writes to
`PPNodeViz.getIndex()`. This field can still designate a point's position
before the swap. The documentation of `createNodeIndex()` describes the
field as a way to track points. The correction uses the current list
position for both writes and leaves the tracking index alone. The existing
proposal for compacting original atom indices operates on the input side
of this same helper. Its change and the output correction merge cleanly.

Plain, hidden and fragment descriptors are covered. The helper is applied
twice. A separate carbon weight of 2.5 and a pre-existing mandatory mark
survive. Calling `canonize()` twice before assignment restores the slot
indices on the parent and serves as a control. Category assignment is
documented against the molecule's atoms. No prerequisite to canonicalize
the descriptor after a public swap was found.

Both findings are proposed as S2-B. The outcomes affect a feature label or
query constraint through public operations. No direct production calls to
either affected operation were found in the reviewed upstream Java sources.
External usage frequency and maintainer intent remain open.

## Interactions

[VisiblePointPaths](../validation/differential/VisiblePointPaths.java) uses
three labeled sites of O=C(N)C[NH₃⁺] at original atoms 0, 2 and 4. Hard
labels are acceptor, donor and positive charge. Soft labels are sp² O,
sp² N and sp³ N. Synthetic histograms put 100 samples at bins 5, 8 and
6 for the three pairs. These are bookkeeping fixtures. All six orders
and seven nonempty visible subsets are tested for both modes. The
required point is the lowest numbered selected site. The three weights
are 1.5, 2 and 2.5. Fresh annotations separate failures during swaps
from failures during projection.

Two selection routes must agree on points and histograms. The fragment
also identifies its parent slots. A twin with changed coordinates and
display mapping must have the same key. Changing a distance histogram
must distinguish it. The soft path supplies atom rows before compact
copying. Mutating a copied row must leave the source intact. A deliberately
mismatched final point tests the merge diagnostic without changing the
source edge. Separate trials assign each distinct pair of mandatory and
low sites before two canonicalizations, protecting the third site's
external weight.

| Bit | Local proposal on parent `4a80692d978b` | Revision |
| --- | --- | --- |
| 1 | hidden-group-006 | `410d29fb2dfc` |
| 2 | subflex-group-002 | `fdcc189a9ad6` |
| 4 | moldisthist-group-001 | `1ed16b7d67ab` |
| 8 | moldisthist-006 | `2c46774755a6` |
| 16 | clusterkey-group-001 | `224e129b4518` |

All 32 subsets gave identical edited Java files in forward and reverse
application order. Each ran with and without vizhelper-004. Masks 0, 1,
2, 3, 7 and 31 also ran with hidden-007, again with and without the
weight correction. Two pin runs (`8b796f0e9e24`), release `fca222ead6ce`
and the combined review tree `862fdcf2d617` before and after both fixes
bring the total to 81 runs. They produced 243,624 checks and 52,644
expected mismatches on builds missing changes. These counts include
repeated comparisons. Row ownership is tested only if the copy has rows.

| Build | Checks | Mismatches |
| --- | ---: | ---: |
| Pin, release or unmodified parent | 2,988 | 1,208 |
| Five proposals together | 3,030 | 228 |
| Combined review tree before the two corrections | 3,030 | 228 |
| Five proposals and both corrections | 3,030 | 0 |
| Combined review tree with only the two affected classes replaced | 3,030 | 0 |

The last 228 mismatches comprise 72 mode losses, 60 incorrect category
assignments, 48 overwritten external weights and 48 incorrect mandatory
or high-weight associations after canonicalization. Two stages depend on
paired corrections. Keeping visible weights through compact projection
requires the hidden and subfragment changes. Retaining the newly assigned
mandatory point through canonicalization requires both the slot correction
and the subfragment change that moves mandatory marks with their points.
The two new fixes independently restore the immediate public operations.

Review hidden-007 alongside hidden and subfragment copying. Review
vizhelper-004 with the category helper changes in `f8a6114711d9`. Compact
copying, mismatched merge diagnostics and equality can be tested and
reviewed independently. The observed cases establish no additional
dependency among those three.

## Replay

Use JDK 21. Set `CP` to a reference jar or to compiled candidate classes
followed by their parent jar. The output gives the path, checks and
mismatches. Omit `observe` to require zero mismatches.

```bash
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/VisiblePointPaths.java
java -ea -Xmx256m -cp "$out:$CP" VisiblePointPaths observe
```

The focused JUnit panel includes VisibleModeTest, VisibleWeightTest,
HiddenPointTest, VisibilityDestinationTest, SubFlexophoreTest,
ClusterMembershipTest, MolDistHistVizHelperTest and HistogramGraphTest.
All 79 methods passed on the pin, release and snapshot with recorded
expectations. For candidate comparisons, temporary copies of the tests
had `PIN = false`. The combined review tree passed 77/79 before and 79/79
after the two proposed corrections. Only `hardProjection` and `swapped`
changed outcome. Both new test pairs also passed with their respective
isolated fixes against all three parents. The two Java 8 reproductions
were checked on each parent, each isolated change and the paired pools.
Full-suite verification and scientific review remain separate.
