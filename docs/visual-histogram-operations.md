# Visual Flexophore geometry, merging and atom weights

[MolDistHistVizHelperTest](../validation/java/src/test/java/MolDistHistVizHelperTest.java)
covers the public operations of
[MolDistHistVizHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistVizHelper.java).
The synthetic point types identify atoms independently of the conformer
and interaction-type generators. These checks concern geometry, indexing
and object ownership. They do not assess predictive quality.

Two conformers with distances of 2 and 5 Å contribute equally to bins
4 and 10 under the [half-ångström convention](distance-bins.md).
The input points are supplied in reverse type order. Their displayed
centres have mean (5, 2, 7). The helper creates a descriptor with no
backing molecule. Unequal conformer counts are rejected.

## vizhelper-001 — rigid translation

In a tetrahedron centred at C = (4, 2, 7), the F, Cl, Br and H vectors
from C are (1, 1, 1), (−1, 1, −1), (−1, −1, 1) and (1, −1, −1).
The two point centres at F and Cl have mean (4, 3, 7). Translation
must preserve the scalar triple product of the F, Cl and H vectors,
which is −4. This is an oriented volume check with no reliance on
an assigned CIP label.

- On the pin, ordinary explicit H stays at (5, 1, 6). The product
  becomes +2. D and T reach (1, −2, −1) and preserve the volume for
  all 12 translations per isotope. Repeated centering of a C–O pair
  is stable when its helpers have already been prepared.
- The array returned by `Molecule3D.getCoordinates()` stops at
  `getAtoms()`. That count can also be zero on a copy attached by
  `set(molecule)`. Neither atom of such a pair moves on the pin.
  Centering the helper's own point-only output throws after moving
  its points. An empty point list contaminates the molecule with NaNs.
- The candidate visits every explicit atom by index. It skips the
  molecular translation for a null molecule and leaves empty descriptors
  alone. Direct `getBarycenter` on zero points still produces NaNs.
  Sampled conformer distances and histograms are unchanged. This
  translation concerns displayed points and their backing molecule.

## vizhelper-002 — merge ownership

The normalized maxima of [60, 40, 0] and [20, 40, 40] are [43, 29, 29].
Each bin is rounded independently, hence the total of 101. Reversing
the list or repeating an input must preserve this result. An empty
list returns null. One input takes a separate copy path. A different
point sequence is rejected.

For two matching C–O inputs with a backing molecule, the pin rejects
atom index 1. The copied molecule attached by `set` has an unprepared
atom count when `realize` checks the indices. Without the molecule,
editing the merged point also edits the first input. Adding that point
to a descriptor in the default soft mode even resets hard point labels
on a merge that is later rejected.

The proposed multi-input path uses the molecule-aware constructor,
takes the mode from the first point and copies the points, including
any sampled conformer data. Tests check hard acceptor and donor roles,
independence of coordinates and the ability to reconstruct a histogram
from the merged multi-coordinate points. The checks assume corresponding
sites in matching order and a common mode. Alignment of repeated types,
mixing modes, and combining weights across descriptors remain unspecified.

## vizhelper-003 — categories after atom removal

The weight helper removes isolated sites on a temporary molecule before
checking the vector length. Despite the original parameter comment,
only a vector for the remaining prepared atoms is accepted. For an
isolated marker followed by O–C, categories [2, 0] refer to O then C.
Using the original index 1 gives oxygen a weight of 0.5 instead of 2
and loses its mandatory flag. Reading index 2 would exceed the array.

The test enumerates all 27 assignments on C–O–N, with either separate
points or C and O grouped. Mandatory (2) takes precedence over low (0),
then normal (1). The corresponding weights are 2, 0.5 and 1. With no
marker or a trailing marker all 108 cases pass. With a marker before
any of the three atoms all 162 cases throw on the pin. The candidate
composes the hydrogen and deletion maps on the temporary copy. It
also handles H–C–O attached before helper preparation. A reference
to a removed atom is rejected before earlier weights can be changed.

The existing length check and overlay behavior are retained. History
`d4414b41` documents the removal of isolated sites. The earlier
`b74036ab` describes weights merged onto existing settings. Applying
[2, 0, 1] followed by [0, 1, 1] can leave the first point mandatory
with a low weight and the second still low. No reset contract is assumed.

## Evidence boundary

The 17 tests retain the Java observations for `8b796f0e`. For a
corrected run, set the test-local `PIN` to false on a disposable copy.
The three review patches are independent. On the pin, 2026.12.2,
`4a80692d` and the local combined review build through wave 175,
each patch changes only the four checks in its group. The other five
methods are common controls. All 17 corrected checks pass together.
The standalone examples were run on each unchanged, isolated and
combined build. The 90 checks including SubFlexophoreTest, DistanceBinsTest,
HistogramGraphTest and FlexMatchTest passed on the pin and the three
candidates together. This evidence does not alter any accepted output.
