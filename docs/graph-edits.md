# Graph editing and index translation

[GraphEditTest](../validation/java/src/test/java/GraphEditTest.java)
uses the public APIs of [Molecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java)
through [StereoMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java).
The three focused copy tests exercise the implementations in
[ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java).
These tests use graph properties and explicit indices. They do not require
a structure parser or a generated reference file. Run
`python3 scripts/project.py test-java` from a configured checkout.

## Structural oracles

The four ordered endpoint pairs are (0,1), (2,1), (2,0) and (0,3).
They describe a triangle with a pendant ligand. Each atom has a unique
map number. The terminal query atom allows O or S. Ring query flags and
a foreground highlight distinguish the edges after permutation.

- For all 256 combinations of marked atoms and independently marked
  bonds, keep precisely the unmarked bonds with two unmarked endpoints.
  An atom's new index counts retained predecessors. Bond indices are
  counted in retained edge order. Check simultaneous removal against
  deleting atoms first and then removing surviving marked bonds from
  the highest index down. The integer-list overload of
  `getDeleteAtomsBondMap` predicts indices after atom deletion alone.
  The no-op deletion returns null.
- For all 16 bond masks the retained vertices are the union of both
  endpoint sets. A cycle can lose one edge without losing either endpoint.
  Check both `copyBond` overloads with reversed order and permuted atom
  indices, then swap the copied bonds back. Query features survive in
  a fragment destination. A plain destination drops them. Changing the
  copied list or highlight leaves the source alone.
- Compare a midpoint click with direct `deleteBondAndSurrounding` at
  both ends and in the middle of a four-carbon chain. Exercise a missed
  pick and deletion at an atom. `deleteBond` alone retains isolated sites.
  Increasing order on a carbon pair cycles through double, crossed double,
  triple and single. HF rejects both a double bond and an order increment.
  Changing a bond via `addOrChangeBond` clears its query flag.

## Isolated findings

| ID and evidence | Unchanged Java | Candidate expectation |
| --- | --- | --- |
| graphedit-001 · [GraphBondMaskTest](../validation/java/src/test/java/GraphBondMaskTest.java) | Selecting N–H gives map [−1,0], selecting N→Cu gives [−1,−1]. Both lead to an array index exception during destination helper construction. | Examine the complete neighbor list for each selected edge, yielding [0,1] in both examples. |
| [graph-003](traversal.md) · [GraphRootFragmentTest](../validation/java/src/test/java/GraphRootFragmentTest.java) | A coordination bond crossing the covalent component boundary can be copied with endpoint −1 or silently linked to an existing destination atom. Reversing the bond changes the result. | Keep the existing traversal and retain a bond only when both endpoints belong to the component. Internal coordination bonds survive. |
| graphedit-003 · [GraphRescueTest](../validation/java/src/test/java/GraphRescueTest.java) | Removing the explicit H of wedged CHBrClF can change S to R or its mirror R to S. | Reconstruct the wedge from known tetrahedral parity after adjusting for the omitted neighbor's position. |

For the first two findings the source is prepared with neighbors, rings
or CIP information before extraction. Both orientations are used.
The deuterium control belongs to the ordinary neighbor list, unlike
plain H. In trimethylamine oxide, removal of the oxide endpoint of the
oppositely charged bond neutralizes the retained nitrogen. Copying all
bonds retains both formal charges. The public fragment traversal convention
is checked with `getFragmentAtoms`, including its explicit metal-aware mode.
[GenericEditorArea](../upstream/openchemlib/src/main/java/com/actelion/research/gui/editor/GenericEditorArea.java)
uses root extraction and
[BondVector2IdCode](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mcs/BondVector2IdCode.java)
uses bond masks.

An explicit H in a **partial** copy is tested with hydrogen protection.
Without protection, destination helper preparation can convert a plain
hydrogen to a query constraint, as documented for 2D fragments. A separate
probe of a C–O/C–H graph retaining only C–H found a stale H index in the
map after that conversion. This also happens on the unmodified atom-mask
path. The endpoint fix does not resolve index translation across that
subsequent conversion.

The stereochemical oracle uses Br > Cl > F > H. With OCL drawing coordinates
(+Y down), the first three run clockwise. With H toward the viewer the
configuration is S. Mirroring the drawing or reversing the wedge inverts
it. Replacing H by methyl leaves the lowest priority unchanged. Returning
to implicit H should keep the configuration under every permutation
of the omitted ligand index. The 320 checks include both copy methods,
both delocalization options, both heavy-bond endpoint orders, both
wedge directions, both reflections and source parity or CIP helpers.
The fragment flag is cleared to compare complete molecules. The control
uses a full copy followed by `removeExplicitHydrogens(true)`.

The candidate preserves the fallback for unavailable or unknown parity.
Simply reversing the lost wedge failed for some angular layouts. The
selected candidate uses `setStereoBondFromAtomParity` after preparing
destination ring helpers. Source neighbors after the omitted index
each contribute one transposition as that ligand moves to the final,
implicit position.

## Local verification

Eleven methods passed twice on pin `8b796f0e`, on release 2026.12.2
(`fca222ea`) and on upstream `4a80692d`. The three
`PIN = false` challenges failed on their respective unmodified methods.
All eleven passed with each isolated patch and matching expectation,
then with the combined patches. Separate Java 8 snippets reproduced
the three defects and the proposed corrections on all builds.
The tests used `javac -proc:none` and `java -ea -jar <junit-console> execute`
with the four class selectors. Removing transfer of bond query bits
during table compression in a scratch build failed only `mixedMarks`
in the five graph edit tests. No Rust equivalence is implied.

The additional crossing-edge cases reproduce graph-003, already covered by
[PR 290](https://github.com/Actelion/openchemlib/pull/290). They use that
regression’s expectation switch. No duplicate draft was created. The
[projection sweep](wedge-projections.md) runs inside the wedge regression.
