# Ligand priorities, pseudoasymmetry and enhanced stereo

[CipAuditTest](../validation/java/src/test/java/CipAuditTest.java) uses
synthetic SMILES, integer 3D coordinates and exact comparisons. The
independent priority arguments use the [IUPAC Blue Book, chapter P-9,
P-92.1.3 and P-92.3](https://iupac.qmul.ac.uk/BlueBook/P9.html).
The comparisons below separate the local geometry from OCL's CIP label.
Run `python3 scripts/project.py test-java` after inventory integration.

The SMILES parser supplies coordinates and stereo bonds. Every molecule
is prepared with `cHelperCIP`. Carbon mass edits additionally exercise
`cHelperAll`. [Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L919)
computes display CIP from the drawing before ESR normalization. Its atom
and bond assignments both use
[cipComparePriority](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L4219).
Tests check branch exchanges with and without compensating stereo inversion,
atom reindexing and canonical identity. IDCode equality alone cannot
establish a correct descriptor.

## Isotopes and two pending discrepancies

**cip-001 · isotopeBeforeConstitution / isotopeControls.**
For `Cl[C@](F)([12CH2]O)[13CH3]`, Cl and F precede the two carbons.
Their next shells are O,H,H and H,H,H. Rule 1a must be exhausted before
mass can break a tie. In this order @ gives S. Independently, the
3D construction has determinant +16 for the three highest-priority
position vectors relative to the fourth, also S. Both return R on the
pin. The same shortcut gives E for `F/C(Cl)=C(/[12CH2]O)[13CH3]`.
The two higher-priority substituents Cl and hydroxymethyl lie on the
same side, giving Z. Reversing the slash inverts the expectation.
The [mapped alanine observation](smiles-audit.md) follows the same rule.
Carboxylate precedes methyl for either carbon-13 location.

**cip-002 · hydrogenAsChild / hydrogenControls.**
For `Cl[C@](F)(CCO)C([2H])([2H])C`, both carbon ligands begin with
C,H,H when isotope differences are ignored. The oxygen further out
decides priority. The expected S is observed as R. The same reversal
occurs with tritium or with two additional methylene groups.
[Plain hydrogen counting](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L373)
excludes isotope-labelled hydrogens. The parent ranking compares graph
child counts before adding the separate plain hydrogen count. D or T
can therefore win before the distinguishing oxygen is reached.

The comparison removes the immediate mass shortcut and counts hydrogen
isotopes with plain H during atomic-number ranking. Their nodes are kept
for subsequent isotope comparisons. Controls cover 13C over 12C, isotope
differences at the first and second shells, T over D over H, absence of a
center with identical ligands and an explicit plain H representation.

| First vs second carbon ligand in Cl[C@](F)(first)second | Pin | Remove mass shortcut | Count H together | Both |
|---|---|---|---|---|
| 12CH2OH vs 13CH3 | R | S | R | S |
| CH2CH2OH vs CD2CH3 | R | R | S | S |
| 13CH2CH2OH vs CD2CH3 | S | R | S | S |
| 12CH2CH2OH vs 13CD2CH3 | R | R | R | S |

In the third row, the shortcut conceals the hydrogen error. In the last
row each premature decision favors the same incorrect arm.

**Rounded masses.** The existing `cRoundedMass` entries for natural C
and Br are 12 and 79. When an explicit isotope ties one of these
values, the shortcut can give R to both opposite configurations.
The comparison instead reports `cAtomCIPParityProblem` with
`hasCIPParityDistinctionProblem()` true for both arrangements, as already
seen for a remote carbon tie. This is an explicit unresolved assignment.
No new isotope abundance model is proposed. In particular, the Blue Book
example placing natural bromine between 81Br and 79Br remains unsupported.

## Stereogenic ligands and relative groups

- With two fluoroethyl arms of opposite configuration, Rule 5 favors the
  R arm. Reflection exchanges arm priorities as well as spatial orientation.
  The central r or s descriptor is preserved. The OCL flags use the
  corresponding R/S values without a separate lowercase flag. Opposite
  central configurations have distinct IDs. Equal S arms remove the
  center. An unspecified middle configuration with opposite arms remains
  unknown. With otherwise equal alkenyl arms, Z precedes E under Rule 3.
- The source explicitly leaves the Rule 4b descriptor-pair comparison
  [unimplemented](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L4445).
  In `relativeDescriptorLimit`, RR outranks SR and its mirror SS outranks
  RS. The central S should become R on reflection. Both return S without
  a distinction warning despite distinct IDs. This test characterizes
  that documented limit. The isotope changes leave it unchanged.
- OCL's pseudo parity is a separate concept. Two disconnected
  1,4-dimethylcyclohexane rings each have two relative positions in
  their own rigid group and no individual CIP assignments. Inverting
  both positions preserves identity. Inverting just one changes it.
- Four constitutionally distinct centers give 16 absolute drawings.
  Positions 1 and 3 form an AND group and positions 2 and 4 an OR group
  using the same numeric group label. Independent whole-group inversions
  give four canonical classes. Retaining the drawn OR orientation gives
  eight. The test checks all 256 pairwise relations in each mode, the
  drawn CIP labels and group membership after mapped IDCode decoding.

## Verification

Maven passed all ten methods twice on pin 8b796f0e. JUnit Platform reproduced
all ten on the pin and clean 2d39ecf3 snapshot. A separate copy requiring
the comparison outcomes passed 7/10 on each original JAR, 8/10 with
only the shortcut removed, 7/10 with only the hydrogen change and 10/10
with both. The separate corrected mapped alanine check passed with the
shortcut removed, including the combined change. The comparison placed
the changed Canonizer classes compiled with `javac --release 8` ahead
of each JAR.

With the combined change, AxialTest, FormatTest, ReactionAuditTest and
StereoIdentityTest passed 28/28 on the pin. The snapshot passed 27/28.
The remaining test reproduced the expected change from the already
merged [axial OR fix](axial.md) with and without the CIP comparison.
No tests were skipped. These examples do not establish general CIP
conformance, exhaustive ring handling or performance on large graphs.
