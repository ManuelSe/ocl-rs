# Pseudoasymmetry induced by hydrogen isotopes

[IsotopicArmsTest](../validation/java/src/test/java/IsotopicArmsTest.java)
uses a central carbon bonded to Br, Cl and two methyl groups. Each methyl
carbon is explicitly labelled 12 or 13, carries one implicit ordinary H,
and has two explicit sites for D or T. The six binary choices produce 64
assignments. An arm becomes stereogenic only when it carries both D and T.
The fixtures are geometric constructions with no conformer sampling.

## Priority argument

In [IUPAC P-9](https://iupac.qmul.ac.uk/BlueBook/P9.html), P-92.3
places the isotope comparison after constitution. At the arm carbon the
inward carbon outranks all three hydrogens, then T precedes D and H.
At the middle carbon Br and Cl come first. Both remaining ligands have
the same constitution. Carbon-13 wins over carbon-12 before any hydrogens
are compared. For equal carbon labels the two sorted hydrogen lists
are compared. Only the enantiomorphic CHDT pair requires Rule 5.
The resulting order for each carbon mass, highest first, is

| Arm | Hydrogen masses in priority order | Tie breaker |
|---|---|---|
| CHT₂ | 3, 3, H | none |
| CHDT, R | 3, 2, H | R precedes S |
| CHDT, S | 3, 2, H | same comparison |
| CHD₂ | 2, 2, H | none |

Both carbon masses are specified to avoid the [rounded-mass ambiguity](cip-audit.md).
The ordering T, D, ordinary H is explicit in P-92.3 and is unaffected
by treating unlabelled hydrogen as natural hydrogen or as protium.
There is at most one stereocenter per arm. No Rule 4b comparison of
multiple descriptor pairs is needed.

## Geometry and identities

Use the directions (1, 1, 1), (−1, 1, −1), (−1, −1, 1), (1, −1, −1)
in order for Br, Cl, left and right. The determinant of the first
three relative to the fourth is +16 before scaling. Positive radial
scales preserve this sign. Consequently a higher-ranked left arm
gives S. On each arm the inward carbon points along the negative of
the arm direction. The two explicit sites use the negatives of the
first and second directions. The implicit H occupies the remaining
direction. Putting T then D at those sites gives a negative determinant
on the left (R) and positive on the right (S).

Reflection negates x, reversing all orientations. Exchange the arms to
compare at the original central orientation. Each ordered pair of eight
possible arm states defines one identity. The 128 original and reflected
structures must give 64 identities. Four equal pairs of nonstereogenic
arms have no stereocenters. Four ordered pairs have the same carbon mass
and opposite CHDT configurations. They are meso, with central r or s
preserved on reflection because both orientation and priority reverse.
OCL represents these with the corresponding R or S flag. The other 56
identities must differ from their reflections.

## Executable controls

- Decode every IDCode. Use the canonical index map to check atom identity,
  mass, attachment, local descriptors, stereocenter status and chirality.
- Compare 512 [SMILES](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
  parses with the geometric cases. For each arm try both isotope orders.
  With the inward bond first, the bracket H can be moved to last with
  two exchanges. D before T therefore requires @ for R. Equal isotope
  sites have no marker. The central marker is omitted for identical arms.
- Reverse all bond indices and enumerate all 24 permutations of the four
  central neighbours in each original geometry, giving 1,536 checks.
- From every warmed structure toggle each mass separately, prepare
  `cHelperAll` and compare with the independent prediction and a fresh
  construction. Restore the original after each of the 384 edits.
- Exchange the positions of the two explicit hydrogens on either arm.
  Exactly 64 of 128 exchanges must change identity. Exchanging the
  masses as well must always restore it.

## Results and explicit ordinary hydrogen

All five methods passed twice on 8b796f0e, once on 2026.12.2, 4a80692d
and the combined review build through wave 180. The offline Maven run
with CipAuditTest, PseudoStereoTest, MixedStereoPriorityTest and
ExplicitHydrogenCipTest passed 29 methods. In disposable copies of
`Canonizer`, separately reverse direct carbon priority, direct hydrogen
priority, the later isotope ranking or R/S priority. All five methods
failed under each change.

A separate RDKit 2025.09.3 comparison cleared atom `_CIPCode` properties,
called `AssignCIPLabels` and checked the 512 SMILES inputs against the
same argument. All arm labels agreed. The center gave 208 R, 208 S,
16 r, 16 s and 64 unassigned. Canonical SMILES yielded the same 64
classes. No toolkit output supplies the Java expectations.

An additional local replay enabled `MODE_MAKE_HYDROGEN_EXPLICIT` with
seed 42, retaining 11 atoms per molecule. On 2026.12.2 and 4a80692d the
known [cip-003](explicit-hydrogen-cip.md) problem affected all 512
stereogenic arm occurrences and the 32 central sites whose priority
depends on those arm labels. Raw atom parities and IDCodes agreed with
implicit H throughout. On the pin, on each affected version with just
the cip-003 candidate, and on the combined review build, every descriptor
matched. The portable tests keep ordinary H implicit and D/T explicit.
