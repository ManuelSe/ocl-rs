# Plain hydrogen and tied ligands at a double bond

[MolfileParityTest](../validation/java/src/test/java/MolfileParityTest.java)
reproduces molfile-001 under `python3 scripts/project.py test-java`.
The fixture is synthetic. No CCD records are embedded.

## Separating the input from the exception

The CCD development record WUX contains four neutral carbons with bond
orders summing to five, at one-based positions 9, 15, 18 and 19. This is
an input valence problem. A second issue is the uncaught
`ArrayIndexOutOfBoundsException` in
[Canonizer.canCalcEZParity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L2156).
WUX tries to address atom 70 in an array of length 39.

A six-atom graph, HP(F)₂=CHCl with one implicit hydrogen on carbon,
reproduces the exception within OCL's allowed valences. The P has
one double and three single bonds. Its occupied and maximum valences
are both five. The fluorines are equivalent, so the two drawings with
Cl above or below the double bond must have the same identity and no
E/Z assignment. This is a graph test without a stability claim.

[MolfileParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolfileParser.java#L284)
prepares parity helpers before returning from the V2000 path. Both
directions of the double bond fail in both parser modes, through parse
and getCompactMolecule. Direct graph construction succeeds through ring
preparation. On fresh graphs, parity, CIP, simple symmetry, stereo
heterotopic symmetry and all helpers each reproduce the exception.

## Cause and comparison

[Neighbor access](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L357)
puts plain hydrogens after other covalent neighbors. The P has three
neighbors excluding plain H, four including it.
[EZHalfParity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L4699)
finds the two tied fluorines, then overwrites the second index with H
while leaving the tie flag set. In one orientation the tie breaker uses
that index in a table containing just five atoms. The comparison retains
the tied partner if the next neighbor has lower rank.

A broader filter excluding all four-neighbor centers also avoided the
exception. It changed successful IDCodes for HP(F)(Br)=CHCl, breaking
agreement with implicit H. That option was discarded. The comparison
checks compatibility here without endorsing OCL's assignment of E/Z
for this phosphorus geometry.

## Verification

Both 8b796f0e and 8172df5a passed the two pinned tests and the corrected
expectations with the comparison. In both builds, the unchanged
[CCD reader](../validation/differential/CcdReader.java) then recovered
all 93 WUX atoms and 97 bonds, matching the source fields after binary32
conversion and Y/Z sign changes. The comparison does not repair the
input valence. The synthetic carbon analog still fails validation.

Two additional local sweeps challenged the pin and comparison.

- All 720 atom permutations, both endpoint orders and both Cl positions
  give 2,880 phosphorus drawings. The pin threw on 1,440. All 2,880
  passed validation with the comparison and gave the same IDCode and
  no double-bond parity.
- At each of four positions around C=C choose implicit H, explicit H,
  F, Cl, Br or I. Check both orderings on the second end. Equal ligands
  at either end remove E/Z. Otherwise the higher atomic numbers on the
  same side give Z and opposite sides give E. All 2,592 assignments
  matched these expectations. IDCodes and labels were byte-identical
  before and after the change.
