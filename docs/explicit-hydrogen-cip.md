# Explicit hydrogen in the CIP isotope comparison

[ExplicitHydrogenCipTest](../validation/java/src/test/java/ExplicitHydrogenCipTest.java)
uses the same scientific expectations on all builds. **cip-003 is a post-pin
regression under local review.** The Java validation pin passes. No exception
or alternate expected result is needed there.

## Independent expectation and controls

For `F[C@H](Cl)[2H]`, the atomic numbers of Cl and F decide the first two
priorities. Hydrogen isotopes have the same atomic number and no further
ligands. D outranks H by mass under [IUPAC P-92.3](https://iupac.qmul.ac.uk/BlueBook/P9.html).
The [SMILES local order](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
is F, H, Cl, D. The priority sequence 2,4,1,3 has three inversions, so
`@` gives R. Mirroring gives S. Keeping the plain H explicit must preserve
the label and IDCode. Both bracket counts and separate H atoms are covered.

The geometry control builds all 24 ligand orders for carbon with Cl, F,
D or T, and H. A regular tetrahedron and its reflection give 96 graphs in
total. The signed determinant in descending priority order fixes the expected
hand. The neighbour helpers move the ordinary H to index four. Stereo is
then checked with `cHelperAll`. Further cases cover T > D > H, Si, P and
explicit-H borate. Duplicate plain H removes stereogenicity. Alkene E/Z
controls test the separate bond comparison.

## Reproduction and cause

Use `SmilesParser` with seed 42 in default mode and then with
`MODE_MAKE_HYDROGEN_EXPLICIT`. Call `ensureHelperArrays(cHelperCIP)` and
read `getAtomCIPParity(1)`. Both modes give R on 8b796f0e. Explicit mode
gives `cAtomCIPParityProblem` on 2026.12.2, 4a80692d and a local combined
build. The plain-H neighbour is retained. Local parity and IDCode agree.

A comparison with only `Canonizer` replaced on the snapshot isolated the
change to [9b3bc563](https://github.com/Actelion/openchemlib/commit/9b3bc563)
in [#226](https://github.com/Actelion/openchemlib/pull/226). Its parent
gave R in both modes. The updated code defers the isotope comparison until
constitutional ties have been examined. The neighbour order includes the
plain H but the isotope array ends before its index. A diagnostic copy
printing the exception caught in `cipCalcTHParity` confirmed index 4 into
a length-4 array in `cipTryDistinguishBranches`, called via
`cipComparePriority` and `cipGetOrderedConns`.

The proposed change sizes and fills the isotope ranking using
`getAllAtoms()`. The order of priority rules is unchanged. Graphs with
explicit ordinary hydrogen can require more temporary storage and iteration.
The separate [implicit borate finding](main-group-stereo.md) concerns
retention of atom parity and identity.

## Checks

The targeted offline Maven run with
`-Dtest=MainGroupStereoTest,ExplicitHydrogenCipTest` passed all 18 on
the pin. The six explicit-H methods also passed a direct JUnit replay.
Four methods failed on each affected build before the change. All six
passed after it. The Java 8 example printed true twice on the pin and
after correction, versus true then false on affected builds. With both
proposals applied to the snapshot, all 18 corrected checks passed.
The ten [earlier CIP controls](cip-audit.md) with the reviewed #226
expectations also passed on all three corrected builds and with both
proposals together.

A separate comparison used `MODE_MAKE_HYDROGEN_EXPLICIT`, seed 42 and all
ordered triples of distinct ligands from I, Br, Cl, F, O, N, C, T, D,
as in the borate sweep. For each `a[X@H](b)c` and its mirror, substitute
C, Si, negatively charged B or positively charged P at X. The permutation
of a,b,c sets the hand because moving ordinary H to last takes two swaps.
Of 4,032 inputs, the snapshot gave 2,352 problem labels, exactly those with
D or T present. Both the pin and the corrected snapshot gave 4,032 correct
labels. The full atom parity and IDCode lists were identical across these
three runs. This check does not address the broader rounded-mass or
pseudoasymmetry limits.
