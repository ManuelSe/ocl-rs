# Pseudoasymmetry and molecular chirality

Run `python3 scripts/project.py test-java` with the prepared pin.
[PseudoStereoTest](../validation/java/src/test/java/PseudoStereoTest.java)
uses synthetic structures and exact comparisons. The assignment arguments
follow [IUPAC P-9](https://iupac.qmul.ac.uk/BlueBook/P9.html), especially
P-91.2.1 and P-92. The [earlier panel](cip-audit.md) explains why OCL
pseudo parity and lowercase CIP descriptors have distinct meanings.

## Remote stereochemistry

Use arms with zero, one, three or eight methylene groups before CH(F)CH₃.
Reading outwards, F precedes the inward carbon, then methyl, then H.
Thus @ gives R at the arm site. With Br, Cl, R arm and S arm at the
center in that order, @ gives s. Reflection inverts the center and
exchanges the two arms, preserving s. OCL returns the S flag. For each
distance check all 24 permutations and both central markers, the two
identities and a distinct unspecified state. Decode and check the center
by canonical index.

Labelling either CH(F) carbon with carbon-13 makes its arm higher priority
before R/S comparison. Both choices are chiral. Removing the label
restores the original meso identity. Labelling the terminal methyl gives
a separate reproduction of **cip-001**. The inward carbon should still
beat methyl on connectivity. The pin reverses the local label on that
arm. The central priority change is correct.

In Br/C(Cl)=C(/arm)arm the first arm is opposite Br. If the arms differ,
their order decides whether Br is opposite R. Reflection swaps the
priorities without changing the geometry. Check OCL's E/Z flags for
these two enantiomorphic arrangements without assigning ordinary E/Z
names. When both arms agree the slash is irrelevant.

## Paired chains

Attach two chains of n consecutive CHX sites to C(Br)(Cl), alternating F
and I from the inside out, then terminating in methyl. Each site has
different carbon paths. Write a and b for their outward marker words.
Exchanging the arms reverses the central marker. With @ as the standard
marker each ordered pair therefore defines a class. Matching words
eliminate the central stereocenter. Reflection complements both words
and reverses the marker, giving the pair (complement b, complement a).
Exactly 2ⁿ of 4ⁿ classes are meso. For n from one to four this gives
680 drawings, 340 classes and 30 meso classes. RDKit 2025.09.3
MolToSmiles independently gave the same partition. The test makes no
absolute assignments requiring the unfinished Rule 4b comparison.

## Two different pairs of arms

[ChiralityAuditTest](../validation/java/src/test/java/ChiralityAuditTest.java)
reproduces **chirality-001**. A central carbon carries the R and S forms
of CH(F)CH₃ and another pair with Cl, Br or OH replacing F. A reflection
exchanges both pairs. Two swaps preserve orientation, so the inverted
central configuration cannot be superimposed. The two IDCodes differ
as expected. The pin still reports both as meso.

[CanonizerMesoHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerMesoHelper.java)
checks membership in a union of local fragments. The two local reflections
cannot both apply to the same center. The comparison in
[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java)
only changes the chirality classification for fully absolute molecules.
For a constitutionally unique tetrahedral center each reflection must
fix that center. Four neighbors with known configurations and distinct
substituent ranks cannot individually stay fixed. An odd permutation
moving all four must be a four-cycle. This requires all four neighbors
to have the same rank. The comparison excludes fragments and custom
label or selection ranking. It makes no general claim about more remote
symmetry, dependent neighbors or relative stereo.

All 144 permutations and inversions across the three arm combinations
were checked with IDCode decoding and reindexing. Controls include
equal arms, one enantiomorphic pair and four constitutionally equivalent
arms split two R and two S.

## Verification

On 8b796f0e and 8172df5a, the five pseudoasymmetry tests and three
chirality tests passed with the pinned observations. The chirality
comparison changed the two-pair result to known enantiomer and passed
all eight with that expectation and all ten CipAuditTest methods.
Separately, the cip-001 comparison at 9b3bc563 passed all five
pseudoasymmetry tests with the terminal methyl expectation corrected.
Reversing R/S ranking in a temporary copy failed all four methods
checking absolute priorities while preserving the paired-chain test.
