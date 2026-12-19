# Stereo and canonical identity · Java validation

[Eight JUnit methods](../validation/java/src/test/java/StereoIdentityTest.java)
target the [locked version](../upstream/upstream.lock). Run
`python3 scripts/project.py verify` and inspect reports/local/junit.json.
The following relations use exact integer flags, ordering and IDCode strings.
Specific Java strings are observations. No observed code defines an absolute
stereochemical expectation.

## Derivations and negative checks

- **tetrahedralPermutationOrbit** enumerates all 24 orders of I, Br, Cl and F
  with both SMILES markers. CIP priority decreases with atomic number. In
  descending order, looking from ligand 1 toward carbon, @ puts 2, 3 and 4
  anticlockwise. Converting to the view with ligand 4 behind the carbon
  gives S. Each transposition reverses orientation, as does swapping the
  marker. Require the corresponding absolute label on every input and exactly
  two distinct codes across all 48 representations.
- **mesoAndDiastereomerRelations** uses 2,3-dichlorobutane. Cl outranks the
  adjacent stereocentre, which outranks methyl, then H. The SMILES traversal
  presents priorities 3,1,2,4 and 2,1,3,4 at successive centres. Equal markers
  therefore yield opposite configurations, with equivalent ends making the
  mirror superimposable. Opposite markers give RR or SS. Require three identities.
- **geometricParityWithReversedTraversal** checks that F and Cl outrank H on
  their respective alkene ends. Matching slash directions place them opposite
  (E). Reversing one slash gives Z. Omitting directions leaves a third identity.
- **alleneTerminalExchange** uses two different ligands at each end of a
  cumulated diene. Exchanging ligands at one end reverses the axis. Inverting
  the marker or exchanging both ends' ligand pairs compensates. Require opposite
  assigned axial CIP flags and distinguish unspecified stereo. Absolute axial
  direction remains unverified.
- **isotopeChargeAndFragmentIdentity** moves the sodium component before or
  after a labelled alaninate. Charge/protonation, isotope and stereochemical
  changes each have to change identity.
- **symmetryAndUndefinedStereo** checks the single orbit of four terminal
  methyl groups in neopentane and its distinct central carbon. Four different
  ligands allow unspecified stereo. Two identical bromines erase the centre.
  Decode without invention to test omission of the unknown flag, then explicitly
  recover it through CIP preparation.
- **enhancedStereoPartitions** tests a pair of inequivalent centres in one
  relative group or two independent groups. Renaming groups preserves the
  partition. Flipping both centres preserves internal relative configuration.
  Flipping just one changes the shared group but preserves independent groups.
  Require different ABS, AND and OR encodings, retain the group partition after
  decoding and test the OR mode that keeps the original choice of enantiomer.
- **coordinateFreeParityRecovery** checks the null convenience code and
  coordinates while valid parities exist without a drawing. Test lazy invention,
  default decoder invention and supplied encoded 2D coordinates. Each must give
  four positive finite bond lengths, planar coordinates, a stereo bond and the
  original configuration and code. No coordinate precision claim is made.

## Source and comparison boundaries

[SmilesParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L1586)
converts traversal parity to index parity, including special allene handling.
The axial input also occurs in its embedded examples. These tests use terminal
exchange reasoning independently of the examples' stored IDCodes.
[StereoMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L198)
prepares parity and CIP helpers. [ESR edits](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3774)
invalidate cached stereo state. The tests prime the code before editing.
[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L85)
defines the OR option. [IDCodeParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParser.java#L31)
documents missing parities when skipping coordinate invention and
[getIDCode](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L385)
documents the associated null.

The shared round-trip assertion verifies inverse [canonical maps](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L4641)
and compares elements, isotope numbers, charges, connectivity, orders and
CIP flags using zero-based source-to-canonical indices. Index-relative parity
bits may reverse after relabelling. These probes use retained atoms without
suppressible explicit H and exclude resonance alternatives. They exercise
tetrahedral, allene and alkene stereochemistry. Atropisomeric biaryls,
pseudoasymmetry, higher-order CIP ties, query stereo and 3D input remain open.
