# Main-group stereocentres and the fourth ligand

[MainGroupStereoTest](../validation/java/src/test/java/MainGroupStereoTest.java)
uses synthetic graphs, seed 42 for SMILES layout, direct V3000 RXN text and exact assertions.
These examples test local stereochemical representation. They do not assume that any
particular ligand combination is stable or isolable.

## Independent controls

- For seven four-ligand sites, all 24 input orders and both local markers give
  336 structures. The examples cover C, B−, Si, N+, P+, P and S. Priorities follow
  atomic number or, for methyl through tert-butyl, the count of C neighbours on
  the attached C. With ligands written in descending priority at the root,
  `@` denotes S. An odd permutation or marker exchange reverses the result.
  Each hand must keep its identity through IDCode and isomeric SMILES.
- For phosphine, sulfonium and sulfoxide, 36 inputs exercise the OCL convention
  at a root. The lone pair ranks last, per [IUPAC P-93](https://iupac.qmul.ac.uk/BlueBook/P9.html).
  OCL places it first in the local order at a root, which reverses the sign
  relative to placing it last. RDKit 2025.09.3 assigns opposite descriptors to
  the three root examples with ligands methyl, ethyl and isopropyl for P and S+,
  or oxo, methyl and ethyl for S. Three non-root methyl-first controls agree.
  Treat root placement as an interoperability issue, given the
  [open SMILES discussion](https://github.com/IUPAC/IUPAC_SMILES_plus/issues/26).
- `Canonizer.NEGLECT_ANY_STEREO_INFORMATION` collapses both hands for all ten sites.
  `NEGLECT_LARGE_ATOM_STEREO_INFORMATION` collapses the Si, P and S cases only.
  Neutral tertiary amine, trivalent boron, a boron anion without H, and duplicate
  ligands provide negative controls.
- The six mapped reaction records contain an ion on each side, with no embedded
  code. Br, Cl, F, H occupy successive vertices of a regular tetrahedron.
  The determinant of the three vectors from H is +16 for S and −16 for R.
  Reflection exchanges hands while reordering rows and bonds leaves a hand
  invariant. Both y and z are reversed on import, preserving handedness.
  These are representation tests without any proposed reaction mechanism.

## boron-001 under local review

For `F[B@H-](Cl)Br.[Na+]` and its opposite, Br > Cl > F > H. In
[SMILES](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
the H follows the incoming F in the local order. Moving H to the end takes
two exchanges. The remaining three ligands are in reverse priority order,
so the marked example is R. Both hands receive one IDCode on the pin.
With `MODE_MAKE_HYDROGEN_EXPLICIT` both hands are distinguished but
re-reading their IDCodes drops the distinction.

[Canonizer.canCalcTHParity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L1676)
requires four connected atoms for boron. The proposal also permits three
with one implicit H according to the existing valence calculation.
The charge and fragment controls exercise this on the same warmed graph.
Open queries suppress implicit hydrogen. A closed site allows it, though
fragment ranking skips CIP assignment. Unspecified stereochemistry on
a qualifying centre becomes unknown with an unchanged IDCode.
Existing codes missing a configuration cannot be disambiguated.

The sweep permutes three distinct ligands from I, Br, Cl, F, O, N, C, T, D
in both configurations. Each of the 84 selections gives twelve inputs.
Their 1,008 independently computed labels agreed with a separate RDKit
2025.09.3 check using `Chem.AssignCIPLabels` after clearing cached labels.
The permanent test checks explicit-H atom parity, IDCode and implicit-H
CIP separately. The 168 explicit-H identities reduce to 84 on making H
implicit. The isolated correction preserves all 168. Additional controls
include H/D/T at one site, labelled boron, alkyl ligands and V2000/V3000
round trips. Explicit H versus D/T display labels in later OCL builds
are a separate comparison.

## Verification

The targeted offline Maven run with `-Dtest=MainGroupStereoTest` passed all
12 tests on 8b796f0e. JUnit replay reproduced the observations on the pin,
2026.12.2, 4a80692d and a local combined build. Seven methods distinguish the
proposal from unchanged OCL. With only the boron guard changed, corrected
expectations passed on the pin, snapshot and combined build, including the
five unchanged controls. The standalone Java 8 example printed true before
and false after. No accepted outputs were changed.
