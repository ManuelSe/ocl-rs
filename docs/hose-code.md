# HOSE codes and stereochemical neighbourhoods

[HoseCodeTest](../validation/java/src/test/java/HoseCodeTest.java)
checks both public calculation methods and both traversal modes in
[HoseCodeCreator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/contrib/HoseCodeCreator.java).
The synthetic SMILES use layout seed 42. As required by the method
documentation, coordinates and stereo bonds are present before fragment
creation. Coordinate-free parsing is used only to count output atoms.

## Independent expectations and compatibility observations

For each of the 30 strings of one to four C or O atoms, every atom is
labelled by its position. On these single-bond paths a neighbourhood at
distance d is the interval extending at most d sites either side of the
root. In cut mode each end stops at the nearest C–C edge. For all 98 roots
in both modes the decoded atom labels, elements, edges, bond orders and
fragment flag are checked. No expected IDCode strings are derived from OCL.

The following conventions describe OCL's output and are kept as controls.

- `getHoseCodes` returns one row per prepared atom, excluding plain H.
  A row begins with the root alone. The size limit counts entries, so a
  limit of zero gives empty rows. A negative limit raises
  `NegativeArraySizeException`. The empty graph gives no rows.
- Reaching the entire molecule terminates the row. When other atoms are
  unreachable, as in `CC.O` or cut ethane, the last fragment repeats up
  to the cap. Oxirane checks an alternate route. The traversal can reach
  both carbons via oxygen and the induced fragment retains the C–C edge.
- `getHoseCodesFromDiaID` reconstructs a drawing, selects the first atom
  whose custom label ends in `*` and returns that row. An unmarked ID
  yields no entries. Marked carbon-13 in ethanol carries mass 18 under
  the [atom ID convention](diastereotopic-atoms.md). A marked hydrogen
  is an X pseudoatom labelled `H*`. All six ethanol H sites are checked.
- In `F[C@H](Cl)Br` the order of written neighbours is F, Cl, Br, H.
  The priority order Br, Cl, F, H reverses the first three, giving R
  for `@` and S for `@@`. The truncated spheres agree for both hands.
  Complete spheres preserve the distinction. The two F atoms in
  `F/C=C/F` are opposite (E) and changing one slash gives Z.

No conventions are inferred for nulls, invalid mode values, competing
root markers or coordinate-free stereochemical inputs. The console demo
is outside the calculation API.

## hose-001 under local review

A freshly copied ethanol drawing can throw `ArrayIndexOutOfBoundsException`
on the first call. Growing a molecule can do the same. Deleting oxygen
from prepared ethanol instead leaves a third row filled with nulls.
The second call returns two rows without any intervening edit.

The result is allocated using the stale atom count before preparing ring
helpers. The traversal then uses the updated count. Moving this existing
helper request before allocation brings the counts into agreement. The
helper preparation can now precede an exception for an invalid size.
Prepared ethanol, benzene and chiral bromochlorofluoromethane give matching
results in both modes before and after copying with the correction.

## hose-002 under local review

Both carbons in ethane have four single bonds. With a cap of three, the
cut-mode atom counts for each root should stay at 1, 1, 1. Expanding H
changes them to 1, 2. Expanding only the terminal methyl group of ethanol
gives 1, 2, 3 at that end. The effect survives neighbour, ring, parity,
CIP and full helper requests.

[ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L560)
excludes plain explicit H from `getConnAtoms()`. These H are also absent
from the implicit count. Using `getAllConnAtoms()` in the coordination
test counts them once. The root list and traversal stay unchanged.
Branching, isotope, stereocentre and ring examples check the correction.
Charged, aromatic, unsaturated and ether examples control against extra
cuts. This retains OCL's neutral four-coordinate carbon predicate.

## Verification

For an additional paired check, repeat the 30 labelled paths from
`labelledPaths` with cap five. Compare each prepared row with the row after
`HydrogenHandler.addImplicitHydrogens` and full helper preparation. Also
call full mode on a fresh copy before requesting any helpers.

| Pin comparison | Unchanged | hose-001 | hose-002 | Both |
|---|---:|---:|---:|---:|
| Fresh copies throwing out of 30 | 30 | 0 | 30 | 0 |
| Full-mode rows changed by expansion out of 98 | 0 | 0 | 0 | 0 |
| Cut-mode rows changed by expansion out of 98 | 43 | 43 | 0 | 0 |

Offline Maven with `-Dtest=HoseCodeTest,DiastereotopicAtomTest` passed
27 methods on 8b796f0e. Direct JUnit replay passed. All 16 HOSE methods
matched on 2026.12.2, 4a80692d and the local combined build. Each isolated
fix changed exactly its three pinned observations on both pin and snapshot.
All 16 corrected expectations passed with both fixes on all four builds.
The snapshot with the two related diastereotopic fixes also passed the
27 corrected checks together. Each draft's Java 8 example reproduced the
failure on the pin, release and snapshot and the expected output with
its isolated change. No accepted observations were edited.
