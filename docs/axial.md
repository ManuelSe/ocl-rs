# Biaryl axes and ligand priority

[AxialTest](../validation/java/src/test/java/AxialTest.java) targets Java
2026.12.1 at 8b796f0e. Seven focused Maven tests passed twice with zero
skips. After inventory integration run `python3 scripts/project.py test-java`.
Comparisons of parity, group, canonical identity and integer counts are exact.

## Geometric oracle

Two regular hexagons of radius 1.4 Å are joined by a 1.5 Å single bond
from atom 0 to 6 along +X. Positions 1 and 5 carry Br and Cl. Positions
7 and 11 carry I and F. Each ortho path starts with carbon, then the
larger halogen determines the higher priority on that side. Looking
along +X with +Y up and +Z right, the Br path points up and the I path
at +π/2 points right. The clockwise turn gives P, its mirror M.
The test checks both signs, a smaller twist, compensating halogen exchange,
rigid rotation and translation, atom and bond renumbering, reflection,
IDCode with 3D coordinates and a separately invented 2D wedge drawing.

Equivalent ortho groups on one end remove stereogenicity even though
the steric filter still accepts the bond. Two versus three substituted
ortho positions probe the OCL heuristic for six-membered rings. Near
planarity, the pinned Canonizer uses a 0.3 radian cutoff. The tests straddle
it without relying on floating-point equality at the boundary. These are
synthetic geometries for recognition. They establish no kinetic barrier or
isolable atropisomer lifetime.

[Three tetrahedral cases](../validation/axial/cip.json) give the ligands in
descending CIP order. The first resolves a three-carbon tie via terminal
halogens. The others use duplicate atoms for double and triple bonds.
For each, @ gives S, exchanging two branches while reversing the marker
preserves identity and reversing the marker alone gives R. Two identical
ligands remove the center. Pseudoasymmetry and stereogenic ligand sequence
rules remain open.

## axial-001 · pending review

In axialCollections, ABS and AND survive the helper calculation, IDCode
and OCL's V3000 bond collections. An initial OR test failed before writing.
axialOrDiscrepancy isolates the loss on the same +π/2 structure.

After CIP calculation, assign `setBondESR(12, cESRTypeOr, 0)`. The getter
and a request for already valid rings preserve OR group zero. Fresh runs
requesting parities, CIP, simple symmetry or all helpers then show ABS,
group −1 and the absolute IDCode with unchanged defined bond parity.
The expected outcome is preservation of OR membership under recalculation.
This test explicitly expects the failure on the pin, so a fix needs review.

Molecule's bond helper mask 0x02C0 overlaps the ESR type mask 0x0300
at 0x0200, the OR bit. ExtendedMolecule.ensureHelperArrays clears this
mask during ring recomputation at line 3692. AND uses 0x0100 and survives.
[PR 195](https://github.com/Actelion/openchemlib/pull/195) merged upstream. Review of the pinned behavior remains open.

A separate 2D SMILES probe reproduced this on the pin and upstream
9cb9923f. Both parities, automatic and explicit groups, and four helper
paths gave 16 OR losses and 16 preserved AND controls per build. In a
scratch build with only the helper mask changed to 0x00C0 all 32 cases
retained their assignments. The pin remains unchanged.
