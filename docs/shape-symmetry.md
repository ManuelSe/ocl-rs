# Molecular shape and simple symmetry

[ShapeSymmetryTest](../validation/java/src/test/java/ShapeSymmetryTest.java)
checks 1,435 labelled carbon trees and 80 singly or doubly oxygen-substituted
rings. All Prüfer words for two through six vertices are decoded, excluding
the six trees with a pentavalent carbon. For each cycle size from three
through seven, every placement of one or two oxygens is included. The
counts include relabellings. SMILES controls use seed 84.

## Independent checks

For these connected single-bond graphs, a permutation is accepted exactly
when it preserves element labels and adjacency. The least reachable image
of each atom identifies its orbit. Every pair is checked for equality of
simple ranks. For n atoms in k orbits the duplicate fraction is (n − k)/n,
the value checked via `SymmetryCalculator.getRatioSymmetricAtoms`. The
fragment complexity callers use its complement k/n.

Floyd–Warshall distances give the diameter d in bonds. Shape is checked
as (d + 1)/n in float arithmetic through both
`MolecularShapeCalculator.assessShape` and
`MolecularPropertyHelper.calculateProperty`. This preserves the historical
path **vertex** count. The Javadoc says bonds, which would give 3/4 for
butane where the observed value is 1. The observed value for isobutane
is 3/4. A documentation discrepancy alone gives insufficient grounds to
change the score or the preferred maximum of 0.5.

Fused and spiro rings, enantiomers, terminal carbon-13 and explicit
hydrogen isotopes add hand-counted controls. Plain attached hydrogen is
excluded from n. Deuterium and tritium are counted. Empty inputs give
shape −1 and symmetry NaN. An isolated carbon gives zero for both.
On propane plus hydrogen chloride in either order, shape initially gives 3/4.
The symmetry method strips the smaller fragment **in place**, giving
1/3 and leaving propane with shape 1. Copy inputs first when all fragments
are needed later.

## Existing symmetry cache finding

The ordinary suite checks fresh helper preparations and repeated simple
requests. [StereoEditTest](stereo-edit.md) already covers alternating
modes under `stereoedit-001`. Its effect on the score can be reproduced
on both `FC(F)=CCl` and `CC(C)=CBr` with a fresh parsed molecule m.

```java
double first = SymmetryCalculator.getRatioSymmetricAtoms(m);
m.ensureHelperArrays(Molecule.cHelperSymmetryStereoHeterotopicity);
double second = SymmetryCalculator.getRatioSymmetricAtoms(m);
```

The one equivalent pair gives 1/5 on each simple request. Pin and
comparison returned 0.2 then 0.0. Applying only the existing cache fix
to the comparison restored 0.2 twice, also observed with the combined
patches. No additional correction is proposed.

## Focused verification

JUnit Console with assertions enabled and `-c ShapeSymmetryTest` passed
7/7 on pin `8b796f0e`, comparison `4a80692d`, that comparison with
`stereoedit-001` alone, and the combined trial `ec94cac2`.
With StereoEditTest, FragmentPeakTest, FragmentObjectiveTest, TreeCutTest,
TreeDescriptorTest and AssignmentPanelTest, 64/64 passed on pin and
64/64 on the combined trial using the respective observation and
correction expectations. No tests were skipped.
