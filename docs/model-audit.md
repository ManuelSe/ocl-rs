# Restraint gradients and PheSA copies

[ModelAuditTest](../validation/java/src/test/java/ModelAuditTest.java) contains
three control tests and three pinned failure characterizations. All require
review on changed results. No discrepancy has been accepted. Run
`python3 scripts/project.py test-java` after setup and inventory.
The cases use public Java APIs and original synthetic inputs.

## force-001 · Missing spring constant

For [Na+].[Cl-] at (0,0,0) and (3,0,0) Å, displace the first ion by
(0,3,4) Å. Test just the restraint term. For radius d = 0.5 Å and
spring constant k in kcal/mol/Å², the flat-bottom energy outside the
radius is k(r−d)²/2 kcal/mol. At r = 5 Å its gradient is k times
(0,2.7,3.6) kcal/mol/Å on atom zero. This uses the same observed
energy definition for both restraint classes and independently
differentiates it. The undisplaced atom contributes zero.

springEnergyDerivatives checks k = 1, 2 and 50. Central differences
at steps 1e−4 and 1e−5 Å must agree within 1e−7 kcal/mol/Å absolute.
At energies below 510 kcal/mol, binary64 cancellation is of order
1e−8 at the smaller step. The leading truncation term comes from
−kdr and is bounded by kd h²/(2r²), about 5e−9 at the larger step.
Direct comparisons allow 1e−12 for a few operations up to magnitude 180.

missingSpringFactor reproduces unchanged unit-strength gradients at
k = 2 and 50. Both MMFFPositionConstraint and MMFFExternalPositionConstraint
multiply the energy by k but omit k in getGradient. Atom zero removes
the indexing issue below. DockingEngine and FlexibleShapeAlignment use
MMFFPositionConstraint with k = 50. Downstream ranking impact is unknown.

## force-002 · External restraint gradient indices

externalAtomControl displaces only atom one by the same vector at k = 1.
Independent derivatives and the all-heavy-atom restraint agree on
(0,0,0,0,2.7,3.6). Moving only atom zero leaves external energy at zero.
externalGradientOffset instead observes (0,0,2.7,3.6,0,0) in the external
gradient. MMFFExternalPositionConstraint reads position components from
3a through 3a+2 but accumulates at a through a+2. At unit k the scale
is correct. No internal production caller of this class was located.

## shape-003 · Thread copy resets descriptor mode and settings

ISimilarityCalculator.getThreadSafeCopy specifies a deep copy for parallel
computing. singlePoseControl confirms that a single-base DescriptorHandlerShape
rejects planar CCO while ensemble generation succeeds. The test only checks
success or failure and makes no assertion on stochastic coordinates.
Explicitly select Tversky and pharmacophore weight 0.25 in the PheSA settings
used by PheSAAlignmentOptimizer. A copy should retain those values and reject
the same planar input. threadCopyDropsSettings observes a successful descriptor
and Tanimoto with weight 0.5. The original still rejects the input.
The copy method constructs a default handler and copies three fields, omitting
singleBaseConformation and the configured PheSASetting object.

## Evidence scope

All six tests ran twice on pin 8b796f0e9e24d0e216baf42419806ed62f863ccf
and separately against the unmodified 9cb9923fa12d12cf5bf4cbf466fcb8e04b927f23
snapshot. No tests were skipped. The snapshot comparison is diagnostic
and does not change the reference lock or imply independent sign-off.
