# Docking scores and ligand derivatives

[InteractionAuditTest](../validation/java/src/test/java/InteractionAuditTest.java)
exercises fixed pairs in ChemPLP and IdoScore. Method names identify cases.
Run `python3 scripts/project.py test-java` after inventory integration. All
coordinates are in Å. Gradients are score units per Å in ligand atom order
with consecutive x, y and z entries. No score is interpreted as a measured
binding free energy.

## Models and controls

ChemPLP.getFGValue adds the gradients of pair terms to a shared array.
LigandPose uses the Cartesian entries for translations, rotations and
torsions. A derivative of the returned energy and additive accumulation
are therefore required. Tests start with both zero and prefilled arrays.
Hydrogens are explicit. ChemPLP.identifyHBondFunctionality is checked for
ammonia, formaldehyde, dimethyl ether, magnesium and zinc. The participating
atoms are positioned explicitly. Spectator hydrogens do not enter these
individual terms. This protocol probes local geometry without a prepared
protein or stochastic search.

- **radialScoreControls** places H at the origin, N at (−1,0,0) and
  carbonyl O at (r,0,0). The C–O–H angle is 120°. Both donor assignments
  are exercised at nine distances. The score is −3 times the fraction
  (0.65 − |r − 1.85|)/0.4 clamped to [0,1]. Inside either ramp, the
  absolute slope is 7.5. Exchanging receptor and ligand reverses the
  direction of the relevant x gradient. Metal controls use one neighbour,
  with direct Mg–O distances and a Zn fit point 2.2 Å along +X.
  At 3.1 Å the direct term returns negative zero and the site term
  positive zero on both builds.
- **angularScoreControls** places the metal at the origin and oxygen
  at (2.2,0,0). For a C–O–metal angle θ the carbonyl bond vector is
  1.21 (−cos θ, sin θ, 0). The score changes from zero at 90° to
  −6 at 100°. At 95° the carbon x derivative is
  −6 × (18/π) × sin θ / 1.21 ≈ −28.303. One neighbour and a distance
  term of one isolate this derivative from the radial gradient.
- **repulsiveAndKnowledgeBasedPairs** compares the repulsive profile
  against line segments through (0,20), (3.2,0.05) and (5,0). Carbon
  pair spline energies must survive a common translation and rotation,
  vanish outside 5.8 Å and agree with numerical derivatives. The short
  range IdoScore gradient override at or below 1 Å is outside this test.

Scores are checked to 1e−12 absolute for short arithmetic and trigonometric
evaluations. Cartesian derivatives are checked by central differences at
1e−5 and 1e−6 Å away from piecewise corners. The absolute allowance of
1e−7 covers binary64 cancellation of order 1e−8 at the smaller step and
second-order truncation for the smooth angles at bond lengths above 1 Å.
Both estimates must agree before a gradient ratio is checked.

## Findings pending independent review

**interaction-001** · repeatedScoreWeight. For a score w times a product,
each differentiated factor must be multiplied by w exactly once and by
each remaining factor. HBTerm, MetalTerm and SimpleMetalTerm instead
apply w once per remaining factor. HBTerm also scales the distance
derivative before assembling the product. For unit-scale H…O at 2.3 Å
the x gradient of the oxygen is −22.5 instead of +7.5. The tests include
a 130° N–H–O angle, a scale of 1.5 and the opposite radial ramp.
For a two-neighbour ether with both C–O–metal angles at 125° and the
metal distance term at half strength, the Mg and Zn x gradients are
−90 and −180. The expected slopes are +15 and +30.

**interaction-002** · metalAngleBypassesProduct. Both metal classes pass
the caller's gradient array to the angle calculation, leaving the local
angle array empty. At 95°, the carbon x gradient is +4.717 for both
models. The raw angle derivative bypasses the score weight and distance
factor. This persists with a single carbon neighbour where the number of
weights in the product rule is already correct.

## Reproduction

Six cases passed on 8b796f0e9e24d0e216baf42419806ed62f863ccf and
2d39ecf3a22dc46549cd3f963e3bfa919c16ac6c. Two successes reproduce
defects and must fail on a changed outcome until reviewed. Separate
scratch builds against the latter revision applied each fix alone and
both together. All six methods passed in each build after changing only
the corresponding defect expectations to require the numerical gradient.
No fixed-pose score formula changed. The impact on optimized pose quality,
rankings, enrichment and experimental data has not been assessed.

A seventh test, mixedMetalDerivatives, combined a half-strength distance term with
ether angles of 95° and 155° (C–O–C 110°). With 1.43 Å C–O bonds,
Mg at 2.8 Å or Zn at 2.9 Å, the score stayed −1.5. The first carbon x
gradient was +3.99145 on the snapshot and after the weighting fix alone.
Changing only the angle buffer made it worse at +71.84612. Combining
both fixes gave −11.97435 and agreement with both central differences
in all ligand components. Review and apply these fixes together.
