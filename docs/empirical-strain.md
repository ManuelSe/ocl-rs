# Statistical torsions and empirical ligand strain

[StatisticalDihedralTest](../validation/java/src/test/java/StatisticalDihedralTest.java)
and [LigandStrainSumTest](../validation/java/src/test/java/LigandStrainSumTest.java)
exercise the public energy terms directly. Searches of the pinned source
found no production constructor call for `EmpiricalLigandStrain`. The
scope is the callable API. No docking result is inferred from these tests.

## Statistical angles and virtual sites

[StatisticalTorsionPotential](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/torsionstrain/StatisticalTorsionPotential.java)
places 72 knots at five-degree intervals starting at 2.5°.
[StatisticalTorsionTerm](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/torsionstrain/StatisticalTorsionTerm.java)
uses a signed angle in radians, adding a turn for negative values. The
spline argument must therefore be the adjusted angle times 180/π. The
derivative of the spline per degree must also be multiplied by 180/π
to obtain the derivative per radian.

**force-015** covers the mapping from molecular positions to that
argument. With the central butane bond along x and the terminal arms
projected along (1, 0) and (cos φ, −sin φ) in yz, the torsion is φ.
Direct spline calls at 30°, 60°, 120°, 180°, 240° and 300° check
the conversion independently of the energy wrapper. This checks reuse
of the fitted curve, without assessing its scientific calibration. At
60° the pin evaluates near 592°, giving 26491.704789 versus 1.136874
at the actual angle. A difference step of 10⁻⁵ degrees checks the spline
slope within 10⁻⁸. The same slope after unit conversion is checked to
10⁻⁶ at 60° and 120° using the first atom's unit radius.

For 2-methylbutane and 2,3-dimethylbutane, symmetric rear pairs imply
one or two virtual terminals. Their projections give a 90° dihedral.
The two reversed bond vectors from center C to neighbors A and B sum
to 2C − A − B. This is a displacement. Adding C gives a position
that translates with the molecule. Translating all sites by (2, 3, 4) Å
changes the pinned energy. The candidate adds the center and its
chain-rule contribution, checking equal energies to 10⁻¹¹ for floating
angle conversion and spline evaluation. This is separate from
[force-014](harmonic-restraints.md), which propagates an angular
derivative through the two reversed vectors and fixes signed Cartesian
derivatives. Both are needed for general statistical torsion gradients.

## Strain assembly

[EmpiricalLigandStrain](../upstream/openchemlib/src/main/java/com/actelion/research/chem/potentialenergy/EmpiricalLigandStrain.java)
excludes pairs up to three bonds apart. Propane has no remaining term.
Penta-1,3-diyne has one terminal pair and no rotors according to
`BondRotationHelper`. Translating either atom along the separation
line changes the distance by the same amount with opposite signs.
At 4 Å the pinned x derivatives are 0 and −1.577781. A central
difference for the first atom gives +1.577781. Checks at 4 and 4.3 Å
use a 10⁻⁵ Å step and 10⁻⁷ tolerance for spline differencing.

**force-016** addresses two lost contributions. The internal pair uses
[InteractionTerm](../upstream/openchemlib/src/main/java/com/actelion/research/chem/docking/scoring/idoscore/InteractionTerm.java),
which differentiates only the ligand atom in a receptor–ligand pair.
Here both atoms move. The candidate accounts for the opposite derivative
inside the strain model. Each statistical torsion also clears its
gradient buffer. In pentane the last torsion overwrites the internal
pair, first torsion and caller's initial values. The candidate sums
torsion derivatives through a separate buffer. A manual sum checks
all contributions against separate evaluations in energy order. A
10⁻⁹ absolute tolerance covers adding the 0.25 preload to large pinned
derivatives. This assembly check is independent of spline conversion.

## Verification

Run `python3 scripts/project.py test-java` after integration.
Focused `javac -proc:none` and `java -ea -jar <junit-console> execute`
runs passed all four tests twice on pin `8b796f0e`, on release
2026.12.2 and on `4a80692d`. Both corrected expectations failed on
unchanged parents. Matching checks and the draft examples passed
with isolated Java 8 fixes and with force-013 through force-016
applied together.

A combined finite-difference sweep used 25 geometries each for
`CCCC`, `CCCCC`, `CC(C)CC`, `CC(C)C(C)C`, `CCCO`, `CCCOC`, `CCNCC`
and `C#CC#CC` in this order. Atom i starts at (i, i mod 2, i mod 3) Å,
with successive Java Gaussian draws from seed 76 scaled by 0.15, 0.5
and 0.5 Å. Every individual statistical torsion and the aggregate strain
were checked with step 10⁻⁶ Å. Each combined build passed all 6,600
components at tolerance 10⁻⁶ times the larger of one and the numerical
derivative magnitude. Maximum scaled error was below 5 × 10⁻⁸.
No claim is made about spline periodicity at the 0° seam, coincident
sites, shared rear atoms or untested ligands. Independent review remains
pending.
