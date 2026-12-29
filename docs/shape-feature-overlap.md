# Flexible pharmacophore overlap and charged donor groups

The pin is `8b796f0e`. The tests reproduce its behavior with `PIN = true`.
The independent predictions are evaluated separately in local corrected
test overlays. Both findings await maintainer and independent review.

## Flexible alignment · alignmentshape-011

`FlexibleFeatureTest` uses the public volume constructor, settings and
evaluator. Molecular examples with ordinary hydrogens are generated with
seed 12345 and explicit H. A high strain baseline keeps the penalty
inactive. The origin is centered for rotation tests to separate the
[known pivot issue](flexible-geometry.md). The chlorine pair is placed
explicitly 2.02 Å apart. State copying, a 0.35 Å translation and a reset
check the internal vector against Cartesian positions.

For two equal Gaussians of height √8 and width a = 2.41798793102/r²,
the closed-form integral at separation x is
V(x) = 8(π/(2a))^(3/2) exp(−ax²/2). The radii in Å are the single
precision constants 1.82 for chlorine and 1.77 for a carbon-sized
pharmacophore point. The two-atom self integral is 2(V(0)+V(x)).
Each ordered pair contributes a derivative to the second atom. The
resulting pair of x derivatives is ±2axV(x) with opposite signs.
The relative bound 1.3e−5 covers linear interpolation of the exponential
on a 0.01 grid (maximum relative error below 1.27e−5). A tighter
1e−12 absolute bound checks exact cancellations.

Carbonyl dichloride has coincident acceptor features at oxygen. Their
multiplicity cancels in the pharmacophore Tanimoto score. For a translation
x, let t = exp(−ax²/2). The negative score is −t/(2−t) and the derivative
is 2axt/(2−t)². The gradient returned at +0.4 Å is zero for pure
pharmacophore scoring. Its analytical value is approximately 0.51675/Å.
The difference of the returned values at 0.41 and 0.39 Å divided by
0.02 Å gives 0.51614/Å. The 0.002 absolute derivative tolerance used for
displacements of ±0.01 Å or radians covers interpolation and central
difference error. The analytical carbonyl derivative is also checked
within 2e−5. Methanol, benzene, acetate and oxalyl chloride cover donor,
ring, charged and multiple acceptor features. At default weight 0.5 the
reported translation gradient is exactly the weighted shape term.
Shape-only scoring and both orders of a one-sided empty list are controls.

With two empty lists, the evaluator divides zero by zero even for
pharmacophore weight zero. The trial similarity also normalizes by the
weight sum of the empty reference. The corrected result follows rigid
alignment on the upstream parent. Two empty lists give feature similarity
one, one empty list gives zero. The tests cover chlorine, ethane and butane
at weights 0, 0.5 and 1. An additional custom volume uses two matching
features of different radii and weights. The mixed integral uses the
sum of the two widths and the ordered reference weight. The self loop
uses twice the second width in the exponent. The same volume gives
36.29753 for self and 36.52760 for cross overlap. The analytical result
and corrected calculations agree within the interpolation bound.
Standard generated features all use the carbon radius.

The proposal uses the same Gaussian product for both paths. For cross
overlap X and reference and fit self overlaps A and B, the Tanimoto
derivative is ((A+B)dX−XdB)/(A+B−X)². Group-center derivatives are
distributed among the atoms defining the mean. A third-party point
with custom center semantics would need its own derivative rule.
Directionality, the strain model and the optimizer are unchanged.

For a downstream check on parent `4a80692d`, a butane conformer generated
with `new ConformerGenerator(12345L,null,false)` was copied and translated
by +0.4 Å along x. The standard `FlexibleShapeAlignment.align()` was used.

| Applied changes | Total | Feature | Shape | Fourth result |
| --- | ---: | ---: | ---: | ---: |
| None | 0.5 | 1 | 0 | NaN |
| Torsion axis and rotation pivot only (007, 008) | 0.5 | 1 | 0 | NaN |
| Feature changes only (011) | 0.997833 | 1 | 0.995667 | 0 |
| All three | 0.999848 | 1 | 0.999696 | 0 |

The axis and pivot changes matter for off-center rotation and non-unit
torsion axes. With the feature patch alone a methanol rotation away from
the origin still gives −0.12660 against a displaced slope of −0.28705.
The combined baseline with the feature patch passes this off-center
control. Search paths can change. No general ranking improvement is inferred.

## Charged donors · docking-017

`ChargedDonorTest` checks the groups and the downstream
`ChemPLP.identifyHBondFunctionality` maps. The search for amidines in
`ChargedGroupDetector` requires more than one double bond. Ordinary
guanidinium and amidinium drawings have only one C=N bond. A lone
charged nitrogen is reported. Moving the formal charge between equivalent
nitrogens changes which donor hydrogens receive the charged weight.
The unrelated [2D ionization detector](ionization-panel.md) is separate.

ChemPLP assigns a weight of 1 divided by the number of participating
heteroatoms to each donor hydrogen. With all participating nitrogens
included the expected guanidinium result is six weights of 1/3. For
acetamidinium it is four weights of 1/2. The pin gives two weights of
one in both cases. Three guanidinium drawings, two acetamidinium drawings
and two N-methylformamidinium orders are tested with implicit and explicit
H. Only explicit H are passed to the downstream donor check. The negative
and positive controls are neutral guanidine, nitromethane, dimethylammonium,
two local iminium cases and acetate. Acetate still has two charged
acceptors of weight 1/2.

The proposal recognizes an isolated C(=N+)N center, including a possible
third nitrogen, before single-site fallback. Existing restrictions on
nitrogen substitution and aromaticity are preserved. Other unsaturated
centers linked through nitrogen are excluded from the additional rule.
This is a proposed interpretation of the existing group score. Scoring
policy and effects on docking ranks require maintainer review.

## Coverage and verification

`ShapePrimitiveTest` checks Gaussian3D construction through a concrete
subclass, copying, translation, empty PheSA molecules, replacement shape
lists, relative volume shifts after decoding, acceptor copies and
serialization, feature height and width, a unit exit vector transverse
derivative and sorting a 3–4–5 triangle of identical functionalities.
The two implicit utility constructors on EncodeFunctions and
PharmacophorePointFactory have no instance behavior and are left open.
A direct-call inventory may attribute abstract constructors to the
concrete subclass.

The three classes have 13 parameterless tests. They were compiled with
`javac -proc:none` and run with `java -ea -jar junit.jar execute` using
one `-c` argument per class. All passed on the pin, release 2026.12.2,
parent and combined baseline `7489f25e`. The 8 finding-specific tests
also passed with their individual overlays on each build. On the
unchanged parent the corrected tests fail exactly four feature methods
and one charged-group method. Both Java 8 examples were compiled and
run before and after on all four builds with matching outputs across
builds. With both overlays, 139 existing related JUnit tests passed on
the pin. For the grouped parent, all 6 feature tests and the 5 applicable
geometry checks passed. The additional corrected reference-volume check
fails as expected without its separate alignmentshape-009 patch.
