# MMFF torsion parameters and derivatives

[Four JUnit tests](../validation/java/src/test/java/TorsionParameterAuditTest.java)
extend the [MMFF table checks](mmff-panel.md) on the Java pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Run
`python3 scripts/project.py test-java` after integration.

## Molecule-specific parameters

Expand all hydrogens, build CIP helpers, then construct an MMFFMolecule.
For 20 heavy-atom quartets check both directions in MMFF94, MMFF94s and
MMFF94s+. Each of 120 lookups must give the expected torsion type and
Fourier coefficients. Check whether the term is active and count its
occurrences in TorsionAngle.findIn. Separately check all three terminal
methyl H–C–C–N paths in N-ethylformamide in each variant, identifying the H
atoms by their parent. The third coefficient changes from 0.427 to 0.418
kcal/mol in the two static variants.

The two standard parameter sets were cross-checked with RDKit 2025.09.3.
The following Python calls reproduce each comparison using the SMILES
and zero-based atom indices in the test.

```python
from rdkit import Chem
from rdkit.Chem import AllChem

def compare(smiles, quartet):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for v in ("MMFF94", "MMFF94s"):
        p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant=v)
        print(v, p.GetMMFFTorsionParams(m, *quartet))

compare("CC(=O)Nc1sccc1", (1, 3, 4, 5))
compare("CCNC=O", (2, 1, 0, 5))
```

This is a cross-implementation check with shared MMFF heritage. It cannot
establish the accuracy of the force field. RDKit reports no term for the
cyclobutane, 2-butyne and cyclopropylbenzene paths. These are checked as
zero triples with no emitted term in the two standard variants. The ring
types 40 and 50 encode OCL's primary and secondary torsion codes.
For two empirical fallback cases the third coefficient can also be
calculated as the geometric mean of the atomic constants divided by the
product of the two noncentral coordination counts. This gives 1.22/9 for
Si–Si and √(1.22 × 2.40)/6 for Si–P.

MMFF94s+ is a separate OCL data contract. Apply four specific overrides
from [torsionPlus.csv](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/94s/torsionPlus.csv)
to the MMFF94s values for this panel. Zero atom types are wildcards.

| Atom types | V1 | V2 | V3 |
|---|---:|---:|---:|
| 0,10,37,0 | 0 | 2.7 | 0 |
| 7,3,22,0 | 0 | 4.2 | 1.9 |
| 0,22,37,0 | 0 | 0.5 | −2.8 |
| 3,10,63,44 | −10.2 | 7 | 0 |

The last quartet tests precedence over the generic 0,10,63,0 row.
Substituting MMFF94s for MMFF94s+ in a temporary test copy failed both
the molecule lookup and energy checks. Acetanilide at −π/2 returned
6.0 instead of 2.7 kcal/mol.

## Independent angle check

For an isolated term use A=(0,1,0), B=(0,0,0), C=(1,0,0) and
D=(1,cos x,sin x) in Å. Both plane normals have unit length. These
synthetic coordinates test the term only, including for ring paths.
No total molecular energy or optimized geometry is inferred.

```text
E = [V1(1 + cos x) + V2(1 − cos 2x) + V3(1 + cos 3x)] / 2
dE/dx = [−V1 sin x + 2 V2 sin 2x − 3 V3 sin 3x] / 2
      = gradient(D) · (0, −sin x, cos x)
```

Check 1,200 energy and slope pairs over ten angles per directed lookup,
including reflections, exact planar configurations and points 0.00002
radians away. Absolute tolerances of 3 × 10⁻¹³ kcal/mol and kcal/mol
per radian allow rounding in trigonometric evaluation and projection.

## force-004 · Near-planar gradient

For the butane C–C–C–C term (0.103, 0.681, 0.332), check four angles
at ±0.000005 radians from zero and π. Centered energy differences
with angular step 0.0001 agree with the independent slope to within
3 × 10⁻¹¹ kcal/mol per radian, allowing cancellation and truncation.
At π − 0.000005 the derivative is −1.45375 × 10⁻⁵. The pin returns
+7.26875 × 10⁻¹¹. The regression records the sign and magnitude loss
separately from the scientific expectation.

In TorsionAngle.getGradient, the small-sine branch divides the angular
derivative by the cosine. With c = cos x, differentiation of the energy
polynomial gives dE/dc = [V1 − 4 V2 c + V3 (12 c² − 3)] / 2.
The proposed patch uses this expression in that branch. The separate
guard for collinear atom triples and the ordinary branch are unchanged.

The four pin tests passed twice with assertions enabled using JUnit
Console. A separate corrected witness requiring the analytic slope
passed twice against the patched class. Both sets also passed on their
respective builds at 24c640de and 8172df5a. Swapping the pin and patched
witnesses failed only the near-planar test in both directions.

An additional local patch check used java.util.Random(4567) in variant,
case and forward/reverse order as in ordinaryAngles. For each term draw
two successive nextDouble values u and v for each j from 0 to 99. Use
x = (j mod 2)π + (u − 0.5) × 0.000019 for j below 50, then
x = 0.01 + u(π − 0.02) otherwise. Set A=(−0.5,1.43,0), C=(1.5,0,0)
and D=(2,r cos x,r sin x) with r = 0.9 + v. Multiply the projected
gradient by r. Check all 12 Cartesian components near planarity with a
centered step of 0.0001 Å and absolute tolerance 10⁻⁹ kcal/mol/Å.

| Local check | Pin failures | Patched failures |
|---|---:|---:|
| 6,000 projected slopes | 5,200 | 0 |
| 72,000 Cartesian components | 21,144 | 0 |

The maximum patched Cartesian discrepancy was 6.04 × 10⁻¹¹ kcal/mol/Å.
All 6,000 remaining gradient arrays compared byte-for-byte equal.
In 540 unrestrained minimizations all runs reported success. Final energies
changed in 334 pairs with a maximum difference of 5.19 × 10⁻⁷ kcal/mol.
The worst aligned all-atom RMSD was below 0.0005 Å. Final raw gradient
errors above 10⁻⁶ kcal/(mol Å) fell from 254 cases to zero. The largest
final gradient magnitude increased slightly. More accurate derivatives
do not guarantee a tighter or global minimum.

The [reproduction guide](torsion-sweep.md) includes the full input list,
observer controls and alignment calculation.
