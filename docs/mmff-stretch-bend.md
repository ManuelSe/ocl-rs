# MMFF stretch-bend selection and signed couplings

[MmffStretchBendAuditTest](../validation/java/src/test/java/MmffStretchBendAuditTest.java)
extends the [row checks](mmff-panel.md) and [default checks](mmff-defaults.md).
Run `python3 scripts/project.py test-java` after setup. All probes use explicit
hydrogens, CIP helpers and synthetic structures. Some inputs are highly
strained or charged. The checks address selection and the isolated energy
term. They do not establish stability or fit quality.

## Molecular matches

Across 132 examples, 277 of 282 explicit `stbn.csv` keys have a molecular
witness. Each tuple in the test gives a zero-based data row and the atom
indices i, j, k with j central. The first coefficient belongs to i. Explicit
H atoms follow heavy atoms in parent order. Independent labels came from
RDKit 2026.03.4 with both MMFF94 and MMFF94s. Reproduce a tuple by passing
its SMILES and indices to this function.

```python
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers as ff

def probe(smiles, i, j, k):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for variant in ("MMFF94", "MMFF94s"):
        p = ff.MMFFGetMoleculeProperties(m, mmffVariant=variant)
        print([p.GetMMFFAtomType(a) for a in (i, j, k)])
        print(p.GetMMFFStretchBendParams(m, i, j, k))
        print(p.GetMMFFStretchBendParams(m, k, j, i))
        print(p.GetMMFFBondStretchParams(m, i, j)[2],
              p.GetMMFFBondStretchParams(m, j, k)[2],
              p.GetMMFFAngleBendParams(m, i, j, k)[2])

probe("C=CC=C", 2, 1, 0)
```

Here all three atom types equal 2. The conjugated single bond is on the
i side. Row 54 gives 0.250 and 0.219, interchanged on reversal. RDKit omits
the all-zero term in cyclopropane. Its three-membered ring and three
type-22 atoms independently identify class 5 and row 169.

The Java checks read the pinned CSVs directly. For each explicit row, join
the two lengths in `bond.csv` and the angle in `angle.csv` by exact keys.
No equivalences are needed. Classes 1 and 2 have angle class 1 and a
special single bond on side i or k respectively. Classes 4 and 5 denote
four- and three-membered rings with ordinary bonds. The panel includes
241 class-0, 13 class-1, 11 class-2, 11 class-4 and one class-5 row.
Of these 277 rows, 223 have unequal coefficients and 52 individual
coefficients are negative.

## Selection controls

These five data rows remain without positive molecular examples. For each,
a nearby input checks the distinct assignment made by both implementations.
No assertion is made about reachability on all possible graphs.

| Row | Stored triplet | Control and observed selection |
| --- | --- | --- |
| 116 | 31–6–31 | Water has oxygen type 70 and selects row 273 at 0.210. |
| 170 | 5–26–5 | Phosphine hydrogens are type 71. Both default coefficients vanish. |
| 212 | 18–43–23 | Methanesulfonamide N–H uses hydrogen type 28. The S–N–H defaults are 0.35 and 0.05. |
| 213 | 23–43–23 | The same molecule gives 28–43–28 and two 0.15 defaults. |
| 232 | 58–57–58 | A carbon with two pyridinium substituents and an iminium group matches all three types. Both single bonds have class 1, selecting stretch-bend class 3 instead of 0. Both defaults are 0.30. |

Six additional conjugated angles test classes 6 through 11 in triangles
and squares. The bond classes, order of the terminal types and ring size
are varied independently of the fallback value, 0.30 on both sides.

Across 139 distinct inputs, reconstruct adjacency from bond endpoints and
enumerate 1,960 unordered angles. Each yields one term except the three
H–P–H angles and six interior angles of cyclopropane and methylcyclopropane.
An additional local comparison of all 1,960 angles against RDKit found
agreement in term presence and, for the 1,951 present terms, stretch-bend
class and ordered coefficients. The Java suite checks the full emitted
set by atom indices and the explicit values on the targeted examples.
There is no runtime RDKit dependency.

## Geometry and sensitivity

For each matched row use unit vectors (1,0,0) and (±0.6,0,0.8). Compute
θ with atan2. At each angle test the equilibrium lengths, a 0.125 Å
extension on i alone and a 0.125 Å compression on k alone. For both
terminal orders compare the isolated energy in kcal/mol against

`143.9325 (θ − θ₀) (ki Δri + kk Δrk)`, with angles in radians.

Project the terminal gradients onto the bond directions, check zero net
gradient and compare full gradients on reversal. A mixed finite difference
in each length and angle recovers each signed coefficient after division
by 143.9325. This rectangle is exact for the bilinear law regardless of
the equilibrium lengths and angle. Absolute bounds allow roundoff in
norms, inverse trigonometry, degree conversion and cancellation. They are
2e−13 kcal/mol for energy, 5e−13 kcal/mol/Å for gradients and 3e−14 for
the recovered coefficients. Table values are checked exactly.

## Verification

Four tests passed twice on 8b796f0e and once each on 2026.12.2 and
4a80692d, with assertions enabled. Every run covers MMFF94, MMFF94s
and MMFF94s+. The pin also passed a 56-test run with the other Mmff
classes, MechanicsTest, NonbondedParameterAuditTest and PlaneParameterAuditTest.
Six temporary classpath mutations were detected. They reversed the
equal-type tie break, dropped the glyoxal coefficient sign, suppressed
a term with one zero coefficient, reused the first coefficient for both
energy contributions, swapped classes 6 and 7, or swapped the sulfonamide
defaults. Pinned classes and resources were left intact.
