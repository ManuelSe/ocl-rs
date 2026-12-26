# MMFF nonbonded parameters and empirical torsions

Run `python3 scripts/project.py test-java` after setup. These six checks
extend [MMFF row coverage](mmff-panel.md) and [torsion probes](torsion-parameters.md).
The synthetic fragments span parameter types. Some are charged or
highly strained. No stability, fitted accuracy or experimental agreement
is implied.

## Every ordered pair of van der Waals types

[NonbondedParameterAuditTest](../validation/java/src/test/java/NonbondedParameterAuditTest.java)
contains 75 SMILES with independent RDKit 2025.09.3 MMFF atom labels in
input order followed by explicit H grouped by parent. Both MMFF94 and
MMFF94s gave identical labels. In Java, generate H, build CIP helpers,
number all atoms and combine two copies of the 481-atom set. Resolve
atom indices by map number after neighbor sorting. Check every type,
including both copies of the ions and aromatic heterocycles. The 95
types present in the source CSV exclude unused numbers 83–86.

For each of 9,025 ordered type pairs choose one representative from
each copy, always in distinct fragments. Check types, donor and
acceptor flags, mixed radii and well depths in all three OCL variants.
Read the source CSV independently. Compute fourth roots by two square
roots and the radius adjustment with expm1. Donors suppress the
adjustment. Only donor-acceptor pairs get a further factor of 0.8 on
radius and 0.5 on depth, applied after the sixth-power denominator is
computed. The 5-ulp radius and 24-ulp depth bounds cover these different
evaluation orders and propagation through the sixth power.

For MMFF94, divide distance in Å by mixed radius to obtain q. Evaluate
energy in units of well depth with

`E = (1.07/(q+0.07))⁷ (0.88−2q⁷)/(0.12+q⁷)`.

Differentiate the two factors by the product rule and project along
(2,−2,1)/3. Test eight ratios from 0.55 to 5 including 1, with opposite
gradients and zero changes to uninvolved entries. The relative bounds
of 8e−14 on normalized energy and 5e−13 on normalized slope cover
powers, normalization, subtraction and cancellation near the minimum.
None of these probes is at the zero of either expression. Separate
detail checks count exactly 2,301 filtered pairs from the 13 H types.
Coincident points, minimization and list cutoffs are outside this panel.

The following independent check runs from the root in the comparison
environment. Unscaled and scaled parameters agreed for both standard
variants. Maximum relative differences were 4.45e−16 or less for radii
and 2.23e−15 or less for depths. The check uses shared parameter data.
RDKit is not required by the Java tests.

```python
from pathlib import Path
import csv, itertools, math
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

assert rdBase.rdkitVersion == '2025.09.3'
tests = Path('validation/java/src/test/java')
java = (tests / 'NonbondedParameterAuditTest.java').read_text()
atoms = []
m = Chem.MolFromSmiles('')
for line in java.split('"""')[1].strip().splitlines():
    s, *labels = line.split()
    m = Chem.CombineMols(m, Chem.AddHs(Chem.MolFromSmiles(s)))
    atoms.extend(map(int, labels))
m = Chem.CombineMols(m, m)
Chem.SanitizeMol(m)
rows = {}
path = Path('upstream/openchemlib/src/main/resources/resources/forcefield/mmff94')
with (path / 'vanderwaals.csv').open() as f:
    for r in list(csv.reader(f))[2:]:
        a, n, scale, g = map(float, r[1:5])
        rows[int(r[0])] = a, n, scale * math.sqrt(math.sqrt(a)), g, r[5][1]
assert len(atoms) == 481 and set(atoms) == set(rows)
for name in ('MMFF94', 'MMFF94s'):
    p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant=name)
    assert [p.GetMMFFAtomType(i) for i in range(m.GetNumAtoms())] == atoms * 2
    for i, j in itertools.product(rows, repeat=2):
        a, n, r, g, d = rows[i]
        b, t, s, h, e = rows[j]
        radius = (r+s)/2
        if 'D' not in (d, e):
            radius *= 1 - .2 * math.expm1(-12 * ((r-s)/(r+s))**2)
        depth = 181.16*g*h*a*b / (math.sqrt(a/n)+math.sqrt(b/t)) / radius**6
        scaled = {d, e} == {'D', 'A'}
        want = radius, depth, radius*(.8 if scaled else 1), depth*(.5 if scaled else 1)
        actual = p.GetMMFFVdWParams(atoms.index(i), len(atoms)+atoms.index(j))
        assert max(abs(x/y-1) for x,y in zip(want, actual)) < 1e-14
```

## Empirical torsions

[EmpiricalTorsionAuditTest](../validation/java/src/test/java/EmpiricalTorsionAuditTest.java)
crosses 17 bridges with all 16 ordered terminal pairs of F, Cl, Br and
I. For these terminals the only replacements are the same type and 0.
Read the source rows of all three variants. Check absence of exact and
wildcard matches in either orientation for class 0. Check the class
itself on every molecule. All 272 inputs are therefore fallback probes.

Each bridge specifies the central atom types, quartet and independent
Fourier coefficients in kcal/mol. V1 is always zero. For example,
P=P has V2 = 6 × 1.25 while P=N uses the reduced factor 2.4 times
√(1.25 × 2). For Si–P the geometric mean of 1.22 and 2.40 is divided
by 6 for three-coordinate P and by 9 for four-coordinate P. The mixed
P–C and P–S cases distinguish the lone-pair factors 0.15 and 0.30.
Linear centers and some tetrahedral-to-unsaturated connections yield
zero terms. Three ulps allow constant regrouping. Check 1,632 directed
lookups across all variants and confirm that editing a returned record
leaves the term constructor unaffected.

For each SMILES formed by surrounding the bridge with the two terminals,
use `Chem.AddHs(Chem.MolFromSmiles(smiles))` as m, obtain p as above,
then compare `p.GetMMFFTorsionParams(m, 0, 1, k, last)` to
`(0, 0, v2, v3)` with the indices from the bridge. Both standard RDKit
variants agreed on all 272 forward quartets. For all-zero triples
RDKit reports None. The static plus variant is an OCL data contract.

## Verification

All six tests passed twice on pin `8b796f0e` and once on `4a80692d`
with assertions enabled. The six tests alone reached 605/668 lines
and 689/911 branches of type.Atom, 119/139 lines and 94/175 branches
of table.Torsion and all 16 lines of its Kb class on JaCoCo 0.8.13.

Four isolated pin mutations were rejected. Removing the donor-acceptor
depth scaling broke both mixing and energy checks. Replacing the radial
derivative multiplier 7 with 6 broke the gradient check. Ignoring the
second H endpoint broke filtering. Doubling the 0.15 empirical torsion
factor broke coefficient selection. No new discrepancies were observed.

## Binding the empirical lookup to Java

The initial no-match test used only CSV rows. The review check rejected
the missing Java method mapping. Before checking for absence of every
candidate key, the test now verifies the table length and all five key
columns in order for every Java row in all three table sets. Expected
keys still come from the source files. The absence check therefore also
detects loading the wrong parameter variant.
