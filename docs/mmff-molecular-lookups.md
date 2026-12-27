# Molecular MMFF parameter lookups

[MmffMolecularLookupTest](../validation/java/src/test/java/MmffMolecularLookupTest.java)
covers 48 molecular angles in both directions across MMFF94, MMFF94s and
MMFF94s+, for 288 molecular lookups. This complements the [saturated
angle panel](mmff-angle-plane.md) with ions, aromatic centers, conjugated
bonds, linear centers, small rings and explicit H endpoints.

## Parameter provenance

For each SMILES and index triplet in the test, RDKit 2025.09.3 supplied
an independent set of type and angle expectations. Both RDKit variants
gave identical results. This is a comparison between implementations of
the same parameter model. The three Java variants use the same angle
resource. Boron in B(O)O and SF₆ did not yield parameter objects in
the comparison and have no expectations in this panel.

```python
from rdkit import Chem
from rdkit.Chem import AllChem

m = Chem.AddHs(Chem.MolFromSmiles(smiles))
for name in ("MMFF94", "MMFF94s"):
    p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant=name)
    types = [p.GetMMFFAtomType(i) for i in sites]
    kind, k, theta = p.GetMMFFAngleBendParams(m, *sites)
```

For each class and center type, a separate CSV lookup matched the sorted
terminal types at successive columns of `def.csv` to `angle.csv`.
Both resources are in the [parameter directory](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94).
Rows are zero-based after the count and column types. Nine raw force
constants are zero and require a positive empirical value. The effective
constants allow 10⁻¹² absolute error for independent binary64 evaluations.
The angles in degrees and row identities must match exactly.

## Carbon dioxide

[Upstream PR 186](https://github.com/Actelion/openchemlib/pull/186)
changed the assignment in commit `2f606893`. The carbon of CO₂ is
two-connected. Both oxygens are carbonyl oxygens in the corrected
assignment. The original type treats them as carboxylate oxygens and
assigns a total formal charge of −1 to a neutral molecule. RDKit
2025.09.3 also returns the old types. The separate control uses a static
`PIN` selector. The checked-in test always requires the pinned behavior.

| Quantity | Pin 8b796f0e | Release 2026.12.2 and snapshot 4a80692d |
| --- | ---: | ---: |
| MMFF types | 32, 4, 32 | 7, 4, 7 |
| Formal charges | −0.5, 0, −0.5 | 0, 0, 0 |
| Equilibrium C–O distance in Å | 1.405 | 1.176 |
| Force constant | 0.5944294056653646 | 0.7101813902719705 |

The old distance follows from `covrad.csv` as 0.77 + 0.72 − 0.085
because the electronegativity difference is one. The corrected pair
uses the class-zero 4–7 row of `bond.csv`. Both angles use row 708
with a 180° target. For equal bond lengths r, the independent
force-constant calculation reduces to 1.75 × 3.045² × 1.016 / (2rπ²).

## Resource isolation and checks

Crossed constructor arguments load the static out-of-plane parameters
with ordinary torsions and vice versa. Out-of-plane row 38 changes
from −0.020 to +0.015. Torsion row 22 changes its third coefficient
from 0.427 to 0.418. Editing a returned coefficient object leaves its
table unchanged. The atom and van der Waals tables skip types 83–86.
A charge increment control distinguishes explicit and fallback bond
classes in both directions.

Run `python3 scripts/project.py test-java` after integration. Focused
`javac -proc:none` and `java -ea -jar <junit-console> execute` runs
passed all four methods twice on the pin and once with the
[search fixes](mmff-file-search.md). Both later builds passed all four
using a separately compiled copy with only `PIN` set to false. Opposite
selectors failed only the CO₂ control on each build. Combined scratch
mutations suppressing empirical constants, making out-of-plane constants
positive and removing the type gap failed all four methods.
