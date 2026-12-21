# MMFF fallback parameter selection

[Six JUnit tests](../validation/java/src/test/java/MmffDefaultsAuditTest.java)
extend the [row checks](mmff-panel.md) for pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Run
`python3 scripts/project.py test-java` after integration.
The tests use synthetic molecules with explicit hydrogen atoms and
CIP helpers before MMFF typing.

## Key spaces and table contracts

Read the [source CSVs](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94)
independently of the packaged loaders. Compare integer keys and
parsed decimal coefficients exactly. This checks selection and data
integrity. Accuracy of the underlying parameter fits remains unassessed.

- Check all 495 equivalence cells. The first column contains the
  one-based type. Types 83–86 have zero replacement entries. Check
  that independently constructed tables do not share mutable row arrays.
- Compare raw binary lookup to dictionaries over ordered keys 0–54.
  CovRad has 18 hits and 37 misses. Bndk has 58 hits and 2,967 misses.
  HerschbachLaurie has 25 hits and 3,000 misses. Raw search must match
  the stored ordering. The molecule-level APIs normalize reversed bonds.
- Search all 125 ordered triples of period codes 0–4. There are 30
  default stretch-bend rows and 95 misses. A negative table probe puts
  terminal Br in the middle of a C–Br–H tuple. StretchBend.valid rejects
  it, Dfsb.index returns −1 and Dfsb.kb returns zero. This probe makes
  no claim that the tuple describes a valid angle.

## Molecular lookups

For MMFF94, use C and Si centers and all unordered pairs from H, methyl,
Cl, Br and I. Complete the center with hydrogen. These 30 molecules
represent every default row, each checked in both directions. Enumerate
the expected period keys independently in center, lower and upper
terminal order. Verify expected atomic numbers and MMFF types before
checking lookup. Six triples have a specific stretch-bend parameter
and 24 use defaults. For the angle index 17 have an exact row and 13
use the zero-terminal wildcard. All are acyclic single-bond examples
with type code zero. No equivalence level between the exact and
wildcard rows is required for these terminals.

The 15 bond examples use one direct hit (ethane), seven element defaults
and seven Herschbach–Laurie fallbacks. Check both directions. For Cl–Cl
the covalent radii give 2.02 Å and the sixth-power rule gives
3.5 × (1.99/2.02)⁶. For F–F the radii give 1.48 Å, the element default
is absent and the period rule gives 10^((2.41 − 1.48)/1.18). Allow four
binary64 ULPs for lengths and eight for force constants to accommodate
power evaluation and rounding.

Use RDKit 2025.09.3 as a separate MMFF94 implementation for the stored
bond values and the four isolated stretch-bend fixtures. The parameter
sources have shared heritage. These Python calls reproduce the comparisons
for the first heavy bond and, where applicable, a hydrogen on atom zero.

```python
from rdkit import Chem
from rdkit.Chem import AllChem

def probe(smiles, angle=False):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94")
    print(p.GetMMFFBondStretchParams(m, 0, 1))
    if angle:
        h = m.GetNumHeavyAtoms()
        print(p.GetMMFFBondStretchParams(m, h, 0))
        print(p.GetMMFFAngleBendParams(m, h, 0, 1))
        print(p.GetMMFFStretchBendParams(m, h, 0, 1))

probe("ClBr")
for smiles in ("CBr", "[SiH3]Cl", "CC", "CCl"):
    probe(smiles, True)
```

## Isolated stretch-bend energy

Fix H–center–X at 90° and independently displace each bond by −0.1, 0
or +0.1 Å around its reference length. Compute the expected energy
in kcal/mol as 143.9325 × radians(90 − θ₀) × (kH ΔrH + kX ΔrX).
The four fixtures include asymmetric coefficients, a zero coefficient
and a negative coefficient. Evaluate both terminal orders in MMFF94,
MMFF94s and MMFF94s+ for 216 comparisons. Allow 3e−14 kcal/mol absolute
for length subtraction and multiplication. A silane control checks
that two zero coefficients produce no emitted term.

All six tests passed twice on the pin with assertions enabled and once
on 8172df5a. Three temporary classpath resource substitutions were
detected. Replacing the first fallback zero for type 83 failed the
equivalence check. Swapping the H–C–Br directional constants failed
both molecular lookup and energy checks. Swapping the Herschbach–Laurie
columns after the reference length for periods 3 and 4 failed the bond
panel. The pinned files remained unchanged.
