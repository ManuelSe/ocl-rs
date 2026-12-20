# Molecular properties and predictions

[PredictionAuditTest](../validation/java/src/test/java/PredictionAuditTest.java)
runs through `python3 scripts/project.py test-java` after integration.
Nine focused Maven tests passed with no skips on 8b796f0e and 2d39ecf3.
Two of these reproduce discrepancies. No reference values were promoted.

## Neutral compounds and independent checks

All inputs are hand-written SMILES. Apply MoleculeStandardizer mode 0 and
initialize CIP helpers. Keep salts, charges and isotope stripping outside the
neutral panel. Integer masses use nominal C 12, H 1, N 14, O 16 and S 32.
Count each N or O once for the OCL acceptor proxy, including amide nitrogens.
Donors in the panel are N or O sites with hydrogen. All quantities are
dimensionless counts except mass in Da and topological PSA in Å².

| Graph | Formula | Non-H | Donors | N + O | RDKit TPSA | OCL convention |
|---|---|---:|---:|---:|---:|---:|
| Aspirin | C9H8O4 | 13 | 1 | 4 | 63.60 | 63.60 |
| Paracetamol | C8H9NO2 | 11 | 2 | 3 | 49.33 | 49.33 |
| Naproxen connectivity | C14H14O3 | 17 | 1 | 3 | 46.53 | 46.53 |
| Lidocaine | C14H22N2O | 17 | 1 | 3 | 32.34 | 32.34 |
| Caffeine | C8H10N4O2 | 14 | 0 | 6 | 61.82 | 58.44 |
| Ibuprofen connectivity | C13H18O2 | 15 | 1 | 2 | 37.30 | 37.30 |
| Sulfamethoxazole | C10H11N3O3S | 17 | 2 | 6 | 106.60 | 106.60 |

The independent comparison used RDKit 2024.09.6, NumPy 2.2.6 and Python
3.12.3 in a scratch environment. For each panel or fragment SMILES the
following functions reproduce the cross-check without an OCL dependency.

```python
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as d

def check(smiles):
    m = Chem.MolFromSmiles(smiles)
    return (d.CalcMolFormula(m), m.GetNumHeavyAtoms(), d.CalcNumHBD(m),
            d.CalcNumRings(m), d.CalcNumAromaticRings(m),
            d.CalcTPSA(m, includeSandP=True))
```

Two differences were traced to atom typing. Caffeine has two rings.
RDKit assigns aromaticity to both. In the pinned OCL model only the
five-membered ring is aromatic. The two other tertiary N sites therefore
contribute 3.24 each instead of 4.93. For nitrobenzene RDKit gives 43.14,
while the [OCL model](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/prediction/PolarSurfaceAreaPredictor.java)
uses the dedicated nitro N contribution 11.68 plus two carbonyl-like O
contributions of 17.07. The suite checks these conventions explicitly.
The smaller examples cover aziridine, epoxide, sulfoxide, nitrile, phosphine,
pyridine, furan, thiol and a zero-contribution hydrocarbon. Absolute TPSA
roundoff budgets are 0.00001 for these examples and 0.00005 for the panel,
allowing several single-precision operations on the stated increments.

## Model limits and checks

- The separate OCL total-area regression was trained using ChEMBL 20
  structures of mass 200–700. Smaller structures exercise arithmetic only.
  Check the polar and nonpolar partition, sum and fraction. No prediction
  here establishes experimental accuracy, efficacy or safety.
- Check logP and logS after IDCode reconstruction. Allow 0.00001 absolute
  difference for reordering float additions on these small molecules.
  The per-atom logP sum in original order must agree exactly. Unsupported
  xenon gives a warning and only the baseline scores. These are model
  outputs, not evidence of measured partition or solubility.
- Reconstruct the unindexed druglikeness score from typed fragment entries.
  Indexed and unindexed scores initially differed. Their packaged resources
  contain 5263 and 5294 fragment rows respectively, after excluding the index
  header. Test supplied versus generated indexes within the indexed model.
  Check the composite drug score at four logistic midpoints, where the result
  is (3/4)⁴, plus the 0.8 and 0.6 model penalty multipliers.
- The property labelled non-H uses getAtoms(), which retains isotopic hydrogen.
  Ethanol has three atoms of atomic number greater than one even when the
  property reports four after OH isotope substitution. The test separates
  those definitions. Globularity also centers and rotates coordinates in
  place. No caller was found requiring immutable input. Both behaviours
  are recorded as compatibility observations pending clarification.

## Pending discrepancies

**prediction-001.** Assess aspirin then methane on one thread.
[DruglikenessPredictor](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/prediction/DruglikenessPredictor.java)
returns −1 for methane, yet getDetail returns the same 56 rows as for
aspirin. Cancellation after a fresh successful call also retains that list.
Both cases give null on a new predictor. Clearing the field on entry
restored the fresh results and preserved an aspirin reassessment.

**prediction-002.** [GlobularityCalculator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/prediction/GlobularityCalculator.java)
intends NaN when the first principal extent is zero. Starting maxima at
the smallest positive double gives a point the ratio 1 and a unit line
a positive thickness. Negative initial maxima restored NaN and zero.
The independent control uses four synthetic sites with diagonal scatter
matrix diag(4, 4, 4z²) and extents 2, 2, 2z in the selected axes. Check
z = 0, 1/4, 1/2 and 1 before and after exact integer translation.
Both candidates were tested separately against 2d39ecf3 with all seven
healthy methods. Neither change has been independently accepted.
