# MMFF94s out-of-plane parameters

[MmffStaticPlaneTest](../validation/java/src/test/java/MmffStaticPlaneTest.java)
covers the 12 rows with different coefficients between the pinned
MMFF94 and MMFF94s tables. MMFF94s+ shares the static out-of-plane
resource. Run `python3 scripts/project.py test-java` after setup.
The Java observations remain pinned. No changed parameter is accepted
as a reference in this test.

## mmffparam-001

In 3-phenylfuran and 3-phenylthiophene, carbon 4 in the SMILES below has
MMFF type 64. Its phenyl neighbour 3 has type 37. The two remaining
neighbours 8 and 5 have types 63 and 64 respectively. The exact key
37–64–63–64 selects zero-based row 105, file line 108. OCL returns
−0.011 with MMFF94 and −0.010 with MMFF94s and MMFF94s+. The discrepancy
occurs on 8b796f0e, 2026.12.2 and 4a80692d.

The [Merck MMFF94s file distributed with Open Babel 3.1.1](https://github.com/openbabel/openbabel/blob/openbabel-3-1-1/data/mmffs_oop.par#L114)
marks this parameter C94 and gives −0.011. [Halgren’s MMFF94s paper](https://pubmed.ncbi.nlm.nih.gov/34376030/)
and the [validation suite description](https://www.ccl.net/cca/data/MMFF94s/)
describe the static adjustments at delocalized trigonal nitrogen centres.
The atom here is carbon. The actual parameter file provides the numerical
evidence. No validation-suite structures are used.

A local comparison parsed the four numeric atom-type fields and the
coefficient in `mmffoop.par` and `mmffs_oop.par` from Open Babel
3.1.1+dfsg-9ubuntu5. All 117 keys matched in each variant. All 117
MMFF94 coefficients and 116 of 117 MMFF94s coefficients agreed. The
same comparison of five-field torsion keys and three coefficients
against `mmfftor.par` and `mmffs_tor.par` found full agreement for
926 rows per variant. These libraries share MMFF ancestry.

The two OOP parameter files carry Merck copyright notices. This audit
records the isolated mismatch and does not redistribute the files.
The OCL static CSV has no provenance comment and has been unchanged
since import 001a9c59 on 2019-02-18. The accompanying Java source then
identified ActelionMMFF94, credited Paolo Tosco and Daniel Bergmann
and carried an Idorsia GPLv3-or-later header. The pin’s OutOfPlane.java
carries the Actelion three-clause BSD header. No rationale for a separate
carbon adjustment was found. The evidence supports a parameter discrepancy
with the published model, without establishing how it arose.

A second check used RDKit 2026.03.4 on both synthetic molecules. It
returns −0.011 throughout, including all permutations of the neighbours.

```python
from itertools import permutations
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers as ff

for smiles in ("c1ccc(-c2ccoc2)cc1", "c1ccc(-c2ccsc2)cc1"):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for name in ("MMFF94", "MMFF94s"):
        p = ff.MMFFGetMoleculeProperties(m, mmffVariant=name)
        assert [p.GetMMFFAtomType(i) for i in (3, 4, 8, 5)] == [37, 64, 63, 64]
        for i, k, l in permutations((3, 8, 5)):
            assert p.GetMMFFOopBendParams(m, i, 4, k, l) == -0.011
```

## Energy and controls

For each site, test all six neighbour orders and each of the three emitted
terms. Place two unit vectors along x and y and the third along
(0.6 cos θ, 0.8 cos θ, sin θ). Evaluate θ at −0.5, 0 and +0.5 radians.
The signed bend may change orientation with plane order. Squaring it
gives energy 143.9325 k θ² / 2 in kcal/mol. Project the moving atom’s
gradient on its tangent to obtain 143.9325 k θ in kcal/mol/radian.
Absolute bounds of 4e−15 and 2e−14 allow rounding in normalization,
inverse sine and projection.

At 0.5 radians one isolated static term gives −0.179915625 kcal/mol
on the pin and −0.1979071875 with the proposed correction. The adjacent
carbon bearing H and the phenyl carbon retain 0.006 and 0.035.
All 11 genuine static changes at nitrogen are independently covered,
including two wildcard assignments. The six type-10 constants become
0.015 and the five type-40 constants become 0.030.

**Compatibility.** The isolated proposal changes one value in
`94s/outofplane.csv`. Both MMFF94s and MMFF94s+ can yield different
energies, gradients and minimized geometries for sites using that row.
MMFF94 remains unchanged. No experimental validation is implied.

## Verification

Two tests passed twice on the pin and once each on 2026.12.2 and
4a80692d. Repeating with the isolated corrected resource and the
corrected assertions passed on each build. Corrected assertions on
unchanged parents failed only `phenylSubstitutedCarbon`.

The pin passed 67 targeted mechanics tests. Pairing the changed resource
with the original CSV expectations failed only `MmffCsvTest.allPackagedTables`
and `MmffPanelTest.torsionAndOutOfPlaneVariants`, confirming sensitivity
to the exact resource. With a matching scratch CSV the same tests passed
67/67. No pinned resource or existing comparison was modified.

| Static CSV | SHA-256 |
| --- | --- |
| Pinned | `566902f15920f89d04aa4a10bedc318c9c606db4053876a1fff1b8bdd85c8285` |
| Isolated proposal | `8d98fd8e508124dc7fca8b5422e5a68b62769f77e1d55dd7e137cc9e569c1f7f` |
