# Molecular coverage of MMFF out-of-plane rows

[MmffPlaneAtlasTest](../validation/java/src/test/java/MmffPlaneAtlasTest.java)
exercises each of the 117 out-of-plane keys with a molecular site.
The 98 synthetic inputs include five-membered heterocycles, fused
aromatics, carbonyls, iminium ions, guanidinium ions, sulfinates and
N-oxides. The earlier [plane tests](mmff-angle-plane.md) use orthogonal
reference axes. This panel checks all three terms together, with oblique
axes and an independent analytic inversion path.

## Independent assignments

RDKit 2025.09.3 supplied atom types and coefficients before the OCL
comparison. A separate dictionary keyed by centre type and sorted
neighbour types located the zero-based rows in the
[MMFF94 resource](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/outofplane.csv).
There are 89 direct keys and 28 full wildcards. The static variants
share keys. MMFF94s+ uses the MMFF94s out-of-plane file. The two toolkits
share MMFF ancestry, so this checks implementation and data consistency,
without experimental validation.

To reproduce the independent assignments from the project root, run the
following with RDKit 2025.09.3. All heavy atom indices start at zero.

```python
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem

source = Path("validation/java/src/test/java/MmffPlaneAtlasTest.java").read_text()
lines = source.split('"""')[1].strip().splitlines()
assert len(lines) == 117
for line in lines:
    row, smiles, index, center, a, b, c, k, ks, level = line.split()
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    j = int(index)
    i, l, m = [x.GetIdx() for x in mol.GetAtomWithIdx(j).GetNeighbors()]
    for name, value in [("MMFF94", k), ("MMFF94s", ks)]:
        p = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=name)
        assert p.GetMMFFAtomType(j) == int(center)
        assert sorted(p.GetMMFFAtomType(v) for v in (i, l, m)) == list(map(int, [a, b, c]))
        assert p.GetMMFFOopBendParams(mol, i, j, l, m) == float(value)
```

Java adds explicit hydrogens and prepares CIP helpers before constructing
a fresh MMFFMolecule. It checks all six permutations of the neighbours
for each variant, 2,106 lookups in total. Eight rows have zero coefficients.
To distinguish rows with coincident coefficients, a separate scratch
run replaced only the last column of a copy of outofplane.csv with
`(row + 1) / 128`, exactly representable in binary. Load this copy from
the classpath using the public table.OutOfPlane constructor with each
variant's Tables instance. Every lookup returned the intended row tag
both on the pin and on the combined proposals.

**mmffparam-001** also affects the fused carbon at index 7 of benzofuran.
Row 105 is the sole static discrepancy. RDKit gives −0.011 for both
variants. The pin gives −0.010 for both static variants, changing both
the energy and the gradient. The [existing correction](mmff-static-plane.md)
is exercised separately in fusedCarbon. The other three tests cover the
remaining 116 rows.

## Geometry and derivative checks

Use Å, kcal/mol and radians. Write K for 143.9325 times the selected
coefficient. For each choice of displaced atom, project its vector onto
the plane spanned by the other two, orthogonalizing the second axis
against the first. The unsigned elevation is atan2 of the residual length
and projected length. The sum of all three squared elevations times K/2
predicts the energy. The test differentiates that independent expression
by centred five-point differences for all twelve Cartesian components,
including the centre. A nonzero gradient seed checks accumulation. The
two transformed frames translate and cyclically permute the axes, one
with an additional inversion. Inputs and derivatives at unrelated atoms
must be unchanged.

For the analytic check, put three equally spaced spokes of radius r
at height h relative to the centre. For |h/r| ≤ 0.5 the scalar triple
product and projected length yield

```text
χ = atan2(3rh, r² − 2h²)
dχ/dh = 3r(r² + 2h²) / ((r² + h²)(r² + 4h²))
E = 3Kχ²/2
```

All spokes contribute equally to dE/dh. Each axial derivative is
Kχ dχ/dh. By reflection symmetry the tangential derivative vanishes.
Uniform scaling leaves angles unchanged, so the radial derivative is
−h/r times the axial one. Translation invariance fixes the central
gradient. Check radii 1, 1.5 and 2 at zero slope and at both signs
of 0.01, 0.2 and 0.5. The frames test the local terms in isolation.
They make no assumption about stable molecular geometries.

## Local evidence

Run `python3 scripts/project.py test-java` after setup. Four focused
tests passed twice with assertions enabled and once disabled on 8b796f0e.
They also passed on 46b34fc3 and, with the proposed static coefficient,
on combined tree 18becf9a. The corrected expectation on the pin failed
only fusedCarbon. Omitting the first endpoint's x cosine correction in
OutOfPlane.getGradient failed all three gradient tests while leaving
tableToMolecule intact.

The 351 site and variant pairs gave 1,053 oblique and 7,371 pyramid
frames. A temporary pin run recorded maximum absolute errors. The
analytic bounds allow floating-point rounding through normalization,
projection, angular conversion and summation. The finite differences
use a common truncation allowance. Halving the step reduced the maximum
error by roughly 16, as expected for the fourth-order stencil.

| Check | Maximum absolute error | Bound |
| --- | ---: | ---: |
| Oblique energy | 7.11e−15 | 1e−13 |
| Transformed gradient | 4.27e−14 | 2e−13 |
| 12,636 derivatives at 1/512 Å | 2.12e−8 | 3e−8 |
| 12,636 derivatives at 1/1024 Å | 1.32e−9 | 3e−8 |
| Pyramid energy | 3.56e−14 | 3e−13 |
| Pyramid gradient | 2.85e−13 | 2e−12 |
