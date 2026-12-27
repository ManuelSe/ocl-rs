# MMFF torsion variants and wildcard priority

[MmffTorsionVariantTest](../validation/java/src/test/java/MmffTorsionVariantTest.java)
extends the [torsion examples](torsion-parameters.md) and the
[table audit](mmff-panel.md). Run `python3 scripts/project.py test-java`
after setup. The panel covers every keyed difference between the three
torsion tables. It does not establish experimental accuracy.

## Parameter selection

The test reads the pinned CSV data directly and compares dictionaries by
torsion class and four atom types. MMFF94 and MMFF94s have the same 926
keys, with 42 changed coefficient triples. The 930-row MMFF94s+ table has
seven changes from MMFF94s and four additions. None overlaps the 42
earlier changes. Each of these 53 keys must be selected by at least one
molecular probe. In 45 synthetic molecules the 70 targeted paths are
evaluated forwards and backwards against all three variants. The test
checks the actual atom types, torsion class, selected coefficients and
presence or absence of the term in the list returned by `findIn`.

Each line in the Java panel gives the SMILES, four zero-based atom indices,
primary torsion class, four MMFF atom types and two zero-based row numbers
excluding headers. The first row applies to MMFF94 and MMFF94s and the
second to MMFF94s+. The carbon ring in cyclopentene uses OCL code 50,
primary class 5 and secondary class 0. All targeted paths can be resolved
under the primary class.

The standard variants were checked independently with RDKit 2026.03.4
including the reverse direction. To reproduce a comparison, substitute
the SMILES and four indices from the panel in the following Python code.

```python
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers as ff

m = Chem.AddHs(Chem.MolFromSmiles("CCNC=O"))
path = (5, 0, 1, 2)
for variant in ("MMFF94", "MMFF94s"):
    p = ff.MMFFGetMoleculeProperties(m, mmffVariant=variant)
    print([p.GetMMFFAtomType(i) for i in path])
    print(p.GetMMFFTorsionParams(m, *path))
    print(p.GetMMFFTorsionParams(m, *path[::-1]))
```

The H–C–C–N example changes V3 from 0.427 to 0.418 kcal/mol. Zero terms
are represented by `None` in the RDKit comparison. As an additional
local check, all 926 keys and triples in each standard table matched
`mmfftor.par` and `mmffs_tor.par` respectively from Open Babel 3.1.1.
These implementations share MMFF heritage. The MMFF94s+ overrides
are an OCL-specific data contract.

## Controls

In a fixed central order an exact match takes precedence over one wildcard
and then two wildcards. A one-sided match uses the third column of
`def.csv` for the retained end. No panel member matches two competing
one-sided entries. The probes reach nine of the ten one-sided keys.

* In `FCC=C1CCC1`, reducing terminal type 30 to 2 selects the
  `0,0,1,2,2` key with V3 = −0.650. Keeping 30 would give zero.
* In `FC1C=CC1`, the same reduction means the class-0 key
  `0,0,20,30,30` does not match. No reduced type equals 30 in this
  column of the source table. The selected two-ended wildcard gives zero.
  RDKit agrees. This is a limitation on molecular coverage for this key.
* In phenylthiophene the class-1 path 37–37–63–44 selects the added exact
  MMFF94s+ term. The adjacent path ending at type 64 retains the wildcard.

## Independent harmonic recovery

Use a 1.5 Å central bond along (0.6,0.8,0). The first terminal bond points
along z. Rotate the last terminal in the plane normal to the axis, at unit
radius. For 16 evenly spaced angles beginning at π/16, compute the energy
and project the gradient of the moving atom onto the tangent. This gives
the angular derivative D, also when the term is constructed in reverse.

The MMFF torsion potential has constant term (V1 + V2 + V3)/2 and cosine
amplitudes V1/2, −V2/2 and V3/2. Orthogonality on this grid gives two
independent measurements of each coefficient. With sign s positive for
harmonics 1 and 3 and negative for 2, average over the 16 points.

`Vh = 4s mean(E cos(hθ)) = −4s mean(D sin(hθ)) / h`

This recovers the signed amplitudes without evaluating the OCL polynomial
as the oracle. The 420 directed scans give 6,720 energy and gradient pairs.
Absolute bounds of 2e−13 and 3e−13 kcal/mol cover trigonometric rounding,
coordinate subtraction, projections and cancellation during summation.

Both tests passed twice on 8b796f0e and once each on 2026.12.2 and
4a80692d. The pin passed 65/65 targeted mechanics checks. Five isolated
mutations were caught, substituting the preceding table for each static
variant, bypassing reduction at one end, changing the second harmonic's
sign, or changing the third harmonic's derivative multiplier.
