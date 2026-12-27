# MMFF torsions in a five-membered aromatic N-oxide anion

## mmffparam-003

The earlier [single-bond probe](mmff-empirical-torsions.md) found
1.8 kcal/mol from OCL and 3.6 from RDKit for a torsion centered on
types 76 and 82. That comparison alone left the convention open.
[MmffAromaticResonanceTest](../validation/java/src/test/java/MmffAromaticResonanceTest.java)
adds a symmetry check that requires no library comparison.

### Why these two sites must agree

Use zero-based SMILES order. Oxygen 0 is attached to nitrogen 1, with
ring sequence N1–N2–C3–C4–N5. The two drawings differ only in charge
localization and the adjacent double bond. No proton moves. The same
carbon pair is double bonded in both.

| Drawing | N1=N2 | N1=N5 | Pinned V2 about 1–2 | Pinned V2 about 1–5 |
| --- | --- | --- | ---: | ---: |
| `[O-][n+]1ncc[n-]1` | Yes | No | 4.8 | 1.8 |
| `[O-][n+]1[n-]ccn1` | No | Yes | 1.8 | 4.8 |

The explicit Kekulé forms `[O-][N+]1=NC=C[N-]1` and
`[O-][N+]1[N-]C=CN=1` give the same respective results. All four
share a canonical IDCode. Both N–N bonds are aromatic and the ring
itself passes MMFF aromaticity. The two localized double bonds and
the lone pair of the negative ring nitrogen give six π electrons.
Exchanging sites 2 and 5 together with 3 and 4 leaves the delocalized
ring and its substitution unchanged.

The MMFF types in index order are 32, 82, 76, 78, 78, 76, 5 and 5,
including the two explicit hydrogens. The [MMFF charge assignment](mmff-charge-assignment.md)
shares the negative charge equally between the two type 76 sites.
Each has formal charge −0.5 and partial charge −1.119 in elementary
charge units. The complete partial charge vector matches RDKit within
1e−14 and sums to −1. Equivalent sites require equivalent torsion
parameters. The coordinate-dependent energies of the two sites need
not be equal at a distorted geometry. The **total at fixed coordinates**
must be independent of which resonance drawing was used.

### Why 3.6 is proposed

[Torsion.getForceConstants](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Torsion.java)
checks exact and wildcard rows first. No central 76–82 row occurs in
any of the three packaged torsion tables, as checked by
`MmffEmpiricalTorsionTest.centralPairs`. Both [atom types](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/type/Atom.java)
are assigned in MMFF-aromatic five-membered rings. Type 76 is N5M,
and type 82 is the N-oxide nitrogen. Only 82 carries the aromatic
flag in [atom.csv](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/atom.csv).
The same flags appear in Merck's `mmffprop.par` shipped with Open Babel
3.1.1. The missing flag bypasses Rule B.

- The localized double bond reaches Rule C. Multiple-bond codes 0
  and 1 select V2 = 6 × 0.4 × 2 = 4.8 kcal/mol.
- The localized single bond reaches Rule G. Type 76 supplies a π lone
  pair and type 82 has multiple-bond code 1. Both nitrogen atoms have
  period key 1. V2 = 6 × 0.15 × 2 = 1.8 kcal/mol.
- Rule B uses valences 2 and 4, so β is 6. The lone pair gives the
  factor 0.3 and both nitrogen U values are 2. V2 = 6 × 0.3 × √(2 × 2)
  = 3.6 kcal/mol. V1 and V3 vanish in all three calculations.

Symmetry requires equality and leaves the magnitude unspecified.
Merck's `mmfftor.par` and `mmffs_tor.par` mark the 76–76, 76–78
and 59–82 default rows as E94, indicating an empirical assignment.
All give V2 = 3.6. The first two show related type 76 environments.
Type 59 in the third has the same valence, π lone-pair indicator and
U as 76. This is supporting evidence only. The 65–82 E94 entry has
V2 = 6 even though today's Rule B would predict 3 for those valences.
The explicit entry stays in force. Another control, 39–82, follows
Rule B with β = 3 and V2 = 1.8.

RDKit 2025.09.3 and Open Babel 3.1.1 both assign 3.6 to the four
affected torsions in each drawing in MMFF94 and MMFF94s. These are
implementations of a shared model. No direct 76–82 parameter or
experimental barrier is asserted. The proposal extends Rule B
only to graph-aromatic 76–82 pairs in either direction after lookup.
It preserves shared flags and [bond typing](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/type/Bond.java).
The MMFF94s+ extension has no overlapping override. Energies, gradients
and potentially optimized geometries can change on affected graphs.

## Geometry and reproducibility

Use the eight Cartesian positions from `fixedGeometry` in Å. The two
central axes lie in xy. For either axis project each end into the
perpendicular plane, using signed transverse distance in xy and height z
as coordinates. Write the ends as (a,b) and (x,z). Their squared sine
is D²/Q, where D = az − bx and Q = (a² + b²)(x² + z²). The energy
difference for a coefficient change d is dD²/Q. Its derivative with
respect to the last height is 2dD(a − Dz/(x² + z²))/Q. Apply this to
paths (0,1,2,3), (5,1,2,3), (0,1,5,4) and (2,1,5,4). Only the first
two contribute to the z derivative at atom 3. The test reconstructs
the pin from these corrections to the independent whole-field values.

| MMFF94, MMFF94s and MMFF94s+ | Energy, kcal/mol | ∂E/∂z₃, kcal/mol/Å |
| --- | ---: | ---: |
| Original, N1=N2 | 4.07630537 | 30.74545172 |
| Original, N1=N5 | 3.80862395 | 28.76984876 |
| Proposed, either | 3.98110713 | 29.95521054 |

The absolute energy limit is 1e−11 kcal/mol. A centered difference
with ±1e−5 Å and a 2e−8 kcal/mol/Å limit allows for cancellation and
truncation for this coordinate. Reproduce the external values as follows.

```python
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers as ff

xyz = [(0,2.39,.15), (0,1.1,0), (1.075,.345,0), (.675,-.938,.2),
       (-.675,-.938,0), (-1.075,.345,0), (1.31,-1.82,.26), (-1.31,-1.82,0)]
for variant in ("MMFF94", "MMFF94s"):
    for s in ("[O-][n+]1ncc[n-]1", "[O-][n+]1[n-]ccn1"):
        m = Chem.AddHs(Chem.MolFromSmiles(s))
        pose = Chem.Conformer(8)
        for i, point in enumerate(xyz):
            pose.SetAtomPosition(i, point)
        m.AddConformer(pose)
        p = ff.MMFFGetMoleculeProperties(m, mmffVariant=variant)
        for path in ((0,1,2,3), (5,1,2,3), (0,1,5,4), (2,1,5,4)):
            print(p.GetMMFFTorsionParams(m, *path))
        field = ff.MMFFGetMoleculeForceField(m, p)
        print(field.CalcEnergy(), field.CalcGrad()[11])
```

For Open Babel put one SMILES in `one.smi`, run
`obabel one.smi -h --gen2d -O one.sdf` and inspect the torsion section
of `OMP_NUM_THREADS=1 obenergy -ff MMFF94 -v one.sdf`. Repeat for
MMFF94s. Single-threaded output avoids interleaved labels. Open Babel
assigns formal charges of −1/3 to sites 2 and 5 and partial charges
of about −1.035667. Only its torsion coefficients were used here.

## Verification

- Offline Maven `-Dtest=MmffAromaticResonanceTest,MmffEmpiricalTorsionTest`
  passed eight tests on 8b796f0e. Direct JUnit with assertions enabled
  checked the five new tests on the pin, 2026.12.2, 4a80692d and local
  cumulative 66e4b665. All five passed before and after with the
  corresponding expectations. Corrected checks failed `pairedTorsions`,
  `fiveMemberedRings` and `fixedGeometry` on each unchanged build.
  The only affected earlier control was
  `MmffEmpiricalTorsionTest.aromaticClassControl` (1.8 → 3.6). Its
  separate one-line correction passed on all four isolated candidates.
  The Java 8 draft printed the two pairs above before and 3.6 twice
  on each line after the change.
- Of 98 adjacent tests, 97 stayed green with the old expectations on the
  patch. All 103 including the five new tests passed with the corrected
  expectations. Thirteen tests also passed alongside mmffparam-001 and
  mmffparam-002 on the pin and cumulative build. Mutations restricting
  the fix to one direction, halving β or changing the shared type 76
  flag were all detected.
- `fiveMemberedRings` places one N-oxide in four slots after `[n-]` and
  fills the remaining three with C or N. Across 32 encodings, 24 single
  and 16 double 76–82 bonds are distinguished from 120 control bonds.
  All 160 paths are checked in both directions and three variants with
  a coefficient tolerance of 2e−14 kcal/mol. A separate MMFF94 check
  took each of `[n-]`, `[nH]`, `o`, `s` as the first site, then every
  four-site sequence from `c`, `n`, `[n+]([O-])`, `[nH+]` with at most
  one positive center. The 320 synthetic inputs give 168 distinct RDKit
  canonical SMILES. Compare all five successive cyclic quartets per
  input by SMILES atom order excluding the exocyclic O. All atom types
  agreed. Of 1,600 coefficient triples, 1,560 matched RDKit before and
  all matched after, within 1e−10 summed absolute error. Only the 40
  targeted paths in 28 inputs changed.
- A separate local comparison perturbed each of the 24 coordinates by
  Python `Random(217).uniform(-.035,.035)` in atom and xyz order, using
  a single stream for 96 poses. Both resonance drawings in both RDKit
  variants gave identical results for each pose. Across the two drawings
  and three Java variants the original builds missed 576/576 energies
  and 10,368/13,824 derivatives using limits of 1e−11 kcal/mol and
  2e−7 kcal/mol/Å for the complete set of coordinates. All passed with
  the isolated change on the pin and cumulative build. Maximum absolute
  errors were 1.51e−14 kcal/mol and 1.29e−7 kcal/mol/Å with centered
  differences at ±1e−5 Å. Using a five-point stencil at 1e−4 Å reduced
  the maximum derivative error to 3.96e−10 kcal/mol/Å, within the
  separate 2e−9 limit for the higher-order stencil. Original maxima were
  0.2556 kcal/mol and 1.544 kcal/mol/Å. These synthetic structures and
  poses make no claim about stability or population.

The change awaits independent review.
