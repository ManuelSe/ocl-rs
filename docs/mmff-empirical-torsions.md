# MMFF94 empirical torsions and hydrazone typing

## When the parameter table has no matching pair

[MmffEmpiricalTorsionTest](../validation/java/src/test/java/MmffEmpiricalTorsionTest.java)
extends the [variant audit](mmff-torsion-variants.md). The new test
independently reads all 926, 926 and 930 rows of the three packaged
torsion files. No row in either direction has the central types of any of
the 25 probes. Terminal wildcards or a secondary torsion class therefore
cannot account for the selected coefficients. All four indices in each
probe follow SMILES atom order. Hydrogens are expanded before typing.
These are small synthetic parameter environments, including charged
structures, with no stability or population assumptions.

The probe constants follow the empirical rules in
[table.Torsion](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Torsion.java).
They are evaluated per site in the test, independently of the lookup code.
The three Fourier coefficients have units of kcal/mol. The first is zero
in every fallback probe.

| Case | Independent calculation |
| --- | --- |
| A | A linear center removes the term. |
| B | Aromatic V2 uses 6 or 3 for the valence 3/4 pair, times 0.5 or 0.3 for a pi lone pair, times the geometric mean of U. |
| C | P=P gives 6 × 1.25. P=N with one type lacking multiple-bond code 2 gives 6 × 0.4 × √(1.25 × 2). |
| D | Two four-coordinate centers share the geometric mean of V among nine terminal pairs. |
| E and F | One four-coordinate center gives three or six pairs in active probes. The adjacent imine and carbonyl examples suppress the term in both orders. |
| G | The probes separate two lone pairs, a lone pair with multiple-bond code 1, period selection, and the 0.4 and 0.15 conjugation factors. |
| H | Oxygen and sulfur give negative V2 from −√(Wj Wk). Protonated O–O gives −2 and S–O gives −4. The actual table match in CSSC overrides this rule. |
| Residual | For three-coordinate N next to three-coordinate P, V3 = √(1.5 × 2.4)/4. Two-coordinate N next to two-coordinate O gives √(1.5 × 0.2). |

For C, N and O the U value is 2. For Si, P and S it is 1.25.
In that element order V is 2.12, 1.5, 0.2, 1.22, 2.4 and 0.49.
W is 2 for O and 8 for S. The first manual calculation assumed
one-based periods for rule G. In OCL, [period keys](mmff-defaults.md)
start at zero. The higher 0.3 factor applies to P–S, both with key 2.
The N–N and P–N controls use 0.15. This distinction was confirmed
independently with RDKit.

### Geometry

For every path, reverse path and variant, count the emitted term and
check energy and the angular derivative on seven synthetic frames.
Use a 1.5 Å x-axis central bond, with terminal radii 1.3 and 0.9 Å and
different axial offsets. The right-hand terminal rotates by φ radians.
The isolated energy and derivative follow from half-angle identities.

```text
E = V2 sin²(φ) + V3 cos²(3φ/2)
dE/dφ = V2 sin(2φ) − 1.5 V3 sin(3φ)
      = y_last × gradient_z − z_last × gradient_y
```

The 1,050 energy and slope comparisons include zero, π, ±π/2 and π/3.
The 1e−13 absolute limits in kcal/mol and kcal/mol per radian allow for
coordinate and trigonometric rounding. At −0.81 and 0.37 radians, away
from [force-004](torsion-parameters.md), all 3,600 Cartesian derivatives
are also checked with centered differences at ±1e−5 Å. The 1e−8
kcal/mol/Å bound allows for cancellation and second-order truncation.

Both directions of all 25 paths matched the two standard variants in
RDKit 2025.09.3, 100 comparisons. Use the [same RDKit procedure](mmff-torsion-variants.md)
with the first four indices after each SMILES. A missing term corresponds
to the zero triple. The static-plus variant is an OCL extension.

### Separate aromatic convention

In `c1[n+]([O-])[n-]cc1` the 0–1–3–4 quartet has central types 82
and 76. Both libraries see an aromatic bond. The packaged `atom.csv`
and Open Babel 3.1.1 `mmffprop.par` set the aromatic flag on 82 only.
The OCL aromatic-pair rule requires both flags. Rule G therefore gives
V2 = 6 × 0.15 × 2 = 1.8 kcal/mol. RDKit gives 3.6. The separate
`aromaticClassControl` preserves this observation on the pin. A
[later resonance test](mmff-aromatic-resonance.md) checks equivalent
drawings at fixed geometry. Its proposal applies to the central pair
76–82. The corrected control requires 3.6. Review remains open.

## mmffparam-002

[MmffHydrazoneTest](../validation/java/src/test/java/MmffHydrazoneTest.java)
compares the terminal nitrogen in `C=NN` with amines, an N–N=N analog,
heteroatom-substituted imine carbons, anilines, amides, sulfonamides,
a cyanamide and a protonated nitrogen. The type names in
[mmff.type.Atom](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/type/Atom.java)
and the MMFF definitions in Open Babel 3.1.1 `mmffdef.par` list NN=C
as 10 and HNNC as 28. These distinguish a delocalized lone pair from
the ordinary amine pair 8 and 23.

The implementation scans the imine carbon for additional N, O or S.
It skips the atom being typed, two bonds away. The intervening imine
nitrogen is always counted, making the NN=C branch unreachable.
The proposed one-line change skips that imine nitrogen instead. N, O
or S substituents still exclude this assignment. No parameter changes
are proposed. The test includes opposite E/Z inputs, reversed graph
order and all 24 atom orders × six bond insertion orders of `C=NNC`.

### Consequences

For `C=NNC` read signed bond increments from `bci.csv`. The C=N carbon
gets 0.45 − 2 × 0.06 = 0.33 in units of elementary charge. In SMILES
order the next three charges are −0.45 − d, d − h − c and c. Each imine
carbon hydrogen carries 0.06, the N–H hydrogen carries h and the methyl
hydrogens carry zero. This gives zero total charge for both assignments.

| Quantity | Pin | Proposed |
| --- | ---: | ---: |
| N–N transfer d | 0.053 | 0.062 |
| N–H transfer h | 0.36 | 0.37 |
| N–methyl transfer c | 0.27 | 0.3001 |
| V2 per C=N–N–C torsion, kcal/mol | 3.6 | 6.0 |
| Full MMFF94 energy for fixed C=NN, kcal/mol | 37.302128 | 31.231327 |
| Full MMFF94s energy for fixed C=NN, kcal/mol | 37.302128 | 31.231329 |
| Terminal N z derivative in MMFF94, kcal/mol/Å | 0.624824 | 1.489985 |

The central pair changes from 8–9 to 9–10, selecting a different wildcard
in all three torsion files. Both have V1 = V3 = 0. The same change occurs
for each C=N–N–H path in `C=NN`. The full-field example uses the seven
Cartesian positions in `wholeMolecule`, in Å. The corrected fixed energy
and derivative use the independent RDKit calls below. The pin records its
existing observations separately. The static-plus overrides do not apply to
these types. The energy tolerance is 1e−11 kcal/mol and the centered
difference step is 1e−5 Å with a 2e−8 kcal/mol/Å derivative bound.

```python
from rdkit import Chem
from rdkit.Chem import rdForceFieldHelpers as ff

xyz = [(-1.28,0,0), (0,0,0), (.7,1.212,0), (-1.82,.935,0),
       (-1.82,-.935,0), (1.72,1.212,.2), (.19,2.09,-.2)]
for variant in ("MMFF94", "MMFF94s"):
    m = Chem.AddHs(Chem.MolFromSmiles("C=NN"))
    pose = Chem.Conformer(7)
    for i, point in enumerate(xyz):
        pose.SetAtomPosition(i, point)
    m.AddConformer(pose)
    p = ff.MMFFGetMoleculeProperties(m, mmffVariant=variant)
    f = ff.MMFFGetMoleculeForceField(m, p)
    print(variant, f.CalcEnergy(), f.CalcGrad()[8])
    print(f.Minimize(500, 1e-5, 1e-6), f.CalcEnergy())
```

As a separate impact check, Java `minimise(500,1e-5,1e-6)` returned
status zero before and after. The energy changed from 28.352403 kcal/mol
in both standard variants to 26.759444 for MMFF94 and 27.789283 for
MMFF94s. RDKit reached the same corrected values to six decimals.
These minima are observations. They are not optimizer trajectory targets.

### Extended comparison

Construct the input set below and use the [mapped charge procedure](mmff-charge-assignment.md)
with parser seed 5, explicit H and CIP helpers. Match heavy atoms by SMILES
index and H by the index of the parent. Compare types and partial charges
within each element and parent group.

```python
left = "N CN CN(C) c1ccccc1N CC(=O)N CS(=O)(=O)N C[SiH2]N C=CN CON NN CCN"
right = ("=C =CC =C(C)C =Cc1ccccc1 =C(C)c1ccccc1 =CN =CO =CS "
         "=C(C)N =C(C)O =C(C)S =C(F)F =C1CCCCC1 =NC =C(C)C(=O)O C CC")
inputs = {a + "N" + b for a in left.split() for b in right.split()}
inputs.update("""C=NN C=NN(C)C C=NNC CN=NN CC=NNC CC=NN C=NN[SiH2]C
    CC(C)=NN C=N[NH]-[SiH2]C NNC=O NC=O NNN C=NNC(=O)C CC=N/N=C/C
    C=NN=C N=NN C=NNc1ccccc1 C=NN(C)c1ccccc1 C=NN(C)C(=O)C NNC CCCC
    CN(C)C CNN(C)C N=C(N)N [NH3+]N=C C[NH2+]N=C C[N+](C)(C)N=C
    CC=NN(C)C CN=NC CC=NNCC""".split())
```

The 216 SMILES strings represent 201 distinct RDKit canonical SMILES.
Across 3,384 atoms the proposed assignment matched RDKit 2025.09.3
exactly. The change affected 66 inputs and left 150 unchanged on each
build. A separate Open Babel 3.1.1 check used `C=NN` in a SMILES file,
`obabel one.smi -h --gen2d -O one.sdf` and
`obenergy -ff MMFF94 -v one.sdf`. The executable returned 8 and 23,
agreeing with the old behavior despite the named parameter definitions.
Shared MMFF heritage limits the independence of these comparisons.

## Verification

Offline Maven with the pinned JAR and
`-Dtest=MmffHydrazoneTest,MmffEmpiricalTorsionTest test` passed eight
tests without skips. Direct JUnit with assertions enabled passed all eight
on 8b796f0e, 2026.12.2, 4a80692d and local cumulative 66e4b665 with
their original expectations. The corrected expectations failed exactly
`hydrazones`, `mappedChargeIncrements`, `singleTorsion` and
`wholeMolecule` before the isolated patch and passed all eight after.
The Java 8 example changed from 8, 23, 3.6 to 10, 28, 6.0 on every
build. All 90 adjacent pin tests passed with and without the patch.

Separate mutations let an extra oxygen through the hydrazone exclusion,
flipped the sign of the chalcogen coefficient and used period key 1
instead of 2. Each failed its targeted control. The candidate changes
the affected MMFF energies and gradients and can change minimized
geometries. Maintainer review is pending.
