# Explicit hydrogen assembly

[HydrogenAssemblyTest](../validation/java/src/test/java/HydrogenAssemblyTest.java)
covers the constructor, preview and both insertion methods in
[HydrogenAssembler](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/conf/HydrogenAssembler.java).
Run `python3 scripts/project.py test-java` after inventory integration.
The eight tests use synthetic graphs with correct bond orders. The parser
seed is 55. Preview and atom-specific insertion require at least ring
helpers. Refresh helpers after mutation before reading neighbours.

## Expectations

- Check hydrogen demand per site on 21 connected structures by valence.
  Include saturated, double and triple bonds, aromatic and aliphatic rings,
  a carboxylic acid, amide, amines, D/T, carbon-13 and a charged nitrogen.
  Count each new singly bonded H at its original parent. Preserve charge,
  isotope labels and original coordinates. The second insertion adds zero.
- Check methane, ammonium, silane and borohydride against four distinct
  tetrahedral positions. Compare with planar borane, bent water and H₂S,
  ammonia, one-hydrogen cases and atoms requiring no hydrogen. Check both
  the preview and the inserted coordinates, the return value and the
  bond count. The mixed water and ethane case checks the bulk sum.
- For ethane, ethene and ethyne, compare the H–C–C angle with the Java
  geometry settings of 109.5°, 120° and 180°. At a terminal methyl group
  with a three-atom reference, Java uses 109° and three azimuths separated
  by 120°. This implies an H–C–H cosine of
  `cos²(109°) − sin²(109°)/2`. Check equivalent lengths without fitting
  any bond lengths to observations. The isolated-site 0.1° allowance
  covers the rounded model angles and the 0.6667π rotation increment.
  These checks characterize model geometry, without inferring measured
  bond lengths or equilibrium structures.
- A coordinate preview leaves the molecule unchanged. Mutating its
  returned list and coordinates must leave the next preview intact. The
  negative-index check retains the Java exception and checks the next
  valid call separately.

## Upstream discrepancies pending review

The tracked `PIN` branch captures the Java observations. The other branch
in a separate copy tests the proposed expectations.

| ID | Test | Observed | Proposed |
| --- | --- | --- | --- |
| hassembly-001 | isolatedCounts | Five positions and five bonds for methane, reported count zero. Borohydride also uses the planar borane angle for the ring of H positions. | Count the axial H once, place three more at tetrahedral angles and report all additions. Also report the actual count for two or three H. |
| hassembly-002 | linearAxis | A diagonal straight C–C≡N sequence gives methyl C–H lengths of about 0.841, 0.979 and 1.100 Å. | Choose a perpendicular direction when the reference cross product is degenerate. Preserve equal C–H lengths. |
| hassembly-003 | previewFailure | After an invalid preview on ethane, bulk addition reports twelve hydrogens and inserts none. | Clear preview state even on exception, so the next valid call inserts six and reports six. |

The pin prints null-vector warnings for collinear references. With a
zero cross product its unit-vector fallback is the x axis, which may
have a component along the bond. A supplemental sweep used 1,000
Gaussian directions from Java Random with seed 55. The C–C and C≡N
lengths were 1.46 and 1.16 Å, respectively. Maximum within-methyl
length spread fell from 0.442 Å to below 10⁻¹⁵ Å. The proposed fallback
uses a relative squared cross-product threshold of 10⁻¹⁶. The rotation
about a linear axis is arbitrary. No absolute dihedral is asserted.
The coordinate checksum was unchanged for 1,000 controls with a
0.1 Å transverse-coordinate perturbation. Nearly linear references
outside the fallback region retain ordinary numerical roundoff.

## Verification

On pin `8b796f0e`, release 2026.12.2 and snapshot `4a80692d`, run both
expectation branches against the original, each isolated change and
the combined changes. The original expectations differed in zero,
one and three tests respectively. The proposed expectations differed
in three, two and zero tests. Reverse patch order produced identical
sources. All three example programs were compiled and run against
unchanged, individual and combined builds on each version.

Focused JaCoCo on the pin covered all 12 methods, 232 of 255 lines
and 158 of 202 branches. Coordination complexes, exhaustive torsion
selection and downstream docking quality remain outside this check.
Branch-local integration passed `python3 scripts/project.py verify`
with 576 tests and 119 previously registered differences before these
three findings were added to the central review process. Rust is blocked.
