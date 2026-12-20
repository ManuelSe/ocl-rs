# MMFF parameter lookup and water pair checks

[Five JUnit tests](../validation/java/src/test/java/MmffPanelTest.java)
extend the [charge audit](parameters.md) on pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Run
`python3 scripts/project.py test-java` after integration.

## Lookup checks

Compare the packaged implementation with a separate row reader over the
[source CSVs](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94).
Each key must be strictly greater than its predecessor in the declared
search order and resolve to the zero-based source row. Check exact
integer, character and parsed decimal values. This checks data access
and variant selection. It cannot establish the accuracy of the parameter
sources or the correctness of molecule-specific fallback selection.

- Check all 95 atom property and 95 van der Waals rows, including the
  gap between types 82 and 87. Compute fourth roots by taking two square
  roots and allow four binary64 ULPs for powering and multiplication.
- For codes 0 and 1, compare binary search with a dictionary over 493
  bond rows. Of 9,900 unordered keys on indices 1 through 99, 9,407
  are absent. The range includes indices without assigned atom types.
  Unequal key and column lengths must also return −1.
- Check 58 default bond, 18 covalent radius, 25 Herschbach–Laurie and
  2,342 angle rows. For 282 stretch-bend rows only the keys are checked.
- Check every torsion coefficient and all 117 out-of-plane values per
  variant. MMFF94 and MMFF94s each have 926 torsion rows. MMFF94s+
  has 930. Repeat the lookup of each quartet with missing torsion code 3.

## Two isolated water molecules

Start from `O.O`, expand hydrogen atoms, initialize CIP helpers and
group hydrogens by bonded oxygen. Check both orientations of all nine
intermolecular pairs. Only one pair term is evaluated at a time.
The coordinates of spectator atoms are irrelevant to this calculation.

For water oxygen (type 70, acceptor) and hydrogen (31, donor), take
(α, N, A, G) from the pinned van der Waals table as
(0.870, 3.150, 3.890, 1.282) and (0.150, 0.800, 4.200, 1.209).
In the equal-type pairs the asymmetry term vanishes. In the mixed pair
the donor suppresses that term. Thus R is the arithmetic mean of the
two A√√α values for all three cases. Evaluate
181.16 G₁ G₂ α₁ α₂ / [R⁶ (√(α₁/N₁) + √(α₂/N₂))] for the depth.
Only after this calculation, multiply R by 0.8 and depth by 0.5 for
the mixed pair. Independent 50-digit decimal arithmetic gives the
following rounded constants.

| Pair | Directed cases | R* (Å) | ε (kcal/mol) |
|---|---:|---:|---:|
| O–O | 2 | 3.7568980897709384 | 0.07625459795691678 |
| O–H | 8 | 2.548278637753019 | 0.018297863420582958 |
| H–H | 8 | 2.613798504611609 | 0.021574173607307295 |

At separation R* along positive x, the two buffered 14–7 factors
are 1 and −1. Their derivatives with respect to r/R* are −7/1.07
and −7/1.12. The product therefore gives energy −ε and radial slope
7ε(1/1.07 − 1/1.12)/R*. Check all 18 gradient entries including
opposite x components and spectator zeros. Suppressing hydrogen terms
leaves just O–O. Absolute tolerances of 1e−13 Å, 1e−14 kcal/mol and
1e−14 kcal/(mol Å) cover binary64 rounding in the short products,
powers and derivative cancellation at these scales.

Both isolated JVM runs passed all five tests. Two local source changes
were tried separately. Omitting the mixed-pair depth reduction doubled
the observed O–H depth and failed only the water test. Substituting the
MMFF94s torsion data for MMFF94s+ failed only the variant test.
These are development checks of the model equations and implementation,
without experimental validation of water binding or solvent behavior.
