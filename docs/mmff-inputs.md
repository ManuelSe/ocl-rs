# MMFF input order, bond stretching and parameter access

Run `python3 scripts/project.py test-java` in a configured checkout.
The four focused Java classes use the pinned
[force field implementation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff)
and [parameter files](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94).
The table values below are model inputs. The independent checks use
geometry, explicit graph paths, a separate text reader and analytical
or numerical derivatives.

## Input order and force-009

[MmffInputOrderTest](../validation/java/src/test/java/MmffInputOrderTest.java)
calls the [ForceField interface](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/ForceField.java)
through `ForceFieldMMFF94`. In the fresh water input, oxygen is at the
origin and two hydrogens are one Å away along orthogonal axes. The
expected angle is 90°. Water uses atom types 31 and 70. Its active terms
are two stretches, one bend and stretch-bend coupling.

For displacement x in Å, define
`S(k,x) = 143.9325 k (x²/2 − x³ + 7x⁴/6)`.
Let d be the angle in degrees minus 103.978 and u the same difference in
radians. With the two O–H lengths r and s, the expected energy in
kcal/mol is the sum of the following terms.

- `S(7.880, r−0.969) + S(7.880, s−0.969)` from `bond.csv`
- `143.9325 × 0.658 × u² × (1 − 0.006981317 d) / 2` from `angle.csv`
- `143.9325 × 0.210 × u × (r + s − 1.938)` from `stbn.csv`

| Input | Geometry used on pin | Energy on pin | Candidate |
| --- | --- | ---: | ---: |
| Oxygen first or neighbors prepared | 1, 1 Å and 90° | 3.6610476833184653 | 3.6610476833184653 |
| Fresh hydrogen first | 1, √2 Å and 45° | 120.83546490493865 | 3.6610476833184653 |
| Fresh carbon with implicit H | Missing explicit H | 0 | IllegalArgumentException |

[AbstractForceField](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/AbstractForceField.java)
reads `getAtoms()` and copies positions before the input has necessarily
been sorted. For a fresh molecule the cached heavy-atom count is zero.
The MMFF interaction terms are then built on the helper-sorted graph.
The proposed change prepares neighbor helpers before validation and
position capture. It saves the original permutation for fixed indices
and `getCurrentPositions()`. Explicit arrays passed to
`getTotalEnergy(double[])`, `getState` and `setState` still use internal
order. Preparing the original molecule may change its atom order.
Queries whose normalization deletes atoms are outside the physical
input contract tested here.

Both bond orientations and all oxygen positions are checked in MMFF94,
MMFF94s and MMFF94s+. Minimization reloads the sorted molecule on both
builds. The original oxygen index stays fixed and each O–H length
converges to 0.969 Å within 10⁻⁶ Å with energy below 10⁻⁸ kcal/mol.
Prepared water covers neighbors, rings and CIP helpers as well as
interruption, final notification and hydrogen-filtered detail output.

A second check permutes all six atoms of methanol. With only stretches
enabled, use `S(5.047,0.012) + 3 S(4.766,0.007) + S(7.794,0.008)`.
Only 2! × 4! = 48 of 720 orders put both heavy atoms first. Those 48
match the expected energy within 10⁻¹² kcal/mol and return positions in
the original order on the pin. All 720 do so with the proposed change.

## Independent stretch and gradient checks

[MmffBondStretchTest](../validation/java/src/test/java/MmffBondStretchTest.java)
checks the five methanol edges against the C–O, C–H and O–H rows
of `bond.csv`. The radial derivative is
`143.9325 k (x − 3x² + 14x³/3)`. Its Cartesian contributions must be
equal and opposite along the unit bond direction. The 675 cases cover
three parameter variants, term enumeration, index and reversed endpoint
construction, contractions and extensions of 0.12 Å, zero strain, and
five axes or oblique directions with a common translation.

Energy tolerance is 10⁻¹² kcal/mol. Analytical gradient tolerance is
2 × 10⁻¹² kcal/mol/Å including a nonzero accumulator. A centered
difference at ±10⁻⁵ Å checks all six endpoint components to
3 × 10⁻⁷ kcal/mol/Å, allowing the cubic truncation term at the
largest tested force constant. The aggregate check also covers
position-array isolation, detail columns, filter semantics and
scaled gradient accumulation. `addGradient` recomputes the gradient.
The fixed-site projection is tested separately through minimization.

## Ring classification and resource checks

[MmffRingTypeTest](../validation/java/src/test/java/MmffRingTypeTest.java)
specifies ten graphs as literal cycles in SMILES atom order, including
a chain, saturated rings, benzene, furan, naphthalene, a spiro compound
and norbornane. Atom types, degree, membership counts and aromaticity
are checked with implicit and expanded H. Ordered pairs, triples and
quadruples of distinct heavy atoms include disconnected paths as
negative controls. The angle oracle distinguishes three- and four-member
rings. Torsion ring detection considers only sizes four and five.
Saturated four- and five-member cases here require types 40 and 50,
while furan has no type-1 carbon and keeps type zero.

[MmffCsvTest](../validation/java/src/test/java/MmffCsvTest.java)
loads 17 packaged tables and independently reads their source files.
The 7,150 rows and 46,405 typed cells are checked exactly. Decimal
text passes through `BigDecimal`, with the quoted character fields
checked separately. Integer-only loading, numeric projections through
the search interfaces, repeated loads and first-registration behavior
are covered. The missing-resource null dereference and mixed-table
integer cast failure record Java behavior for unsupported inputs.

## Verification

The nine new methods and seven controls from `ForceFieldEventsTest`,
`InitialMinimumTest` and `NonbondedCutoffTest` passed twice on pin
`8b796f0e`, on 2026.12.2 and on `4a80692d`. Local checks used
`javac -proc:none` and `java -ea -jar <junit-console> execute` from
the Java module with seven selectors. Only `freshMolecules` failed
when the corrected expectation was tested on each parent. All 16
passed with the isolated candidate. The Java 8 draft example was
run separately on all three parent and patched builds.

A scratch build reversed the radial derivative, replaced the CSV
character field by X and suppressed torsion type 40. The two stretch
checks, full table comparison and oriented path test rejected the
changes. These are additional local challenges.

The permutation evidence concerns complete molecular graphs. Query fragments
that lose explicit atoms during helper construction are outside this check.
