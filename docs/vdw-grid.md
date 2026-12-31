# MMFF94 pair parameters, energies and gradients

## What was checked

Three scales separate a table lookup error from a problem in graph
enumeration, coordinates or accumulated forces.

* [Isolated pairs](vdw-design.md) exercise every ordered combination of
  the 95 MMFF94 van der Waals rows at seven distances. All 63,175
  energies and 379,050 derivative components passed. The maximum scaled
  errors against decimal arithmetic were 4.83e−15 and 6.60e−15
  respectively. [The report](../reports/vdw-grid.json) includes the
  worst indices. Artificially assigned types say nothing about chemical
  accessibility.
* [VdwMixingTest](../validation/java/src/test/java/VdwMixingTest.java)
  checks real methane and water typing in both fragment orders. There
  are 30 directed cross-fragment contacts per order at 0.75, 1.25 and
  2 times the pair radius. These 180 evaluations include both donor
  branches and the suppression of hydrogen terms. Disabling the
  unlike-site radius correction broke both orders.
* [Explicit CCD trees](ccd-vdw-design.md) exercise real connectivity,
  partial charges and Cartesian coordinates. All 58,704 atom types on
  1,802 records agreed with RDKit. Coordinates were incomplete for
  6DN, CN, LYC, MAE and TTH. They contribute types and bonded
  parameters only. No hydrogens or coordinates were generated.

## CCD counts per presentation

| Term | Contributing pairs | Detail |
| --- | ---: | --- |
| van der Waals, 100 Å | 1,299,949 | 223 type combinations across the study |
| van der Waals, 4 Å | 234,965 | strict cutoff |
| bond stretch | 56,902 | includes bonds without coordinates for parameter checks |
| electrostatic, 100 Å | 185,105 | 26,319 three bonds apart |
| electrostatic, 4 Å | 40,110 | 26,275 three bonds apart |

The [nonbonded comparison](../reports/ccd-vdw.json) covers 7,188
fields across both input orders and cutoffs, including 702,108
Cartesian components. The largest scaled error over total energy,
heavy-only energy and gradient was below 9.23e−15.

The [companion comparison](bond-charge-design.md) covers 68 distinct
type pairs with bond class. Equilibrium lengths agreed exactly. The
largest force constant difference was 4.45e−16 or less. The
[results](../reports/ccd-bond-charge.json) include 10,782 fields
and 1,053,162 Cartesian components. The largest scaled errors for
stretch and electrostatic derivatives were below 3.28e−13 and
1.16e−15. Totals use independent sums of signed terms. These are
isolated force field contributions at fixed coordinates in a selected
development set. Neither optimization nor transferability is assessed.

## Bending and coupling

The [angle design](ccd-angles-design.md) adds a geometric derivative
using the plane normal. The 100,958 bends include 84 linear centers.
Among the 100,874 couplings, 73,804 have unequal coefficients. Each
coefficient remained attached to the correct arm across both input
orders. All reference angles and coupling coefficients agreed exactly.

An initial diagnostic used tuple equality for the two RDKit
orientations. It stopped on 0NM at 0.5922950634822598 versus
0.5922950634822597. All 22 differences are retained in the count
and maximum in the [angle results](../reports/ccd-angles.json).
Their maximum magnitude of 4.45e−16 or less satisfies the predefined
numerical parameter bound. Class equality remains exact.
Across 702,108 Cartesian components, maximum scaled errors were below
8.99e−14 on bends and 4.75e−14 on couplings. Separate controls
check both derivatives against Cartesian energy differences at
two steps, including an asymmetric signed coupling.

## Reproduction

Use the [bound input](ccd-mmff.md), JDK 21 and Python 3.12 and the comparison
environment with RDKit 2025.09.3. Set JAR to the built jar and CCD
to reference.jsonl. Use an empty temporary directory for OUT.

```sh
javac -proc:none -cp "$JAR" -d "$OUT" validation/differential/{VdwGrid,CcdTerms}.java
python scripts/ccd_vdw_input.py "$CCD" > "$OUT/structures"
python scripts/test_vdw_grid.py
python scripts/test_ccd_vdw.py
python scripts/test_ccd_bond_charge.py
python scripts/test_ccd_angles.py
for mode in ea da
do
  java -"$mode" -cp "$OUT:$JAR" VdwGrid > "$OUT/grid-$mode"
  for probe in vdw pair angle
  do
    java -"$mode" -cp "$OUT:$JAR" CcdTerms "$OUT/structures" "$OUT/$probe-$mode" "$probe"
  done
done
for name in grid vdw pair angle
do
  cmp "$OUT/$name-ea" "$OUT/$name-da"
done
python scripts/vdw_grid.py "$OUT/grid-ea" > "$OUT/grid.json"
python scripts/ccd_vdw.py "$CCD" "$OUT/vdw-ea" > "$OUT/vdw.json"
python scripts/ccd_bond_charge.py "$CCD" "$OUT/pair-ea" > "$OUT/bond.json"
python scripts/ccd_angles.py "$CCD" "$OUT/angle-ea" > "$OUT/angle.json"
cmp "$OUT/angle.json" reports/ccd-angles.json
cmp "$OUT/grid.json" reports/vdw-grid.json
cmp "$OUT/vdw.json" reports/ccd-vdw.json
cmp "$OUT/bond.json" reports/ccd-bond-charge.json
```

All four studies produced byte-identical captures in fresh JVMs
with assertions on and off on pin 8b796f0e, upstream 46b34fc3 and
combined tree bf73bb12. Repeated analyses agreed. An initial text
reader stopped on a missing coordinate. It now preserves the graph
and marks those records explicitly. The checkers reject damaged
observations, including wrong endpoints, numerical corruption and
truncated records. The small grid controls run in ordinary verification.
The RDKit studies require the separate comparison environment.
