# Fixed atoms and local minima

## Water with one clamped O–H bond

[ClampedWaterTest](../validation/java/src/test/java/ClampedWaterTest.java)
uses the [water model](mmff-inputs.md) with two fixed atoms. The frozen
arm has length 0.969 + h Å, with h equal to −0.05, 0 or 0.05 Å. Let
x be the extension of the free bond in Å and y the angular displacement
in radians from 103.978°. For c = −0.006981317 × 180/π, stationarity
requires

    7.880 x (1 − 3x + 14x²/3) + 0.210 y = 0
    0.658 y (1 + 1.5 c y) + 0.210 (h + x) = 0

The test solves these two equations independently. Starting from
zero it checks positive curvature and a positive determinant at each
Newton step and the residuals at the end. A rotation about the fixed
arm costs no energy. The initial plane is invariant and the starting
side selects the sign of the free arm's transverse coordinate.

Three variants, three axis choices, both H orders, three extensions
and four displaced starts give 216 minimizations. Require unchanged
fixed atoms, lengths within 0.00005 Å, angles within 0.00005 radians
and energies within 0.0000002 kcal/mol. The negative control leaves
the x gradient of a fixed atom unprojected. The oxygen moves by
0.048 Å in the first failure. The projection in ForceFieldMMFF94
overrides the one in AbstractForceField.

## Development measurements

Follow the [protocol](ccd-relax-design.md). The
[endpoint report](../reports/ccd-relax.json) includes all status
failures, order differences above threshold and downhill diagnostics.
A nonzero return code shared by every input in a mask is stored once
in allStatuses with its full count in counts.

Each build completed 10,782 minimizations. The pin, master
46b34fc3 and combined tree f4223cc2 each returned byte-identical
captures in separate runs with assertions enabled and disabled.
A second pass over the files reproduced the report. The five trees
without coordinates were retained as ineligible. No frozen atom
moved. Energy never increased. All RDKit endpoint errors were
below 6e−12 kcal/mol. The original molecule always agreed with
the specified success or failure path.

| Build | All fixed, status 2 | Order differences over 1e−7 kcal/mol | Downhill steps over 1e−6 kcal/mol |
| --- | ---: | ---: | ---: |
| Pin | 3,594 | 41 | 4 |
| Master | 3,594 | 39 | 0 |
| Combined | 0 | 39 | 0 |

All other returns were zero. The status differences reproduce
[force-007](mmff-initial-minimum.md). The two movable masks gave
the same order contrasts on the master and combined builds.
The largest free contrast there was 10.61 kcal/mol on BA9.
The separate trace below covers the pin only. The torsion and
gradient fixes on master can affect the optimization path.

## Three paths under closer inspection

The [trace](../reports/relax-paths.json) follows the largest order
differences under each movable mask and the largest remaining
downhill step on the pin. This selection was made after inspection.
An added term returns zero and copies the coordinates and unscaled
gradient without modifying either. Its first sample is the input.
The final explicit gradient evaluation supplies the last sample.
All three uninstrumented outcomes, including their coordinates,
were reproduced exactly with the observer enabled. RDKit energies
were nonincreasing along each of the six paths studied in detail.

- With B3P heavy atoms fixed, the first accepted coordinates differ
  by at most 1.12e−15 Å. By frame 36 a component differs by more
  than 0.01 Å. Restarting in RDKit leaves the two endpoints at
  163.879434 and 152.286324 kcal/mol. The smallest free curvatures
  are positive, about 3.54 and 6.94 kcal/mol/Å². This supports two
  local minima.
- Free SHU separates by only 2.78e−20 Å on the first step. The
  reversed run ends at frame 63. At that point the two paths are
  still within 0.01 Å per component. The shorter path ends near a
  saddle with least curvature about −3.39 kcal/mol/Å². From this
  pose the Java energy decreases by 0.000172 and 0.000166 kcal/mol
  after opposite steps of norm 0.01 Å along the same direction.
  Continuing both in RDKit brings both to −44.961974 kcal/mol.
- With heavy atoms fixed in component 148, the largest remaining
  free gradient component is 0.1084 kcal/mol/Å. Continuing either
  pose reduces its energy by 0.000137 kcal/mol. There is no evidence
  here of two different final basins.

The [diagnostic](../scripts/relax_paths.py) uses central differences
of RDKit Cartesian gradients in the free subspace at 1e−4, 1e−5 and
1e−6 Å. Evaluate energy at each position immediately before the
corresponding gradient to refresh cached distances. An early trial
without this refresh produced inconsistent derivatives. Reject
Hessian asymmetry above 0.001 kcal/mol/Å² before symmetrization.
Use the middle step for the two Java trials. The restart allows
2,000 iterations with forceTol 1e−6 and energyTol 1e−10.

These cases illustrate sensitivity to operation order and stopping
conditions. Satisfying the convergence test guarantees
neither positive curvature nor a common endpoint across permutations.
Preserve these contrasts for port validation. Changing the defaults,
adding noise or choosing the lowest observed energy would change the
reference calculation.

## Reproduction

Prepare the [bound development input](vdw-grid.md). Compile
[CcdTerms](../validation/differential/CcdTerms.java) against the pin.
For each build and assertion mode run the class on the prepared
structures with output file and mode `relax`. Compare the two files
for each build byte for byte. Use Python with RDKit 2025.09.3 and
NumPy 2.5.5. Keep raw files local.

    python scripts/test_ccd_relax.py
    python scripts/ccd_relax.py reference.jsonl pin.bin master.bin union.bin

The endpoint checker returns 1 on preserved failures after printing
the report. For the pin trace select rows 148, B3P and SHU in input
order from structures. Use a single BLAS thread. Run each sequence
twice with assertion modes changed and compare all outputs.

    grep -E '^(148|B3P|SHU) ' structures > three
    java -ea -cp "$CP" CcdTerms three baseline relax
    java -ea -cp "$CP" CcdTerms three observed trace
    python scripts/relax_paths.py reference.jsonl baseline observed points
    java -ea -cp "$CP" CcdTerms points steps relax
    python scripts/relax_paths.py reference.jsonl baseline observed points steps

The first Python trace command produces the trial coordinates.
The second compares every trial energy with Java, including both
atom orders and all three masks. The trial compares starting energies
before the next relaxation.
