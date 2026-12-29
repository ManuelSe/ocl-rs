# First docking move of explicit pentane

## Development plan recorded before capture

Extend the [ethane screen](docking-moves.md) through the unrestricted
`LigandPose.randomPerturbation()` branch. Use the same methane receptor,
grid and ChemPLP setup, 1.54 Å C–C bonds and 1.09 Å C–H bonds. Place
the five carbons at (0,0,0), (1,1,1), (2,2,0), (1,3,−1), (0,4,0)
in units of 1.54/√3 Å. Subtract the central site and add the twelve
missing tetrahedral neighbours at the C–H distance. Reflect z for odd
blocks. The two signed torsions are both −π/3 for even blocks and
+π/3 for odd blocks. Use no MCS constraint, minimization or rejection.
This tests a proposal before energetic selection.

Use 32,768 separate seed blocks, numbered from zero. Use the first
six bytes of SHA-256 of ASCII `ocl-flexible-moves-v1/i` in big-endian
order for decimal index i. Reject zero, duplicates and any reuse of
the ethane or three earlier conformer schedules. Set LigandPose.SEED
in a disposable JVM before constructing each new pose. Restore the
prior value on exit. Repeat the entire stream under a different JVM
chunking and require byte equality. Count each seed once.

### Fourteen simultaneous frequency checks

Use all blocks as denominator for each of the following proportions.

* Translation and torsion each have probability 1/3. Let r be the
  root mean square radius of the five carbons about their centroid.
  The rotation dead zone accounts for an idle probability
  (0.0001 r / 2)³ / 3. Rotation has the remaining probability.
* Each rotor and signed quarter of the **increment** on [−π,π) has
  joint probability 1/24. The flexible branch draws a uniform magnitude
  up to π radians, a fair sign and a uniform choice of bond.
* Starting at ±π/3, crossing the adjacent ±π boundary requires the
  outward sign and magnitude above 2π/3. Across the equally sized
  mirror strata each direction has probability 1/36 including the
  1/3 branch probability. Compare angles modulo 2π. Record raw states
  below −π separately because only the upper side is wrapped in Java.

Treat distinct seed blocks as independent for this development screen.
Dependence between checks is allowed. Use a two-sided Hoeffding bound
with simultaneous error 0.01. For each absolute deviation require
the deviation plus R = √(log(28/0.01)/(2 × 32768)) strictly below
0.023. This absolute screen can detect a missing quarter or crossing
cell. At the target probabilities the simultaneous power lower bound
1 − 28 exp(−2 × 32768 × (0.023 − R)²) exceeds 0.99. This is a coarse
screen for large defects. No claim of molecular sampling equilibrium
or general stochastic equivalence follows from it.

### Physical checks

Reject nonfinite values, mixed branches and motion outside the
translation and rotation balls. For a torsional move rotate just the
shorter ethyl end about its central C–C axis. Use a right-handed
rotation about the axis pointing from the outer pivot toward the
middle carbon. The larger side and axis must remain fixed. For rigid
moves rotate about the original all-site centroid and then translate.
Require every position within 10⁻⁹ Å of independent Rodrigues geometry
and the PLP contribution within 10⁻⁹ score units of the five carbon
contacts with the receptor carbon. These are the ethane tolerances.
Check sign reversal, moving the wrong end, a displaced hydrogen,
changed scores and a redistributed angular histogram as negative
controls. No output may be dropped to pass these checks.
