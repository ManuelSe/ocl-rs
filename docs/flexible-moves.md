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

## Geometry and controls

In the pin, `MCHelper.randomPerturbation` samples one of three branches.
An empty set of rotors would make branch three idle. Here the two
eligible chain bonds have indices 1 and 2 in insertion order. The
unrestricted helper uses a new random magnitude, sign and rotor index.
The pose then starts from its original coordinates, adjusts each torsion
and applies its rigid state about the original all-site centroid. The
radius used to scale the rotation proposal instead uses just the carbons.
With the scaled carbon centroid at (−6/5,0,0) before reflection,
r² = (1.54²/3) × (22/5 − (6/5)²) Å².

The [probe](../validation/ensembles/FlexibleMoveProbe.java) fills each
tetrahedron by excluding the occupied lattice directions. The
[comparator](../scripts/flexible_moves.py) lists all twelve hydrogen
directions independently. The middle carbon is the origin. For either
rotor exactly six off-axis sites on the ethyl side move. The remaining
eleven sites are fixed. A 120° turn on the unreflected chain is a
signed permutation, (x,y,z) → (y,−z,−x) on the left and
(x,y,z) → (−y,−z,x) on the right. These two exact controls exercise
the angular sign and choice of moving side without using OCL.

The original geometry limits what the contact check can establish.
The moving terminal carbon is 1.54√(8/3) Å from the middle carbon.
Its x coordinate cannot exceed zero on either circle. Its closest
possible approach to the receptor is therefore √(25 + 8 × 1.54²/3)
Å, beyond the 5.5 Å contact cutoff. The central carbon contributes
−0.2, the others zero, for every pure torsion proposal.

A [supplementary control](../validation/ensembles/FlexibleContactProbe.java)
was added after noticing this limitation. Turn the entire starting
geometry by π about z and use `setState` for separate −π/2 and +π/2
increments at each bond. The carbon contacts now respond to the torsion.
For each rotor the PLP score started at −1.8 and changed to −1.418771
and +0.755347 respectively. All six scores agreed with the carbon pair
sum within 10⁻⁹. This diagnostic adds no block or frequency endpoint.

## Reproduction

After setup and the pinned Java build run the following commands.

```sh
python3 scripts/flexible_moves.py
python3 scripts/test_flexible_moves.py
```

The first command writes both captures and a candidate summary to
`reports/local`. The second checks the [committed summary](../reports/flexible-moves.json),
inputs, angular controls, sample accounting and decision bounds without
requiring a new capture. In each raw row the seed and reflection sign
precede two complete eight-value states, 51 Cartesian values in site
order and the PLP contribution. Rigid positions use Å and rotation
vectors and torsions use radians.

The first capture uses one JVM. The second restarts after blocks
11,003 and 22,006, preserving the global sign sequence. JVMs are
run sequentially with two active processors each. The seed is assigned
only in the probe and restored on exit. Coordinates, torsion database,
helper defaults and receptor parameters in the library are unchanged.

## Results on the pin

Plan 4edb5cb preceded capture. The Java probe, build and JAR stayed
the same during capture. The analysis and supplementary contact
control were completed while the two streams were being collected.
The two complete captures matched byte for byte. The 32,768 first
moves on 8b796f0e yielded 11,019 translations,
10,924 rotations, 10,825 torsions and zero idle moves. Idle moves are
too rare at this radius to assess their small probability precisely.

| Rotor | [−π, −π/2) | [−π/2, 0) | [0, π/2) | [π/2, π) |
| --- | ---: | ---: | ---: | ---: |
| Left | 1,341 | 1,397 | 1,274 | 1,369 |
| Right | 1,362 | 1,339 | 1,375 | 1,368 |

The largest absolute deviation was 0.002981 for the torsion branch.
Adding R = 0.011005 gives 0.013986, inside the 0.023 margin. All 14
comparisons passed. The simultaneous power lower bound at the targets
is 0.99775. The largest error across 557,056 site positions was
3.18 × 10⁻¹⁵ Å. The maximum PLP discrepancy was 4.22 × 10⁻¹⁵ score
units. The 28 synthetic corruptions failed as expected. Moving 918
counts between two signed quarters preserved the branch and rotor
totals but failed the two affected comparisons.

Of the 1,782 boundary crossings, 882 exceeded +π and 900 fell below
−π. The latter 900 retained their unreduced angle. The pose geometry
still agreed modulo a full turn. No public principal-angle guarantee
was found on this path. Treat this asymmetry as an observation.
A comparator demanding componentwise angle equality would reject
physically equivalent representations. This first-move study does
not establish behaviour after a long walk, optimal poses, binding
accuracy or the correctness of gradients.
