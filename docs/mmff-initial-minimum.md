# MMFF convergence at the starting coordinates

[InitialMinimumTest](../validation/java/src/test/java/InitialMinimumTest.java)
exercises the initial direction of
[AbstractForceField](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/AbstractForceField.java)
through the public MMFF94 minimizer. Run `python3 scripts/project.py test-java`
from a configured checkout. The test retains the Java observations for
force-007 separately from the corrected status expected in the draft.

## Independent minimum

A neutral homonuclear halogen pair has one bond and no angle, torsion or
eligible nonbonded pair. For types 11 through 14 the same-type single bonds
lack explicit length rows in the [MMFF tables](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94).
The electronegativity difference vanishes. Doubling the F, Cl, Br and I
radii from covrad.csv gives 1.48, 2.02, 2.30 and 2.66 Å. With displacement
t in Å from that length, the MMFF stretch energy in kcal/mol is

`143.9325 kb t² (1 − 2t + 7t²/3) / 2`.

The force constant is positive. The parenthesis has negative discriminant
and positive leading coefficient. The unique minimum in distance is
therefore t = 0. Each Cartesian derivative there is zero. This argument
concerns the model, independent of experimental distances.

The 72 exact starts cover four elements, three MMFF variants, three axes
and both signs. A ±0.01 Å displacement raises the energy in each case.
Constant offsets of −9.25 and 3.75 kcal/mol leave the chlorine minimum
unchanged. Fixing both atoms leaves a single feasible point even at
2.08 Å. Check the status, listener notification, energy and unchanged
coordinates for the default call, then a one-step budget in
`run_minimiser`. Coordinates are assigned after CIP preparation to keep
even collapsed controls from being redrawn.

## Observed discrepancy and controls

The pin 8b796f0e, release 2026.12.2 and snapshot 4a80692d return 2 for the
initial minima. Status 0 denotes success. The first direction is minus
the gradient after fixed-atom projection. Its zero slope is rejected
before the usual convergence checks. After a step, either a small
coordinate change or a sufficiently small projected gradient gives
success. A zero gradient at these minima already satisfies the latter
criterion for any positive gradient tolerance.

The isolated candidate checks for exact zero projected derivatives on
finite, nonempty starts with valid scaling, positive budget and tolerance,
and no interruption. No energy offset is privileged. The line search
still requires descent. First-order convergence cannot exclude smooth
saddles or diagnose incorrect derivatives in arbitrary custom terms.

A naive zero check would misclassify a collapsed bond or collinear water.
At 0 and 1e−200 Å the squared length rounds to zero and the bond derivative
is skipped. For O at the origin and fixed H at ±(0.969, 0, 0) or
±(0.68, 0.68, 0) Å, a transverse component of 1e−5 Å on O lowers the
energy even with a zero projected derivative. The second orientation
exposes rounding of the normalized dot product. The candidate excludes
zero squared separation and nonlinear bend or stretch-bend angles within
eight ulps of unit absolute cosine. Such starts retain their previous
behavior. Controls also cover zero budget, zero tolerance, interruption
and six displaced chlorine starts with one atom fixed. In those ordinary
runs the free atom must finish within 1e−6 Å of equilibrium with energy
below 1e−10 kcal/mol.

Two assertion-enabled direct JUnit runs passed on the pin. The same
two methods passed on the release and snapshot. Changing only the
expected status from 2 to 0 failed the minimum test on each original
build and passed both methods on each isolated patch. This candidate
evidence does not revise the reference pin.
