# Minimizer callbacks and coordinate state

Run `python3 scripts/project.py test-java` after setup.
[ForceFieldEventsTest](../validation/java/src/test/java/ForceFieldEventsTest.java)
uses a synthetic one-atom field with E = x²/4 and derivative x/2.
The test isolates [AbstractForceField](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/AbstractForceField.java)
from MMFF parameters and real-time scheduling. The atom supplies a
coordinate container with no implicit H. No interaction model for helium
is implied.

At x = 4 the initial unit inverse Hessian gives a step of −2. The
one-dimensional secant slope is 1/2, so the next inverse Hessian is
2 and the step is −2 again. All these values are exact in binary64.
The protected listener interval is set to the minimum and maximum
long values on separate instances to make the intermediate notification
unconditional or suppress it. No wall-clock duration is asserted.

| Run | Internal x at callbacks | Molecule x at callbacks | Status |
|---|---|---|---|
| Intermediate events enabled | 2, 0 | 4, 0 | 0 |
| Final event only | 0 | 0 | 0 |
| Interrupt at first event | 2, 2 | 4, 4 | 1 |

The interruption test reads back the internal coordinates and checks
that a later change to the caller's array leaves the field unchanged.
A separate three-atom fixture gives population variance 8/3 along x
for positions 4, 6, 8 and zero in the constant directions. A singleton
gives zero. This records the pin's normalization convention.

Separate local challenges disabled the intermediate notification,
copied coordinates on failed minimization, ignored interruption and
divided the sum of squared deviations by n−1. Each failed the relevant
test. These four challenges are outside the automated mutation count.
