# MMFF nonbonded pair selection and state changes

[NonbondedCutoffTest](../validation/java/src/test/java/NonbondedCutoffTest.java)
extends the single [electrostatic pair](../validation/java/src/test/java/ElectrostaticTest.java)
and [parameter checks](../validation/java/src/test/java/NonbondedParameterAuditTest.java).
Run `python3 scripts/project.py test-java` from a configured checkout.

Four disconnected ions occupy a translated rectangle in the yz plane.
All 16 assignments of sodium and chloride are synthetic inputs for
pair bookkeeping. They need not represent a neutral solution.
Each rectangle has two edges each of lengths 3 and 4 and two diagonals of
length 5 Å, or those lengths multiplied by 20. Exact integer distances
separate the cutoff comparison from coordinate roundoff.

## Java compatibility observations

[ForceFieldMMFF94](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/ForceFieldMMFF94.java)
selects both kinds of pairs using a strict upper bound at construction.
For each ion assignment and scale, two insertion orders and nine cutoffs
give 576 geometries and thresholds. Each distance is tested at equality
and at its immediate floating-point neighbors. Both finders must return
the exact unordered pairs once each.

The field test covers 896 constructions across the two scales, four
term combinations and seven cutoff settings including omission of the
100 Å default. Evaluating alternate coordinates must leave the original
state intact. Switching scales with `setState` updates distances but
retains the original pair list, even across a cutoff. A freshly
constructed field at the same scale can therefore give another energy.
These are observed interface semantics, without a claim that a static
list is an optimal physical approximation.

## Energy and dilation oracle

The [raw parameters](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/vanderwaals.csv)
for types 93 and 90 supply (α, N, A, G) of (0.4, 3.5, 4, 1.3) and
(4.5, 5.1, 3.32, 1.345). Neither ion donates a hydrogen bond.
Compute the three unordered pair constants in 42-digit decimal
arithmetic before converting to binary64.

- Let s = A α^(1/4) for each atom and h = (s₁ − s₂)/(s₁ + s₂).
- R = (s₁ + s₂)(1 + 0.2(1 − exp(−12h²)))/2.
- ε = 181.16 G₁G₂α₁α₂ / ((√(α₁/N₁) + √(α₂/N₂)) R⁶).

At distance r in Å, sum the buffered 14–7 energy
`ε (1.07/(t+0.07))^7 (1.12/(t^7+0.12) − 2)` for t = r/R
and the charge energy `332.0716 q₁q₂/(r+0.05)` in kcal/mol, subject
to the enabled terms. For the larger rectangle compare the analytic
sum of r dE/dr to the dot product of positions and the scaled Cartesian
gradient. This regime keeps the scaling factor at 0.1. For both checks
allow 1e−13 times the sum of absolute contributions after scaling,
so cancellation cannot make the comparison ill-conditioned and an
empty list requires exact zero.

Two direct assertion-enabled runs passed on 8b796f0e, with replays
on 2026.12.2 and 4a80692d. Independently changing each strict cutoff
to an inclusive comparison in a disposable class made both methods
fail for each mutation.
