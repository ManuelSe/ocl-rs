# Flexible search initialization and evaluator copies

`FlexibleSearchAuditTest` covers two separate operations on pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Both discrepancies remain
pending independent review. The assertions in the project reproduce the
unmodified Java behaviour. Corrected expectations are in a separate local
review overlay.

## alignmentshape-005 · First Monte Carlo decision

`FlexibleShapeAlignment.align` optimizes the initial pose and passes
`opt.optimize(eval)[0]` to the first acceptance decision. Both return
paths in `OptimizerLBFGS.optimize` return the state vector. In
`EvaluableFlexibleOverlap` its first three entries specify translations
in Å, followed by three rotation parameters and the torsion angles.

`metropolisControl` verifies the state contract by adding 0.5 to the
first entry. Every atom moves 0.5 Å along x with y and z unchanged. At
seed 12345 the acceptance helper accepts an improvement and a tie, rejects
a drop from 1 to 0.95, and accepts 0.95 when compared with −0.01.

### Two replays of the same search

`initialScoreDiscrepancy` starts from two copies of a synthetic all-anti
1-propanol or 1-pentanol structure. The explicit-H geometry follows the
[fixed alcohol construction](shape-alignment-audit.md). The public
alignment runs with shape weight 1, pharmacophore weight 0 and Tanimoto
normalization. Both molecules contain hydroxyl groups, so pharmacophore
overlaps are defined. The observation is the fit's final coordinates.
This isolates the search from the final reported similarity.

The replays use the original restrained relaxation, MMFF94s+ with dielectric
4, local optimization, torsion proposals, 50 moves and Java random seed
12345. The target is the initial acceptance value. The local optimizer
and proposal generator are shared dependencies. No scores or expected
coordinates are read back from the full alignment.

For each locally optimized candidate, the test integrates the heavy-atom
Gaussian products directly using the closed form in the linked audit,
the 3.2 Å cutoff and `Math.exp`. The shape score is the cross integral
divided by the sum of both self integrals less the cross integral, capped
at 1. Improvements are accepted without drawing a random number. For all
other proposals the comparison is U < exp((new−old)/0.0043) with U drawn
from the same stream as the torsion proposals. Consequently even one
incorrect decision can change later proposals.

The first replay initializes old from the optimized x translation as a
negative control. The independent expectation initializes old from the
integrated shape score. Every subsequent accepted pose updates old from
its score in both replays.

| Pair | Initial x (Å) | Initial score | First proposal | Largest final coordinate difference (Å) |
|---|---:|---:|---:|---:|
| 1-propanol | −0.004512 | 0.999870 | 0.952616 | 1.785459 |
| 1-pentanol | −0.000619 | 0.999790 | 0.917592 | 1.161032 |

The first proposal is accepted against the translation and rejected
against the similarity in both cases. On the pin, all returned coordinates
match the translation replay within 1e−9 Å. With the initial score taken
from the same similarity function used for trial poses, both match the
score replay within 1e−9 Å. This tolerance checks identical execution
paths on the same runtime. The two replays must disagree by more than
0.5 Å in at least one coordinate. These fixtures show the impact of the
initialization error. They cannot establish a general improvement in
the last accepted score or an equilibrium distribution.

## alignmentshape-006 · Nonfunctional evaluator copies

`independentStateControl` constructs two evaluators for identical
1-butanol inputs with pharmacophore weight 0.25. A shift, rotation and
torsion change exercise a nontrivial state. Both objectives and gradients
agree, then moving one evaluator changes its objective while preserving
the other. Restoring the state reproduces the values.

`evaluatorCopyDiscrepancy` uses the same geometry and sets a synthetic
baseline of −30 kcal/mol to exercise the strain term and make loss of the
baseline observable. This setting is local to the copy test. The source
returns a finite objective and gradient before and after both copy attempts.
The copy constructor and `clone()` throw `NullPointerException` when MMFF
reads the missing options. The constructor also omits the reference,
torsion helper, settings and energy baseline, and aliases mutable fit data.
The ordinary alignment path creates a fresh evaluator. No internal call
to the broken copy path was found.

The local fix copies the fit, volumes, settings, hydrogen mask and options,
retains the fixed reference and precomputed torsion topology, then restores
the optimized state after initialization. A PheSA alignment copy constructor
preserves its private weight and the molecular volume type. The corrected
checks require matching internal and Cartesian states, objective and gradient
for both copies. Moving a copy must leave the source unchanged. This does
not cover mutation of the shared reference graph or external replacement
of topology data.

## Evidence

The full local Maven suite ran twice with 154 tests, no skips or failures.
The four new cases also passed on unmodified snapshots `2d39ecf3` and
`24c640de`. Both corrected regressions failed on unmodified `24c640de`
and passed with their respective isolated changes and controls. Applying
both patches together also passed. All twelve corrected checks passed with
the four earlier PheSA patches included. The local checks do not change
the pin, accepted data or gate status.
