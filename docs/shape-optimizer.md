# PheSA optimisation counts and exit-vector matching

[ShapeOptimizerTest](../validation/java/src/test/java/ShapeOptimizerTest.java)
contains seven tests. Run `python3 scripts/project.py test-java` after
setup. The source of
[PheSAAlignmentOptimizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/alignment3d/PheSAAlignmentOptimizer.java)
is byte-identical on pin 8b796f0e, release 2026.12.2 and snapshot
4a80692d. Both proposals are under local review. No defaults or
reference resources were edited.

## Controls and inputs

* Round-trip the six serialized fields of `PheSASetting`, covering both
  flags independently, all three similarity modes, a non-default weight
  and different optimisation counts. Reject a missing mode and malformed
  integer. The handler keeps its supplied settings object.
* Two formaldehyde volumes differ by a translation of (3,−2,1) Å.
  Check reconstructed molecules and both `getConformerAsConformer`
  overloads atom by atom, including explicit hydrogen positions. Changing
  one returned conformer must preserve the other.
* A reusable optimiser is given a synthetic five-centre alcohol with
  the oxygen at the mean of the carbon positions. The arithmetic and
  volume-weighted centres coincide. Compare four successive fits after
  quarter-turns and translations against the same untouched reference.
  Pair distances must be preserved within 1e−12 Å. The 3.14 radian
  principal-axis half-turn seed misses π by about 0.00159 radians.
  At a maximum radius of 2 Å the corresponding chord is
  4 sin((π − 3.14)/2) Å. Require every centre to finish inside that
  distance and the score to reach at least 0.99999. This is a regression
  on reachable poses, with no claim of general optimisation accuracy.

## phesaopt-001 · An exit vector on the fit shape alone

The mismatch rule was introduced in bbadf660 with the explicit comment
that differing exit-vector counts mean no match. Both sides of the
guard inspect the reference. A zero reference count can therefore
bypass the comparison with the fit. Comparing the two existing counts
directly restores this rule while leaving both output poses populated.

Automatic point extraction for dummy atoms is commented out in
`PharmacophoreCalculator` since 5746a0a0. These fixtures explicitly add
`ExitVectorPoint` through `addPharmacophorePoint`. The decoder is another
active route. No assumption is made that a dummy atom by itself supplies
a point. A carbonyl case includes the two automatically generated
acceptor points, actual numeric labels on two attached dummy atoms and
both direct and full-encoding round trips. The two endpoint coordinates
each span 1.5 Å over xyz. One 13-bit bin per component plus endpoint
padding gives a Euclidean error below 0.00032 Å. Compare the returned
distance against the actual stored separation at 1e−12 Å to distinguish
encoding error from a non-rigid transformation.

The analytical case places a common simple feature on a carbon at
the origin, with dummy atoms at ±1.5 Å on x. A further carbon pair
at ±(0.5,1.25,0.75) breaks rotational ties without moving the centre.
Without this pair the shape-only Tversky fit has several tied starting
orientations. The position-independent direction of the simple point
can then change the unweighted reported feature score after the fit
is rotated. The short Tanimoto example does not require this extra pair.

All feature centres coincide, so a common Gaussian integral cancels.
In the zero-exit reference case, the simple point contributes unit
vector similarity against every partner. The reference self sum is 1.
For one exit along +x the fit self sum is 4 and the cross sum is 2.
For two opposite exits the fit self sum is 8 and the cross sum is 3.
The three self rows in the latter case sum to 3, 8/3 and 7/3 using
the pair weight (2 + max(0, dot))/3 on directional points.

Check the cross sum divided by the Tanimoto denominator or by the
95/5 and 5/95 weighted self sums, with feature similarity capped at 1.
The atomic shape score is 1. Use feature weights 0, 0.5 and 1.
The following scores use the default 0.5 weight and Tanimoto.

| Reference exits | Fit exits | Pin | Proposed |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 1 | 1 |
| 0 | 1 | 5/6 | 0 |
| 1 | 0 | 0 | 0 |
| 0 | 2 | 3/4 | 0 |
| 1 | 1 | 1 | 1 |
| 2 | 2 | 1 | 1 |

The count rule applies after optimisation to all four contributions.
A nonzero reference with a different positive fit count remains rejected.
Reference exit features still receive weight 10, fit features retain
weight 1, and atom labels and both poses survive rejection. The rigid
descriptor result and its stored double contributions are checked too.
The comparison still uses the first volume on each side. Mixed exit
counts across a single ensemble, matching individual connection IDs and
the separate flexible rescore are outside this correction.

## phesaopt-002 · Positive candidate counts

Both principal-axis (PMI) and triangle loops use a postincremented
zero-based counter and stop only when its old value exceeds the requested
number. That permits one additional candidate. Earlier selection before
5746a0a0 took the minimum of the available and requested counts. The
public settings name counts, and the separate 20-result receptor limit
already stops at equality.

The proposal caps positive counts at the number requested. Preserve the
existing single optimisation at zero because `align` takes the first
solution directly. Negative counts still allow no optimisations in that
route. No guarantee is made for callers asking for a best solution with
every route disabled. The public numeric defaults and serialization
are unchanged, but the effective default search depth is smaller.

Each synthetic candidate has an identical carbon centre and three
pharmacophore points making one scalene triangle. Each pair yields
one PMI and one triangle proposal. The first transformation distinguishes
the routes, a rotation for PMI and translation for the triangle.
Check the selected conformer indices in stable tie order, the unit
similarity and all four contributions.

| Available per route | Requested PMI / triangle | Pin | Proposed |
| ---: | ---: | ---: | ---: |
| 0 | 10 / 50 | 0 / 0 | 0 / 0 |
| 3 | 4 / 5 | 3 / 3 | 3 / 3 |
| 3 | 3 / 3 | 3 / 3 | 3 / 3 |
| 4 | 0 / 0 | 1 / 1 | 1 / 1 |
| 4 | −1 / −1 | 0 / 0 | 0 / 0 |
| 3 | 1 / 2 | 2 / 3 | 1 / 2 |
| 56 | 10 / 50 | 11 / 51 | 10 / 50 |
| 102 | 20 / 100 | 21 / 101 | 20 / 100 |

The last row uses the doubled settings from shape docking. Check
`alignToNegRecImg` separately for the final 20-result cap. A disabled
triangle path, a single active route at zero and Integer.MAX_VALUE
are included.

**Ranking impact.** Use four carbon positions (−2,0,0), (0,−1,1),
(1,0,−1) and (1,1,0). Fit 0 stretches x by 10%. Fit 1 rotates the
unmodified cloud about z by 0.5 radians. The stretched cloud starts
closer, but a rigid rotation can restore the second cloud exactly.
At one requested PMI optimisation the pin returns both and scores
the second at 1.000000. The proposed change returns the stretched
one at 0.975392. Requesting two restores both. A stricter count can
therefore change the best score, even with unchanged scoring equations.

Recompute the Tanimoto ratio from each delivered pose using the
[carbon Gaussian integral and distance cutoff](shape.md). For a
relative integral error bound e = 1.27e−5 and a ratio no greater than
1, the worst ratio error is at most 4e/(1 − 3e). Use 5.1e−5 absolute.
No exact optimiser trajectory is required.

## Verification

The unchanged tests passed 7/7 on all three parents. Against the corrected
expectations five controls passed and only the two named methods failed.
Each Java 8 isolated overlay removed its own failure. Together the changes
passed 7/7 on all three builds. Both exact PR snippets were compiled with
`javac --release 8` and run on each parent, each relevant isolated change
and both together. The first example prints 0.8333333 and 0.0 on the
parents and two zeros with the correction. The second prints 4 and then 2.

On the pin, each isolated change passed 101 existing controls. Including
the new tests, both the unchanged and corrected runs passed 108/108.
Another 108/108 passed with the earlier point, shape, volume and triangle
proposals from waves 89, 164 and 170 and their respective corrected tests.
Real screening rankings and performance effects remain unmeasured.
