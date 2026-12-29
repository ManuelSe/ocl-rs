# Independent checks of regression validation and flexible alignment

These two drafts initially rated S3-A have mathematical oracles, but the impact
on molecular identity or stored records was less clear. The independent
checks support **S2-A for each** under [the review rubric](review-calibration.md).
They demonstrate incorrect calculations on ordinary inputs. Validation
rows are duplicated or omitted from temporary subsets. The caller's source
data remain available. Alignment can change an optimized pose by design.
An incorrect derivative is consequential, but these examples do not
demonstrate loss of a molecular graph, mapping, or saved coordinates.
No review status, rating, proposal or accepted scientific output was changed.

## pls-001

[Earlier validation](pls-validation.md) used exact fits. Here the four
rows (−4,4,6), (−4,6,4), (4,4,14), (4,6,16) deliberately include a
predictor interaction. The responses on opposite diagonals sum to 22
and 18. Any affine plane through three corners has zero mixed difference.
A full two-factor fit must therefore miss the fourth response by 4.

For one factor, project the two predictors onto the sum of predictor
vectors weighted by response, subtracting the mean response from each
weight in centered mode. Fit an ordinary least-squares line with intercept
on that scalar projection. Across all four omissions, the absolute errors
are below 3 when centered and above 5 otherwise. Consequently every
possible draw in the selector's seven quarter-holdouts must prefer one
centered factor or two raw factors. This conclusion is independent of
the random shuffle and median convention. It tests propagation of the
chosen preprocessing policy through the deprecated validator.

All 16 direct predictions agree to 1e−8 on every build. For each prediction
the observed label and a deliberately shifted label (+3) test absolute
error and sum of squared errors, also to 1e−8. A separate partition check
uses duplicate predictor vectors with four distinct labels. All four
labels must survive once across each pair of subsets.

| Build | Wrong raw / centered scores out of 16 each | Unique rows at 25%, 50%, 75% held out | Selected factors raw / centered |
| --- | --- | --- | --- |
| Pin and parent | 0 / 16 | 3, 2, 3 | blocked by invalid folds and scores |
| Isolated and combined | 0 / 0 | 4, 4, 4 | 2 / 1 |
| Parent selector with other three fixes | 0 / 0 | 4, 4, 4 | 2 / 2 |

The last control rejects dropping the centering change. Its incorrect
second factor on the full centered symmetric sample also triggers a zero
norm diagnostic. These conclusions cover this interaction and these
fold sizes. They do not establish rank handling in general, validation
on an external dataset, or equivalence to other PLS algorithms.

## alignmentshape-group-011

The [feature](shape-feature-overlap.md) and [geometry](flexible-geometry.md)
tests isolated components. This check exercises them together. Ethane
has no pharmacophore features. CCOC, NCCO, acetic acid and propane-1,3-diol
exercise other feature sets. Each self-pair is displaced, rotated about a
non-axis-aligned vector and perturbed at each available torsion. The same
pose is repeated with both inputs moved by (11, −4.4, 6.6) Å. The force
field cutoff is raised out of range to isolate the overlap objective.
The score must be repeatable within 1e−10, invariant under common translation
within 1e−6, and linear between shape-only and feature-only scores at
feature weights 0.23 and 0.71 within 1e−6.

Central differences at steps 0.01 and 0.005 Å or radians must agree
within 0.002 and both match the supplied derivative within 0.005 in
absolute score per unit. The two steps check stability against Gaussian
table interpolation and truncation. Steep components with magnitudes
above 0.05 also exercise sign reversal as a negative control.

| Build on identical input | Nonfinite scores / 40 | Derivative misses / measurable components | Largest finite absolute deviation |
| --- | --- | --- | --- |
| Pin and parent | 8 | 228 / 264 | 2.528683 |
| Isolated and combined | 0 | 0 / 312 | 0.001244 |

All measurable differences passed the two-step stability check.
The fixed versions rejected 102 reversed translation, 92 reversed
rotation and 36 reversed torsion components. The combined build with
its own seeded generator gave different coordinates for CCOC, NCCO and
propane-1,3-diol. It also passed 312 components, maximum deviation
0.000785. Replay checks atom order and connectivity before restoring the
parent input. The parent supplies geometry only. No expected scores or
gradients come from the parent.

The gradient must differentiate the returned score regardless of how
empty features are valued. The finite empty-pair convention itself needs
maintainer agreement. The checks leave strain penalties, Tversky ranking,
optimization trajectories, atom weighting policies and docking accuracy
open. Passing this panel does not establish general patch independence.

## Standalone reproduction

Use Java 21. Set PARENT to a clean local OCL checkout at
4a80692d978b4b6fa38967e702209d8f57c986aa containing both draft commits
in its object store. Set BASE, PIN and UNION to absolute paths to the
built parent, 8b796f0e (2026.12.1) and local integration
730e39745ea1be098eea265c963be898d8d50734 JARs. Run in a Bash shell from
the project root. These drivers assert the corrected contracts, so each
pin and parent invocation and the final selector control exit 1. They
are deliberately outside the default test and coverage run.

```bash
d=$(mktemp -d)
javac -proc:none -cp "$BASE" -d "$d" validation/differential/Review{Predictions,Flexible}.java
overlay() {
  mkdir "$d/$1"
  git -C "$PARENT" archive "$2" $(git -C "$PARENT" diff --name-only "$2^" "$2") |
    tar -C "$d/$1" -xf -
  javac --release 8 -proc:none -cp "$BASE" -d "$d/$1" $(find "$d/$1/src" -name '*.java')
}
overlay pls 8bae809f6da30e5c49f11e278757f9f71ded1403
overlay flex a30a792276da4db9b856f49c29a8244782cfd08d
probe() {
  java -ea -Xmx384m -XX:ActiveProcessorCount=2 -cp "$d:$1" "${@:2}"
}
probe "$BASE" ReviewFlexible emit > "$d/poses"
for jar in "$PIN" "$BASE" "$UNION"; do
  probe "$jar" ReviewPredictions
  probe "$jar" ReviewFlexible replay < "$d/poses"
done
probe "$d/pls:$BASE" ReviewPredictions
probe "$d/flex:$BASE" ReviewFlexible replay < "$d/poses"
probe "$UNION" ReviewFlexible
cp -R "$d/pls" "$d/control"
rm "$d/control/com/actelion/research/calc/regression/linear/pls/RegressionModelCalculatorOptimumFactors.class"
probe "$d/control:$BASE" ReviewPredictions
```
