# Reversal in a line search

## An analytic minimum

Minimize `f(x) = (x − 0.051)²` from zero, with derivative
`2(x − 0.051)`. The minimum is unique. The first trial at 0.1 lowers
the value from 0.002601 to 0.002401. Its derivative has changed sign
and retains 49/51 of the starting magnitude. The search therefore
reverses direction. A distance of 0.1 measured in the new direction
now represents −0.1. Adding the next step of 0.01 takes the search
to −0.01. The better point is discarded and L-BFGS returns zero.

In force-021 (S2-A) the signed distance is reversed with the direction.
The derivative is projected at the selected point in that direction,
so the next step goes to 0.09 with the correct slope for the acceptance
test. With 20 iterations and tolerance 1e−8 the result is 0.051.
The public reproduction is [Bowl](../validation/differential/Bowl.java).
The pin, 2026.12.2 release build, parent 4a80692d, master 46b34fc3 and
force-012 alone all returned zero. The isolated proposal ded0dbbd
and joint builds returned 0.051. The stationary-start API question
in force-012 is tracked separately.

## Tests and controls

[LineRecoveryTest](../validation/java/src/test/java/LineRecoveryTest.java)
checks 288 reversals across one and three dimensions, translations,
signs, distances, curvatures and iteration budgets. An independent
792-case run included 504 unchanged controls. Fixing only the distance
missed the one-iteration acceptance check in 144 cases even though
the final minimum can agree. Changing only the slope left the original
failure. [LineProtocolTest](../validation/java/src/test/java/LineProtocolTest.java)
also checks the returned gradient and energy, normalization, step
bounds, two overshoots, and the 40-trial stop on a constant slope.

[LineSweep](../validation/differential/LineSweep.java) uses 18 curvatures,
3 starts, 2 directions and 256 distances. For each quadratic it records
a single search and a separate 20-iteration optimization. The Python
[reader](../scripts/line_sweep.py) reconstructs the first step and
reversal condition, compares the returned energy to the best observed
value and checks the final derivative against 1e−8.

| Outcome per build | Parent | Isolated correction | Joint with force-012 | All proposals |
| --- | ---: | ---: | ---: | ---: |
| Trials | 27,648 | 27,648 | 27,648 | 27,648 |
| Better point discarded | 2,982 | 0 | 0 | 0 |
| Final derivative below tolerance | 24,546 | 27,528 | 27,528 | 27,528 |
| Changed rows outside the reversal cases | 0 | 0 | 0 | 0 |

All 120 remaining failures occur at curvatures 64 and 256 with
distances 1 through 10 divided by 2048. Both 0.1 and 0.01 overshoot
by more than the initial distance. No lower trial was lost. The
boundary control at 11/2048 accepts the second trial. This limits
what can be inferred about general convergence.

## Downstream effects

The combined tree d084f66bf without force-021 and a636c60cb with it
integrate cleanly. The latter still fails **two portable checks**.
Both failures remain in the standard comparison. No reference,
range or negative control has been adjusted.

* `FlexibleSearchAuditTest.initialScoreDiscrepancy` requires a difference
  above 0.5 between the correct replay and one seeded with a translation
  in place of the initial score. With the fix the maxima are 1.16053
  and 0.41845 for the three- and five-carbon fixtures. The correct
  replay reproduces every coordinate exactly in both builds. The first
  move is still rejected with the score and accepted with the translation.
* `ShapeOptimizerTest.positiveCounts` expects the stretched tetrahedron
  score between 0.97 and 0.98. At stretch 1.1 it moves from 0.97539156
  to 0.98884052. Direct Gaussian integration on the returned pose gives
  0.98883143. With two fits at 12 stretches on each of the two builds,
  all 48 scores agree within the existing 5.1e−5 tolerance. The largest
  absolute difference was below 1.49e−5.

A separate pin overlay changed the following first-pose
resonance-aware RMSDs in Å on the 3PTB fixture. All four strict
first-pose RMSDs remained below 1.40 Å, with finite poses and unchanged
receptor coordinates. One complex cannot establish general accuracy.

| Score | Steps | Pin | Overlay |
| --- | ---: | ---: | ---: |
| CHEMPLP | 0 | 0.51986 | 0.95893 |
| CHEMPLP | 12 | 0.87914 | 0.60306 |
| IDO | 0 | 0.71322 | 0.68219 |
| IDO | 12 | 0.70607 | 0.72013 |

## Replay

Use fresh builds and separate class directories. Run these commands
for each tag with its JAR and an empty output directory.

```sh
javac -proc:none -cp "$jar" -d "$out" validation/differential/{Bowl,LineSweep}.java
for mode in ea da; do
  java -"$mode" -cp "$out:$jar" Bowl
  java -"$mode" -cp "$out:$jar" com.actelion.research.chem.optimization.LineSweep >"$raw/$tag-$mode.txt"
done
```

Tags in the [report](../reports/line-sweep.json) are pin, current26
(parent), master, point, slope, both (pin overlays changing signed
distance, projected slope or both), force-021, pool (af7abd8a),
union93 and union94 (the two combined builds above). Run
`python3 scripts/line_sweep.py "$raw"` to recount and require identical
assertion modes. Status 2 retains losses or missed convergence.

Run `python3 scripts/candidate.py "$before" --outstanding force-021`
on the earlier build. Run `python3 scripts/line_trial.py "$after"`
to diagnose the complete proposal with the same graph and portable
comparisons. Status 2 reports differences in `reports/local/line-trial.json`. A normal candidate run
still rejects them. To inspect the two effects independently, after
compiling the test tree use each combined JAR first on the classpath.
[LineEffects](../validation/differential/LineEffects.java) invokes the
original private fixture helpers without changing the test sources.

```sh
t=validation/java/target
cp="$jar:$t/test-classes:$t/classes:$(cut -d: -f2- "$t/cp")"
javac -proc:none -cp "$cp" -d "$out" validation/differential/LineEffects.java
java -ea -cp "$out:$cp" LineEffects
java -da -cp "$out:$cp" LineEffects
```
