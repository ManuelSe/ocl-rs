# Why a small pose change can shift the overlap score

[Line search](line-recovery.md) · [Results](../reports/pose-accuracy.json) · [Docking comparison](line-docking.md)

## Question and inputs

The stretched four-carbon shape from ShapeOptimizerTest.positiveCounts
had a score between 0.97 and 0.98 before force-021. The combined build
still fails that assertion. The [probe](../validation/differential/PoseAccuracy.java)
exports the transform and score for the two returned conformers. Use
the 12 stretches from LineEffects, and start each stretched fit at 32
rotations about z spaced by π/16. Keep the rigid control rotated by
0.5 radians. Use two shape fits with pharmacophore weight zero. This
is one synthetic volume sampled repeatedly.

The [independent reader](../scripts/pose_accuracy.py) uses the original
four positions in Å, (−2,0,0), (0,−1,1), (1,0,−1) and (1,1,0).
Multiply x by the stretch factor before rotating. Reconstruct each
transform from its images of zero and the three unit vectors. Verify
orthonormal columns and determinant +1 within 1e−10. Match by input
indices even when scores are reordered. For the equal-carbon
[Gaussian products](shape.md) evaluate all pair distances using
the same 3.2 Å cutoff as the test. Keep the existing 0.000051
absolute score tolerance. Also compute the integral without truncation
to measure sensitivity to that particular rule.

## Stretch 1.10, no initial rotation

| Quantity | Parent | With force-021 |
|---|---:|---:|
| Cross pairs inside cutoff | 12 | 14 |
| Reported score | 0.97539156 | 0.98884052 |
| Independent score with cutoff | 0.97537732 | 0.98883143 |
| Independent score without cutoff | 0.98935389 | 0.98963296 |

Fitted atoms 2 and 3 moved within range of reference atom 0 in
relative coordinates. All 12 previously included pairs remained in
range. The independent score difference decreases from 0.01345411
to 0.00027907 when the cutoff is omitted. The untruncated integral
is a diagnostic. The production scoring rule is unchanged.

## Full panel

For the 384 stretched fits, 44 reported scores increased, three
decreased and 337 matched within 1e−12. Eighteen fits changed the
included pairs. The largest increase was 0.014571 and the largest
decrease was about 1.7e−8. The two independent integrals give opposite
directions of change for 25 fits. No improvement in global convergence
can be inferred from this example. All 384 rigid controls were
unchanged. The largest absolute score residual with the intended
cutoff was below 0.000015.

Each of four build pairs gave byte-identical observations on the
corresponding side with assertions enabled and disabled. The unmodified
sources in each pair were the same apart from the two line-search edits.
The additional fixes in the three integrated comparisons did not affect
this panel.

| Input name | Before | Input name | After |
|---|---|---|---|
| current26 | 4a80692d | force-021 | ded0dbbd |
| union93 | d084f66bf | union94 | a636c60cb |
| union95-without-line | 70e8a8858 | union95 | e5554acad |
| union97-without-line | 9182be4ef | union97 | 63dddc1c3 |

## Reproduce

Use JDK 21 after building the test classes. Supply each indicated
name and corresponding JAR. Use one shared local output directory.
The four Python tests cover nonrigid frames and reflections, missing
or repeated results, translated shapes and exact inverse rotations.
For the unstretched identity all 16 pairs are inside the cutoff
because even the largest distance is only √10 Å.

```bash
t=validation/java/target
cp="$t/test-classes:$t/classes:$(cut -d: -f2- "$t/cp")"
javac -proc:none -cp "$pin:$cp" -d "$out" validation/differential/PoseAccuracy.java
for mode in ea da
do
  java "-$mode" -Xmx512m -XX:ActiveProcessorCount=2 -cp "$out:$jar:$cp" PoseAccuracy >"$out/$name-$mode.tsv"
done
# After collecting all 16 captures
python3 scripts/test_pose_accuracy.py
python3 scripts/pose_accuracy.py "$out" >"$out/summary.json"
cmp "$out/summary.json" reports/pose-accuracy.json
```
