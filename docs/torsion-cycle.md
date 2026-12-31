# Torsion ranges and strain on a circle

Three effects are isolated in TorsionDB. They are grouped for review
with [torsion-006](torsion-bins.md) because a stored profile, its
reflection and the interpretation of its range share the same angle
convention. The change was checked against parent 4a80692d, master
46b34fc3, release 2026.12.2 and pin 8b796f0e. Each issue reproduced on
all four. The pin also has the older inversion error in torsion-003.
All counts below use the proposal parent unless stated otherwise.

## Merging across the end of a turn

[PeakWrapTest](../validation/java/src/test/java/PeakWrapTest.java)
uses COD rows 1853 and 2019, counted from one. The first has angles
356° and 9°, weights 45 and 54, and intervals [339,361] and [1,22].
Subtracting a turn from the first angle gives −4°. The rounded weighted
mean is 3° and the outside endpoints are −21° and 22°. The original
code selects the two inner endpoints, giving [1,1].

For the second record the mean of 174° and 187°, weighted 54 and 44,
rounds to 180°. This is zero in a half-turn table. Repeating the
table at 180° produces a peak at 360° if the endpoint is retained.
The documented domain of getTorsions excludes 360°. **torsion-007**
keeps the outer endpoints on the same turn as the peak and uses the
half-open domain. Interior peaks and merges ending just before the
turn are covered in the [profile controls](torsion-profile.md).

The independent calculation uses integer weights and circular gaps.
It joins the closest neighboring pair within the span, using input
order for ties. A half degree rounds toward the higher integer. The
calculation starts from the four raw COD text files. It checks the
order, weights and both endpoints of all 2,686 stored periodic records.
These rules reproduce the documented weighted merge and the observed
tie convention. They do not predict the preferred angle of a new
molecule. Rounded weights need not sum to 100. For example the weights
53, 10, 13 and 25 in row 1214 sum to 101. Five profiles contain values
above 100 after merging at 15°, unchanged by the proposals.

## A range crossing zero

[CircularStrainTest](../validation/java/src/test/java/CircularStrainTest.java)
uses the intervals [−4,12] and [12,41] from row 606. At −4° the
normalized index is 356. Comparing only that index misses the left
endpoint. The same happens in the five-degree warning band.
**torsion-008** also checks adjacent turns. The first in-range match
still wins over a warning. At −10°, −9°, −4° and zero the expected
colors are red, yellow, green and green. This change alone corrects
6,872 degree classifications on 598 lookups at the default span.

## A stored orientation without its normalized partner

[StoredStrainTest](../validation/java/src/test/java/StoredStrainTest.java)
parses a molecule with two specified stereocenters and gets the ID
for its central bond. The reference atoms are both real. The test
constructs dihedrals about the central axis, checks the angle returned
by calculateTorsionExtended and uses it in getTorsionStrainClass.
The angle of 75° lies inside [60,86] in row 2056. The normalized key
has no row and the original classifier returns TORSION_NOT_FOUND.
At −75° the expected color is red, which catches a second reflection.

**torsion-009** uses the requested orientation if the normalized
lookup fails. There are 227 such rows. Unknown IDs still return
TORSION_NOT_FOUND. When both orientations exist, the original priority
of the normalized range is preserved. Independently fitted orientations
may have different limits. The preferred convention for such pairs
remains a scientific review question. With only this fallback applied,
29 restored IDs still have errors across zero at span 15°.

## Combined evidence

The [capture](../validation/differential/TorsionCycle.java) visits
7,382 stored IDs and 323 generated mirrors. It records maxima, weights,
limits and strain at every integer angle from −180° through 179°.
The [reader](../scripts/torsion_cycle.py) colors a circular grid from
the reported intervals, painting warning bands before green intervals.
Each of the 2,773,800 strain results per build and span is checked
against this grid, using symmetry and lookup priority. This checks
the classifier conditional on the limits. The separate raw profile
calculation above checks how periodic limits were obtained.

| Span | Stored periodic profiles differing on parent | Changed profiles including mirrors | IDs with changed strain | Residual profile or grid differences |
| ---: | ---: | ---: | ---: | ---: |
| 0° | 0 | 0 | 813 | 0 |
| 5° | 7 | 7 | 821 | 0 |
| 15° | 31 | 35 | 837 | 0 |
| 30° | 107 | 119 | 871 | 0 |

The [report](../reports/torsion-cycle.json) retains failures. At 15°
there are 89,236 changed degree results, of which 81,720 were missing.
The pin's 81 malformed profiles include generated mirrors. A simple
containment test misses ten incorrect parent profiles at 30°.
The independent periodic calculation detects all 107. Stored weight
multisets were preserved. The previous histogram probe also passed
all three mode orders on the pool and combined build.

Each proposal was checked separately, then as ecf580489 and in the
463-branch integration e5554acad. All six focused checks passed with
both assertion settings on the pool and integration. The integrations
before and after preserved the same two [line-search differences](line-recovery.md)
in 3,362 portable checks. The changed ranges can alter conformer
sampling. No equivalence of individual search trajectories is assumed.

## Reproduce

Use a separate output directory and JVM per build. The ten build tags
are listed in the reader. The three individual tags correspond to the
patches above. The pool includes torsion-006 and the integration tags
union94 and union95 refer to a636c60cb and e5554acad.

```sh
javac -proc:none -cp "$jar" -d "$out" validation/differential/TorsionCycle.java
for span in 15 0 5 30; do
  for mode in ea da; do
    java -"$mode" -Xmx512m -cp "$out:$jar" TorsionCycle "$span" >"$raw/$tag-$span-$mode.tsv"
  done
done
python3 scripts/test_torsion_cycle.py
python3 scripts/torsion_cycle.py "$raw" >reports/local/torsion-cycle.json
cmp reports/local/torsion-cycle.json reports/torsion-cycle.json
```

The reader returns 2 for recorded differences and rejects unequal
assertion-mode captures. The checked-in aggregate is provisional.

## Effect on conformers

[PeakSampling](../validation/differential/PeakSampling.java) exhausts
five poses of a model acid, its methyl ester and their mirrors for
32 seeds and each of four strategies. The first interval around 1°
changes from [5,5] to [−14,14]. The reflected control has its own
peak at 19° and interval [−4,30]. Every request checks the keyed
bond and the actual torsion angles, including uniqueness after rounding.

The [paired capture](../reports/peak-sampling.json) shows zero changes
of rounded centre or order. All 1,280 poses in the affected orientation
change coordinates. Both opposite configurations are unchanged. A proper
rotation and translation fit by atom index gives the following maximum
RMSDs in Å. The all-atom fit keeps hydrogen indices fixed, including
equivalent methyl hydrogens. It measures trajectory differences.

| Comparison | Heavy atoms | All atoms |
| --- | ---: | ---: |
| Parent to isolated torsion-007 | 0.0248969 | 1.0539064 |
| Parent to torsion-group-006 | 0.0248969 | 1.0539064 |
| Combined before to combined after | 0.0303223 | 1.0079011 |

Repeat per build, using `before` for current26 (parent), source (pin),
master and union94, and `after` for torsion-007, torsion-group-006 and
union95. Run the reader with NumPy 2.5.5 after all captures.

```sh
javac -proc:none -cp "$jar" -d "$out" validation/differential/PeakSampling.java
for mode in ea da; do
  java -"$mode" -Xmx512m -XX:ActiveProcessorCount=2 -cp "$out:$jar" PeakSampling "$status" >"$raw/$tag-$mode.poses"
done
python scripts/test_peak_sampling.py
OPENBLAS_NUM_THREADS=1 python scripts/peak_sampling.py "$raw" >"$raw/peak-sampling.json"
cmp "$raw/peak-sampling.json" reports/peak-sampling.json
```

As a separate intervention on the isolated build, compile a scratch copy
of `org.openmolecules.chem.conf.so.TorsionRule` with these lines after
the range lookup. Prepend its class directory and repeat the `after`
run with assertions enabled. The check on RotatableBond still sees the
new range. The intervention ran 512 times and recovered the complete
parent output byte for byte.

```java
if (("gNy`JDTfzZjfPzt\\moFD"+">").equals(torsionID)) {
    if (range[0][0]!=-14||range[0][1]!=14) throw new AssertionError();
    System.err.println("restoring one interval inside the torsion rule");
    range=range.clone();
    range[0]=new short[]{5,5};
}
```
