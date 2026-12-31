# Fluoro- and bromobutane mirror comparisons

**The [four-return screen](halogen-protocol.md) failed.**
On pin 8b796f0e all 94 failures among 4,352 comparisons were between
opposite configurations of 2-bromobutane. Every same-configuration
traversal comparison passed. Both strategies passed all fluorine
comparisons. The [complete results](../reports/halogen-paths.json)
preserve each comparison, including zero counts.

| Bromine mirror contrast | Failed per traversal | Traversals |
| --- | ---: | ---: |
| Pure random | 31 | 2 |
| Adaptive random | 16 | 2 |

For each of 12,288 seeds, four attempts were recorded for eight
inputs and two strategies. For one configuration of bromobutane
the fourth slot was always occupied. For its mirror it was always
empty. The difference of 1.0 exceeds the 0.10 margin even after
subtracting the simultaneous radius of 0.047181 rounded up. The
power bound at zero difference was 0.999687. No configuration
or graph check failed. The minimum normalized signed volume was
0.73896785 or greater.

An initial 512-seed shard exceeded its 900-second timeout. The
complete capture was repeated with 256-seed shards and a 2,400-second
timeout. The six-worker and five-worker files agreed byte for byte,
including with the earlier complete file. Only one file contributed
to the sample. All three SHA-256 digests were
`46786ad002c74775238e2d2be2c944ebf3b8de73a228edf0289f9ce9b339ebde`.
Two analyses gave identical reports. Five controls passed.

## Empirical inputs

Recalculation from plane normals gave the following angles. The
[diagnostic](../reports/halogen-angles.json) records counts per
traversal and strategy. The maximum deviation from integral degrees
was below 1.07e−13°.

* Both fluorine configurations gave 60°, 180°, 300° and one empty slot.
* COD line 4284 for bromine has peaks 66°, 192°, 218° and 292° with
  weights 8, 36, 5 and 50. Each was returned once per block.
* Line 4283 has 70°, 189° and 296° with weights 12, 52 and 35. Four
  of the 12,288 blocks per traversal and strategy used the lower
  range endpoint 173° in place of 189°. All had an empty fourth slot.

Both signed keys are present and were read directly, as specified by
[TorsionDB](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDB.java).
The [generated histogram issue](torsion-bins.md) concerns a different
path. No missing histogram has to be synthesized for either bromine
entry. As with [chlorobutane](handed-results.md), these differences in
the underlying data need scientific review. Scoring this as an
additional retrieval bug would not be justified.

## Reproduction and intervention

With the project environment active, run the following from the root.
The comparison writes the full report to reports/local and exits
nonzero for the failed equivalence test.

```sh
python scripts/test_halogen_paths.py
python scripts/halogen_capture.py
python scripts/halogen_paths.py
python scripts/halogen_angles.py reports/local/halogen-1.txt 12288
```

As a post hoc diagnostic, use the first 64 blocks and suppress only
line 4283 in an isolated resource copy. Run in Bash with JAR set to
a built library and OUT an empty temporary directory.

```sh
data=upstream/openchemlib/src/main/resources/resources/cod
mkdir "$OUT/copy"
cp "$data/bondLengthData.txt" "$OUT/copy"
for f in "$data"/torsion*.txt
do
  sed '4283d' "$f" > "$OUT/copy/$(basename "$f")"
done
javac -proc:none -cp "$JAR" -d "$OUT" validation/ensembles/{HalogenPaths,HalogenFallback,HandedLookup}.java
sourcefile=reports/local/halogen-1.txt
awk 'NR%64==1 {print $3} NR==4096 {exit}' "$sourcefile" > "$OUT/seeds"
mapfile -t inputs < <(awk 'NR%8==1 {print $4} NR==64 {exit}' "$sourcefile")
java -ea -cp "$OUT:$JAR" HandedLookup
java -ea -cp "$OUT:$JAR" HandedLookup "$OUT/copy"
java -ea -cp "$OUT:$JAR" HalogenPaths "${inputs[@]}" < "$OUT/seeds" > "$OUT/a"
java -ea -cp "$OUT:$JAR" HalogenFallback "$OUT/copy" "${inputs[@]}" < "$OUT/seeds" > "$OUT/b"
python scripts/halogen_switch.py "$OUT/a" "$OUT/b"
```

For the pin the ordinary file matched the first 4,096 slots exactly.
On the [pin](../reports/halogen-switch-pin.json),
[master 46b34fc3](../reports/halogen-switch-master.json) and
[combined b00f31fb](../reports/halogen-switch-union.json), only
the two presentations of the affected bromine configuration changed.
All 64 paths per presentation and strategy then contained four
states at 68°, 142°, 168° and 294°, the reflections of line 4284.
On the ordinary combined build one 173° return replaced 189° for
the direct traversal in each strategy. No source data was changed.
The intervention identifies a cause of exhaustion without endorsing
replacement of an empirical row or proving population equivalence.
