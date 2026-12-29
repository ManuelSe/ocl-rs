# Mirrored 2-chlorobutane results

**The [prespecified screen](handed-conformers.md) failed.** All 98,304
frames retained the specified stereocentre and connectivity. The smallest
normalized signed volume after accounting for configuration was 0.702441.
All 24 within-configuration comparisons passed. Of the 24 comparisons
across configurations, 18 failed. The largest difference in observed
frequencies was 0.670044, with simultaneous radius 0.047315 rounded up.
This exceeds the 0.10 margin even after subtracting the radius. The
power bound under the stated model was 0.99889.

The three and five worker captures agreed byte for byte on 8b796f0e.
Their SHA-256 was
`162eddfcd71cefd3d5ad1f8c7276f0f074969f3088147658458055db03416c29`.
After setup run the following commands. The second writes the complete
comparison to reports/local/handed-results.json and exits nonzero on
the observed failure. The third is a post hoc diagnosis.

```sh
python3 scripts/handed_capture.py
python3 scripts/handed_conformers.py
python3 scripts/handed_angles.py
```

## Where the asymmetry enters

Both traversals select chlorine, stereocentre, methylene and terminal
methyl. The two enantiomers have the same torsion ID stem
`gJPHADILuTbGQbgI[kAHP` with different suffixes. Both IDs occur
explicitly in the [COD data](../upstream/openchemlib/src/main/resources/resources/cod).
TorsionDB.getTorsionInfo attempts exact lookup first. Its
normalization and inversion branch is used only for a missing inverse.

| Suffix | File line | Stored degrees | Defaults after merging | Frequencies after merging |
| --- | ---: | --- | --- | --- |
| > | 4269 | 65, 275, 297 | 65, 275, 297 | 24, 2, 74 |
| < | 4268 | 158, 181, 188, 193, 270, 295 | 158, 186, 270, 295 | 4, 16, 8, 72 |

[Plane normals](../scripts/handed_angles.py) and atan2 independently
recover the angles from coordinates. In the OCL sign convention modulo
360°, every traversal of the first form gave 8,192 of each default.
Neither traversal of its mirror returned that reflected support.
The first mirror traversal gave 6,212 at 158°, 6,068 at 186°, 6,152
at 270°, 6,139 at 295°, four at 308° and one at 280°. Reversing
the traversal moved one from 280° to 270°. The two exceptional angles
are upper range endpoints, available when BaseConformer.connectFragments
can reduce a collision. The maximum deviation from an integer was
below 1.3e-13 degrees. Pure random sampling here explores available
states without replacement. The frequency column is not a prediction
of the empirical fractions in this experiment.

## Diagnostic with a temporary copy

The following experiment omits one record from a separate directory
to exercise the inverse fallback. Keep the official resource files
and protocol unchanged. Supply the JAR as CP and launch fresh JVMs
to isolate process-wide state.

```sh
out=$(mktemp -d)
data=upstream/openchemlib/src/main/resources/resources/cod
cp "$data/bondLengthData.txt" "$out"
for file in "$data"/torsion*.txt
do
    sed '4268d' "$file" > "$out/$(basename "$file")"
done
javac -proc:none -cp "$CP" -d "$out" validation/ensembles/HandedLookup.java
java -cp "$out:$CP" HandedLookup
java -cp "$out:$CP" HandedLookup "$out"
```

On the pin, 2026.12.2, 4a80692d and combined tree e13b0b8c the two
mirror traversals alone switched to 63°, 85°, 295° and weights 74,
2, 24. For seed one these angles were all returned. The bromine and
fluorine controls retained their defaults. The two signs of 180° are
equivalent and were normalized for this diagnostic.

This explains the failed comparison at the level of model inputs.
It does not establish a defect in retrieval or determine which empirical
distribution is appropriate. The original result remains open for
scientific review. No resource replacement or upstream change is proposed.
