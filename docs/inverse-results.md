# Diagnostic removal of the explicit inverse torsion record

The [original mirror comparison](handed-results.md) failed 18 of 48
checks. All 48 passed under the [diagnostic intervention](inverse-design.md).
The largest absolute frequency difference was 0.0091553 at slot two
for forms 0 and 2 in state P. The signed interval was approximately
[−0.056470, 0.038160], inside the original ±0.10 margin. The minimum
orientation measure was 0.732627. All 49,152 frames using the forward
key agreed byte for byte with the unmodified study.

Both repetitions produced 98,304 frames with SHA-256
`e92e622ce1282f447172ed8fbd0df244bfabea9afbe9ff4f9fe23da7c2b3f81a`.
The capture checks the original receipts and builds a temporary set of
resource files. The pin and original data stay unchanged. After the
original study run the following commands from the project root.

```sh
python3 scripts/test_inverse_effect.py
python3 scripts/inverse_capture.py
python3 scripts/inverse_effect.py
```

The final command verifies both captures, compares all forward frames
and writes reports/local/inverse-results.json. The three control tests
exercise alignment, invalid input and replay on synthetic data.

This intervention is sufficient to remove the observed asymmetry under
the selected seeds and settings. It does not identify the correct
physical distribution, determine why the two stored rows differ or
close the failed original screen. No replacement parameters are proposed.
