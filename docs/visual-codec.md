# Flexophore visualization coordinates and atom mappings

[VisualCodecTest](../validation/java/src/test/java/VisualCodecTest.java)
covers [MolDistHistVizEncoder](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistVizEncoder.java).
Run `python3 scripts/project.py test-java` after registration. The
compact descriptor and visualization are encoded separately. Tests
retain the Java observations while two candidate corrections remain
under review.

## moldisthist-010

The encoded C–O–N fragment has a carbon at the origin, oxygen at
(0.9, 1.2, ±0.4) and nitrogen at (2.3, 1.2, 0) in Å. Oxygen is
0.4 Å above or below carbon. The midpoint between oxygen and nitrogen
is at (1.6, 1.2, ±0.2). The encoded block has a 3D flag and a direct
read preserving the coordinates recovers this signed height. The
visualization reader instead produces a drawing with every z value
zero. The default [IDCodeParser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/IDCodeParser.java#L9-L44)
ensures a 2D layout. Its documented 3D mode avoids that step.

The proposed reader selects this mode only for a 3D coordinate block.
Six atom orders, two signs and two definitions of the second point
exercise 24 spatial examples. Relative coordinates remove the shared
translation. With 16-bit spatial encoding and component spans under
2 Å, the 0.001 Å threshold covers component and mean-length rounding
on these small examples. No general bound for larger structures is
implied.

A second probe uses a carbon-13 centre with I, Br, Cl and F in that
priority order. The determinant of the vectors to the first three
ligands relative to F is −16 for R and +16 for the reflected S case.
All 120 atom orders in each orientation retain isotope, element mapping
and CIP designation, including in the original 2D layout. Only the
coordinate-preserving path recovers the three signed components of
each displacement from carbon.

The planar control uses the C–O–N model with z set to zero. An initial
comparison against the uncompressed 1.5 Å bond with a 0.01 Å tolerance
failed. The planar format uses 8 bits per component. Its grid spans
127 positive steps up to 1.4 Å, so C–O has component magnitudes
82 and 109 and O–N has length 127 in grid units. The mean input
length 1.45 Å rounds to index 90 on the logarithmic 0.1–200 Å scale.
The test derives the bond length from those integers and checks it
to 10⁻¹² Å across all six input orders. See the
[coordinate encoder](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/Canonizer.java#L3442-L3559).

## moldisthist-011

With Na⁺ before the same C–O–N graph, the carbon and oxygen points
are mapped to oxygen and nitrogen on reading the visualization.
The writer removes isolated atoms before looking up the original
indices in the canonical map. Sodium after the selected atoms gives
the expected result. The candidate writer preserves referenced atoms
and composes the deletion and canonical maps for the remaining graph.
Source indices, mandatory markers and histograms are checked. This
fix concerns the stored mapping. The separate
[graph selection issue](histogram-graphs.md) affects an in-memory
subset operation.

A supplementary run permuted all five atoms of C–O–N with Na⁺ and
Cl⁻. With three heights and two selections, all 720 input arrangements
per build retained the expected elements and charges, kept selected
sodium, removed unrelated ions and left the five-atom input unchanged.
Explicit hydrogen remapping is outside this panel. The writer already
documents limitations for hydrogen indices. Existing files with
incorrect mappings require re-encoding from their source structures.

## Verification

The four pinned tests passed on `8b796f0`, release 2026.12.2
`fca222e` and snapshot 2026.12.3 `4a80692`. Each corrected test
exposed only its own discrepancy on the original build. The two
isolated patches resolved their respective issues, both application
orders yielded identical Java source and the combined corrected
suite passed. Both examples ran on the original, isolated and combined
builds for 18 checks. All 28 corrected graph and codec tests passed
together with the earlier PPNode candidates and structurecalc-002
on each build. Focused pin JaCoCo 0.8.13 reached all four encoder
methods, 96/99 lines and 37/38 branches.

Both executions of `python3 scripts/project.py verify` passed,
including the repeat with tetrahedral permutations. Temporary
registration exercised 891 tests and 119 prior differences. The
two new candidates remain separate pending review. Rust stays blocked.
