# Directional coverage of COD torsion inputs

The [single-row diagnostic](inverse-results.md) raised a separate
question. How often can a caller encounter different data sources for
the two orientations of a signed key?

## Resource census

Use the final sign to match rows. A positive key ends in `>` or `+`
and its inverse ends in `<` or `-`. These categories describe the
lookup convention in TorsionDB. No absolute stereochemical convention
is inferred from the sign.

| Period | Both rows | Positive only | Inverse only |
| --- | ---: | ---: | ---: |
| 360° | 970 | 300 | 212 |
| 180° | 98 | 23 | 15 |

For the 1,068 explicit pairs, compare each normalized histogram with
the reflection of its partner. The histogram documentation places bins
at multiples of 5°, while [the potential grid](torsion-potential-grid.md)
uses half steps. Compute both reflections, mapping index i to −i or
−1−i modulo the number of bins. Use circular transport distance. On
each edge, conservation fixes the difference between outgoing and
incoming flow. Cumulative mass differences therefore give a feasible
flow up to a constant circulation. Subtracting a median minimizes the
sum of absolute flows. Multiply by 5° for a mean transport distance.
All costs are calculated as exact fractions before reporting.

| Period | Median at integer bins | Median at half steps | Median of pairwise minima |
| --- | ---: | ---: | ---: |
| 360° | 64.241° | 64.325° | 63.031° |
| 180° | 22.826° | 24.172° | 22.703° |

No explicit pair had zero distance under either convention. These are
descriptive distances between empirical records. Keys have equal weight.
The original sample counts cannot be recovered from peaks scaled to 127.
The observation neither establishes statistical significance nor implies
that the stored inverse should be replaced.

## Java call paths

TorsionDB first tries the supplied key. A missing inverse is synthesized
from its positive partner. A missing positive key has no corresponding
fallback to a negative row. This direction is explicit in getTorsionInfo.
For each of the 7,382 stored records, DirectionalTorsions checks availability
of peaks, ranges, weights and bins. Each signed counterpart is also
checked. Separate processes load angles followed by bins, at merge spans
zero and fifteen, with either order of lookups. All four runs synthesized
323 missing inverses and left 227 positive keys unavailable.

RotatableBond uses TorsionPrediction when a key is unavailable. The
following values were observed in both traversals for the N–C–C–X
torsion of C[C@H](N)CX and its mirror. Angles in degrees are followed
by the stored or predicted integer weights. Weights can sum to 101.

| X | Positive key | Inverse key |
| --- | --- | --- |
| F | prediction 60,180,300 / 25,50,25 | same prediction |
| Cl | prediction 60,180,300 / 25,50,25 | COD 61,188,293 / 65,1,35 |
| Br | prediction 60,180,300 / 25,50,25 | COD 61,189,295 / 57,23,20 |

No change to the documented missing-key return or to model defaults
is proposed. A bidirectional synthesis rule would need an independent
scientific decision. No experimental populations were measured.

## Reproduction

After building the pin, run `python3 scripts/test_torsion_pairs.py`
and `python3 scripts/torsion_pairs.py`. The three tests include 3,450
comparisons to exhaustive assignments of three points on small circles.
The second command writes reports/local/torsion-pairs.json.

Compile validation/differential/DirectionalTorsions.java against the
selected jar. Run DirectionalTorsions without arguments, then in fresh
processes with arguments `0`, `0 reverse`, `15`, `15 reverse`, in order.
The concatenated stdout on 8b796f0e, 2026.12.2, 4a80692d and the
combined review tree f7e808f6 had SHA-256
`c3724a08ea314434d0f317dd14d6edcf116882949a1d54c282f45983523e8402`.
