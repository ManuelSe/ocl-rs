# Naturally one-sided torsion lookups

The [predeclared development study](inverse-protocol.md) used three
molecules whose signed torsion keys have only one orientation in the
pinned table. Two traversals of each hand were compared under pure
and adaptive sampling. Each seed contributes one path of up to four
returns. Exhaustion is retained in all subsequent slots.

## Results

All 15,480 simultaneous comparisons met the prespecified 0.10 margin.
The largest absolute gap was 118 of 12,288 paired seeds (0.009603).
It occurred in slot two of the reversed S/O mirrors for peak C in
pure sampling. The gap plus the simultaneous radius of 0.049321
was below 0.058924. The joint power bound at zero difference was
0.995659 under the independent seed assumption.

| Terminals | Strategy | Returned frames | Distinct paths across presentations | Largest absolute count gap |
| --- | --- | ---: | ---: | ---: |
| O/F | Pure | 49,152 | 1 | 0 |
| O/F | Adaptive | 49,152 | 1 | 0 |
| I/O | Pure | 98,304 | 2 | 40 |
| I/O | Adaptive | 98,304 | 1 | 0 |
| S/O | Pure | 196,608 | 24 | 118 |
| S/O | Adaptive | 196,608 | 6 | 107 |

The two worker counts produced identical captures. Each contained
688,128 returned frames and 491,520 exhausted slots. The minimum
normalized signed volume after mapping was 0.734811. No peak assignment
was tied. All rotations fell within 1.14 × 10⁻¹³ degrees of a center.

The [RDKit recount](../scripts/inverse_crosscheck.py) independently
read both raw captures, measured signed dihedrals and checked the hand
of every return. An angle farther than 10⁻⁷ degrees from all designated
peaks fails this extra diagnostic. It is specific to this discrete
library sample. This check reproduced every path count. Analytic
controls reject a reflected center and a one-degree perturbation
for all twelve presentations.

The [full results](../reports/inverse-paths.json) and
[RDKit summary](../reports/inverse-crosscheck.json) are development
observations. This study measures consistency under traversal and
reflection at one margin. It cannot establish physical populations,
accuracy of empirical weights, or generality beyond the selected keys.

## Reproduction

Use the pinned Java build and the development comparison environment
with RDKit 2025.09.3. The collector runs five and six workers and can
resume from verified local shards. The second command reads both
digests and analyzes the common capture.

```sh
python scripts/natural_inverse_capture.py
python scripts/inverse_paths.py
cmp reports/local/inverse-paths.json reports/inverse-paths.json
python scripts/test_inverse_paths.py
python scripts/test_inverse_crosscheck.py
for n in 1 2
do
  python scripts/inverse_crosscheck.py "reports/local/natural-inverse-$n.txt" reports/inverse-paths.json | cmp - reports/inverse-crosscheck.json
done
```
