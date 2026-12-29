# Flexophore matching

FlexMatchTest uses hand-built sp³ C, N and O interaction points (390, 391, 392)
and single-peak histograms. Equal-width seven-bin supports shifted by k bins
overlap by max(7 − k, 0)/7. The panel checks the 0.15 cutoff, whole-match
square, individual edges, each endpoint and both operand orders. For query
weights 0.5, 2 and 1, losing only C–N leaves (0.5 + 2)/3.5 = 5/7 of the edge
weight. Covering one of two equal spanning-tree edges in each triangle gives
(1/2)⁴ × (2/3)² = 1/36. Normalization uses x = t⁵, so x^(2/5) = t².
Float comparisons allow the rounding of stored scores.

Additional controls exercise mandatory points, fragment and query modes,
permutation, deduplicated graph extensions, parameter copying, failed-input
sentinels, encoding, supplied OCCNCCO coordinates and phenol atom membership
after removing a water fragment. No sampled conformer coordinates are expected.
The unsupported query-bias setter is tested for its exception. Configuration
round trips and equal-sized controls do not establish whether all flags affect
unequal-sized or conformational scoring.

## Observed differences under review

Each flexmatch identifier has an isolated candidate and a paired passing control.
The tracked test asserts observations on the pin. Candidate expectations are
kept separately.

| ID | Observation | Proposed contract |
| --- | --- | --- |
| 001 | Changing operands can reuse earlier node or distance scores | Match a fresh objective, including per-point views |
| 002 | Switching optimistic mode off loses thresholds | Restore configured thresholds |
| 003 | A supported 64-point operand is rejected | Include the final capacity slot, keep 65 invalid |
| 004 | An invalid query is reported as an invalid base | Identify the offending operand |
| 005 | A positive single-point score lacks its assignment | Retain the accepted match without a distance radius |
| 006 | Partial coloring confuses heap position with reference point | Follow actual reference IDs |
| 007 | Descriptor creation errors can disappear | Preserve the caught exception and clear it on reuse |
| 008 | A retained ordinary hydrogen can overflow the reverse atom map | Include explicit hydrogen slots during fragment removal |
| 009 | A complete match with zero raw spanning-tree length returns NaN | Treat full coverage as one, still apply edge similarity |

The 64-point check probes the final pair and incompatible operands in both
orders. Exhaustive matching of 64 identical points was excluded. Zero-length
partial coverage has no agreed definition and is left unchanged. None of these
candidates changes the official reference.

## Verification

Run the JUnit console with -c FlexMatchTest against each reference build.
The isolated review matrix uses Java 8 source compatibility for candidate
classes, the pin 8b796f0e9e24, release fca222ead6ce and snapshot 4a80692d978b.
The combined run adds HistogramGraphTest and VisualCodecTest with their earlier
graph and codec candidates. The worktree integration run of
`python3 scripts/project.py verify` passed 915 tests with 119 previously
registered corrected differences before registering this panel's candidates.

Focused JaCoCo 0.8.13 on the 24 tests reported 35/35 methods and 202/221 lines
in DescriptorHandlerFlexophore, 43/43 methods and 458/509 lines in
ObjectiveBlurFlexophoreHardMatchUncovered, 16/16 methods and 162/192 lines in
CompleteGraphMatcher, and 9/9 methods and 45/53 lines in
FlexophoreAtomContributionColors. Entry coverage leaves branches untested.

The 24 observation checks passed on each unchanged build. Each isolated
candidate changed its one challenge and the combined candidates changed
all nine. The standalone examples reproduced the same split in 81 runs
(9 cases × 3 builds × unchanged, isolated and combined). Supplemental checks
included 21 raw distance matrices on each build, covering both triangles and
the diagonal, and four retained-hydrogen variants. All 52 tests in the joint
graph, codec and matching panel passed on each build with the applicable
expectations.

The [matcher reuse matrix](flex-match-paths.md) checks every subset of
six candidate revisions, including assignment equality, against the same
controls. It also covers the 64-point boundary with raw histograms.
