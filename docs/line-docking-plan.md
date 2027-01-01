# Line search and redocking protocol

This development follow-up uses the [3PTB protocol](redocking-protocol.md)
and its archived inputs. The initial four pin-overlay trials disclosed
mixed changes. No observation on this complex is held out. Compare
4a80692d and ded0dbbd with only the two-line reversal correction. Also
compare the pooled tree before and after those two lines. Check that
the diff is identical. Exclude the pin here because its protein builder
has a separate oxygen issue.

For each pair keep the extraction, archive, graph state, scoring
function and search budget fixed. Report every preparation and
repeatability failure. Require identical receptor records within a
pair and verify pose assignments with both independent readers.
Measure raw change, the first score, the first heavy-atom RMSD under
both assignments, the best available pose and whether the top pose
exceeds 2 Å. Count shifts above 1e−12 Å in the resonance-aware metric,
as in the preceding study. Retain individual outcomes. No change
direction is required or interpreted as proof of accuracy. These
pairs are related configurations of one system.
