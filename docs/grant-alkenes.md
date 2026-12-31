# E and Z in patent reaction records

The [same patent source](grant-stereo.md) also contains directed bonds
around mapped alkenes. This is a separate selection. Do not add its
record count to the tetrahedral panel as if the samples were disjoint.

Look for two adjacent bracketed CH tokens joined by a double bond
and immediately flanked by direction marks. The [scanner](../scripts/grant_alkenes.py)
uses a lookahead so a shared bond in a conjugated sequence can end
one match and begin another. Keep only acyclic sites. Removing the
central edge must disconnect its endpoints. Require one other mapped
single-bond neighbour on each end, with matching correspondence on
both sides. Orient the external pair by increasing endpoint map ID.
Both outer neighbours outrank H. In a linear traversal two like marks
give E and opposite marks give Z, regardless of traversal direction.
See the [SMILES double bond convention](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html).

## Selection and controls

Use the same 1,200-character ceiling, simple token vocabulary, atom
limits, product grouping and map checks as the methine panel. Exact
duplicates among marked rows count once. The [report](../reports/grant-alkenes.json)
lists all first exclusions. The 3,069 development reactions include
201 with multiple checked pairs and one with eight. Of 3,421 pairs,
2,607 are E on both sides and 769 are Z on both. A change to E is
written for 29 and a change to Z for 16. These are record-level
observations, without any mechanistic inference.

[RDKit](../scripts/grant_geometry.py) reads the two sides without
sanitization. Check endpoints, H counts, bond order, ring membership
and external map order. Assign stereo from bond directions. All
5,259 trans and 1,583 cis labels agreed with the lexical predictions.
The [controls](../scripts/test_grant_alkenes.py) cover all eight
direction combinations on a diene, a ring, an incomplete indication,
exchanged external maps, a missing result and independent mutations
of parity and CIP.

## Replay

[GrantAlkenes](../validation/differential/GrantAlkenes.java) reads
only the source string and row ID. Use a fresh parser with seed 19 and
single-dot separation. Capture all eligible mapped acyclic CH=CH
observations after CIP helpers. Re-emit a mapped reaction and parse
it again. Repeat after exchanging every slash and backslash together.
All double-bond relations must survive, including those sharing a
direction mark. Compare both the bond parity and CIP value to the
prior prediction. The [comparison](../scripts/alkene_compare.py)
checks both outer map numbers as well.

All 27,368 comparisons per run passed on the pin, upstream and combined
proposals, each with and without assertions. The six outputs matched
each other and the previous captures byte for byte. These data say
nothing about ring double bonds, unmarked sites or ambiguous map
assignments.

Use the [same environments, grants file and jars](grant-stereo.md),
with a separate output root.

```bash
python3 scripts/test_grant_alkenes.py
for split in data repeat
do
  python3 scripts/grant_alkenes.py "$work/grants.tsv" "$ez/$split"
done
python3 scripts/alkene_capture.py "$ez" "$ez/out" "$pin" "$master" "$combined"
cmp "$ez/out/summary.json" reports/grant-alkenes.json
```
