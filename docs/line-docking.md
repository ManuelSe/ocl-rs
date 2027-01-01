# How far did the line-search change move a docked pose?

The [line-search repair](line-recovery.md) can alter later search
steps. The [paired protocol](line-docking-plan.md) retains the original
[3PTB preparation and scoring choices](redocking-protocol.md). This is
a development example on one complex. A smaller distance on this
example cannot establish better performance on other systems.

## Comparison

The original parent 4a80692d and isolated repair ded0dbbd differ by
the same two lines as the combined trees at 70e8a8858 and e5554acad.
The two diffs were compared byte for byte. Each pair uses 32 matching
settings. A fresh JVM is used for each repetition, twice per assertion
mode. All 512 searches returned four poses each. There were no preparation
failures, receptor changes within pairs or differences among repetitions.
The [second assignment reader](../scripts/redock_audit.py) checked
all 2,048 pose records by exhaustive assignment. The largest absolute
distance discrepancy was 4.45e−16 Å rounded up.

The table compares the first-ranked pose with the reference after
allowing nitrogen exchange in the protonated form. Treat distances
within 1e−12 Å as equal. Raw changes refer to the entire output, so
they can occur even when the top distance does not change.

| Context | Scoring | Steps | Raw changed | Closer | Farther | Same |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Isolated | ChemPLP | 0 | 8 | 2 | 6 | 0 |
| Isolated | ChemPLP | 12 | 8 | 4 | 4 | 0 |
| Isolated | IdoScore | 0 | 8 | 1 | 4 | 3 |
| Isolated | IdoScore | 12 | 8 | 4 | 4 | 0 |
| Combined | ChemPLP | 0 | 8 | 1 | 4 | 3 |
| Combined | ChemPLP | 12 | 8 | 2 | 6 | 0 |
| Combined | IdoScore | 0 | 6 | 6 | 0 | 2 |
| Combined | IdoScore | 12 | 7 | 6 | 0 | 2 |

With the isolated repair the first distance changed by −0.711 to
+0.851 Å. In the combined build the range was −0.163 to +0.135 Å.
The closest pose among all four changed by −0.091 to +0.258 Å and
−0.163 to +0.077 Å respectively. Every first pose stayed within
2 Å even with nitrogen indices fixed. No affinity or significance
claim follows from these related settings. Each score and distance
is preserved in the [comparison](../reports/line-docking.json).
The two prior trajectory failures remain open.

## Repeat

Use the archived PDB and CIF files described in the original protocol.
The capture checks the four jar hashes before starting. Supply a new
local directory for raw output. Repeat both readers to verify
byte-identical summaries.

```sh
python3 scripts/test_line_dock_compare.py
python3 scripts/line_dock_capture.py "$archive" "$raw" "$gson" "$parent" "$fixed" "$before" "$after" --workers 4
python3 scripts/line_dock_compare.py "$archive" "$raw" >"$work/line-docking.json"
python3 scripts/redock_audit.py "$archive" "$raw" "$work/line-docking.json" >"$work/line-docking-audit.json"
cmp "$work/line-docking.json" reports/line-docking.json
cmp "$work/line-docking-audit.json" reports/line-docking-audit.json
```
