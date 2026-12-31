# Written hydrogens on mapped patent atoms

Use the [native graph cohort](grant-graphs.md). Split reactants and
products into individual molecules. Keep every component with at
least one atom map. The 43,024 reactants and 23,625 products include
276 single-atom participants. Exclude 18,318 unmapped reactants
and all agents. The [expectations](../scripts/grant_hydrogens.py)
use the written H count at each mapped bracket token. Missing H means
zero, bare H means one. Check the tokens independently with unsanitized
RDKit using the explicit H field. Neither method infers the count from
a valence table. The map number is unique within the participant.

| Written H count | Mapped atoms |
|---:|---:|
| 0 | 625,931 |
| 1 | 527,118 |
| 2 | 230,036 |
| 3 | 121,026 |
| 4 | 1 |

## Operations

The [probe](../validation/differential/GrantHydrogens.java) reads the
participant with the default parser and seed 19. Compare three states.

1. After parsing, require all written H at mapped atoms to be implicit.
2. Use HydrogenHandler.addImplicitHydrogens to materialize the H atoms.
   Require zero implicit H, the written number explicitly bonded and
   the original total.
3. Call removeExplicitHydrogens with the flag for valid 2D coordinates.
   Require the original counts and no remaining H neighbours.

In each state, collect the counts after requesting neighbours and
again after requesting CIP helpers on the same molecule. The first
call may reuse higher helpers prepared internally. Independently walk
the bonds to count hydrogen neighbours. Each must be neutral,
unlabelled by mass, bonded once and attached by a single bond. The
[comparator](../scripts/grant_h_compare.py) checks every mapped tuple
and catches a transfer that preserves the overall count.

The [captures](../reports/grant-hydrogens.json) agreed on all
1,504,112 maps representing 1,350,272 written hydrogens. Each run
made 9,024,672 comparisons. The six traces for three builds with
assertions enabled and disabled were identical. Repeated preparation
and capture reproduced the same digests. This does not validate
coordinates, geometric stereo, hydrogen isotopes or unmapped atoms.
In particular, these inputs do not contain separate H atom tokens.

## Replay

Use the [graph study](grant-graphs.md) inputs and the same four jars.

```bash
python3 scripts/test_grant_hydrogens.py
for split in data repeat
do
  python3 scripts/grant_hydrogens.py "$graphs/data/inputs.tsv" "$hydrogens/$split"
done
for n in 1 2
do
  out="$hydrogens/check$n"
  python3 scripts/grant_h_capture.py "$hydrogens" "$out" "$gson" "$pin" "$master" "$combined"
  cmp "$out/summary.json" reports/grant-hydrogens.json
done
```
