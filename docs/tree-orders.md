# Acyclic bond order reconstruction

[Plan](tree-order-design.md) · [Eight builds](../reports/tree-orders.json)
· [Coordinated CO](metal-carbonyl.md)

## Inputs and interpretation

For a connected tree with all H explicit and fixed neutral valences,
the edge incident to a leaf must supply its remaining valence. Remove
the leaf, subtract that order at the adjacent vertex and repeat.
Induction on the number of vertices gives uniqueness. This determines
all 1,802 CCD development trees with no multiplicity supplied to the
solver. The separately checked CCD orders agree. The eligibility
filter already requires conventional valence, so this agreement is
also a check of data handling within that selection.

The first reader tried to parse missing coordinates as numbers.
All 16 presentations of 6DN, LYC, MAE and TTH and the eight explicit-H
presentations of CN are recorded as missing. CN has complete heavy
atom coordinates. All 28,760 remaining presentations are scored.
TreeOrders supplies only elements, coordinates and optionally single
bonds. The mode bits select inferred connectivity (1), explicit H
(2), reversed heavy numbering (4) and a rigid transform (8).
The reported failures include errors that can be ambiguous when
the hydrogen positions are omitted.

| Observation | Pin | Pooled fix |
|---|---:|---:|
| Exact connectivity, order and charge | 28,618 | 28,698 |
| Same connectivity with different order | 142 | 62 |
| Valence deficit with explicit H | 76 | 36 |
| Changes on renumbering, paired comparisons | 14 | 14 |
| Changes on inferring connectivity, paired comparisons | 14 | 14 |
| Changes on translation and rotation | 0 | 0 |

No usable frame raised an exception, changed connectivity or acquired
a charge. Frame counts are repeated measurements on the same structures.

## Missing reference length

HQX, IIV, IJR, ISK and IT8 have a terminal bromine next to a C≡C
bond. The double-bond reference for C–Br is missing. Both measured
distances enter the sum used for the linearity check, but only the
C–C length enters the reference sum. The roughly 1.29 Å reference
cannot balance a measured sum of about 3.07 Å, even at 180 degrees.

The proposed fallback uses an available single C–halogen reference.
A first attempt limited to a terminal halogen on carbon changed 49
longer C–C cases in the 144-frame sensitivity panel (23 at 1.34 Å,
18 at 1.45 Å, eight at 1.55 Å). It was rejected. The revised version
also requires carbon on the other side and an estimated fractional
order above 2.5 there. Only 24 frames with 1.20 Å bonds changed.
All four halogens were checked. Bent or elongated controls measure
sensitivity and do not establish physical stability.

All 80 presentations of the five entries are restored by the isolated
change. The pool gives the same result, as does the integrated build.
The CO correction alone leaves this panel unchanged. Both fixes
are in draft pdb-group-022 with two examples and separate controls.

## Unresolved observations

BOC loses a short C=O assignment. DH7 has three similar distances
and a different order pattern when hydrogen is omitted. Six other
records (7OT, A1EFU, A1L0S, CRT, I7D and PW6) show presentation
sensitivity. Their discrepancies are retained for investigation.
None was counted as an additional confirmed defect in this study.

## Replay

Use the comparison environment with the existing CCD development
reference. Supply a fresh scratch directory and the eight jars in
order. The integrated inputs use trees 0db83626 and 65b2ee70.

```sh
python scripts/test_ccd_orders.py
python scripts/ccd_orders.py "$reference" validation/differential "$scratch" \
  "$pin" "$parent" "$master" "$formyl" "$alkyne" "$pooled" \
  "$combinedBefore" "$combinedAfter"
```

A complete report is printed before exit 2 for unresolved observations.
The original parent was 4a80692d and upstream master was 46b34fc3.
The report includes hashes for each probe, jar, input and capture.
Both assertion modes must agree for each build.

The [follow-up](tree-followup.md) tests edge permutations and
geometry changes on all eight residual structures.
