# Eight residual bond order assignments

[Original comparison](tree-orders.md) · [Follow-up plan](tree-followup-design.md)
· [Observations](../reports/tree-followup.json) · [Diagnostic](../reports/tree-priority.json)

The study used 1,074 inputs and four presentations of each. Both
assertion modes and all four builds agreed. Two runs gave identical
reports. This is a selected follow-up on eight difficult structures,
so the resulting proportions cannot estimate performance on other
inputs.

## Edge order

Each value counts exact matches out of 128 bond shuffles with the
original heavy indexing. Reversing the heavy indexing gave the same
counts. Connectivity is supplied as single bonds throughout.

| CCD | Heavy only | Explicit H | Distinct outputs with H |
|---|---:|---:|---:|
| 7OT | 111 | 110 | 2 |
| A1EFU | 44 | 60 | 5 |
| A1L0S | 121 | 121 | 2 |
| BOC | 0 | 0 | 1 |
| CRT | 100 | 101 | 5 |
| DH7 | 0 | 128 | 1 |
| I7D | 81 | 76 | 6 |
| PW6 | 37 | 39 | 10 |

The source explicitly visits unassigned non-aromatic bonds in random
order. The seed is fixed, but priorities are drawn by bond index.
Changing insertion order can therefore change the visitation order
of a physical bond. The control uses a temporary copy of the pinned
class in a separate single-threaded JVM. Within each round it assigns
the same sequence of priorities to edges sorted by source endpoints.
It also uses that ordering for ties. Source indices are supplied by
the diagnostic driver. They are unavailable as stable identifiers
for an arbitrary molecule.

All 32 combinations of structure, numbering and hydrogen option
gave one distinct output each under that control. On the original
path, 24 combinations produced multiple outputs. CRT matched none
of the 128 permutations with aligned priorities. This establishes
sensitivity to the processing order. Choosing one fixed order
does not guarantee correct bond perception. No general sorting
change is proposed.

## Coordinates

Ten selected C=C lengths were varied by ±0.02 and ±0.04 Å. In
each case one component after cutting the bond was translated
along the bond axis. All other lengths were checked within
1e−12 Å. Shortening by 0.04 Å recovered all four presentations
for 7OT, A1L0S and I7D. DH7 still required H in each length trial.

For BOC the original sum of the three O–C–O angles is 331.33°.
The 1.199 Å carbonyl length alone is misleading. Moving the central
carbon into the plane of its neighbours and restoring all three
original C–O distances gave the deposited orders in four of four
presentations. Setting all three angles to 120° while keeping the
distances also succeeded. These constructed coordinates illustrate
a conflict between the original distance and geometry cues.

## Reproduction

Run in the comparison environment. The last command hashes the
pinned source and compiles the instrumented version in a temporary
directory. Its result is kept separate from the Java observations.

```sh
python scripts/test_tree_followup.py
python scripts/tree_followup.py "$reference" validation/differential "$scratch" \
  "$pin" "$master" "$pooled" "$combinedAfter"
python scripts/tree_priority.py "$bondOrderCalculatorSource" validation/differential \
  "$reference" "$pin" "$scratch"
```
