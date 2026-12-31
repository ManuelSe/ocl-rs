# Native reaction encoding on patent graphs

## Scope

The [methine](grant-stereo.md) and [alkene](grant-alkenes.md) panels
overlap in 293 records. Use the union by source row. The 23,625
development reactions have 61,342 reactants, 18,570 agents and
23,625 products. Preserve all 103,537 participants including those
without maps. The same limits on product grouping and text-mined
assignments apply. This is a graph transport test. The two original
panels separately test stereo. Keep the source and individual traces
local.

Before Java, the [selector](../scripts/grant_graphs.py) produces
ordered adjacency lists from both bound cohorts. Each atom is labelled
by map, element, charge and mass number. The grammar has no isotopes,
so only the zero default is tested. There are 1,862,071 atoms,
1,504,112 mapped and 7,316 charged, with 1,932,215 typed edges.
[Independent parsing](../scripts/grant_graph_review.py) in RDKit
2025.09.3 without sanitization matched every tuple and edge.

## What was compared

The [Java probe](../validation/differential/GrantGraphs.java) sets
the parser seed to 19, uses a single dot as a separator and observes
each role at four stages. The [report](../reports/grant-graphs.json)
keys have stage, role and outcome in that order. Roles 0, 1 and 2
are reactants, agents and products.

| Stage | Operation | Participant order |
|---|---|---|
| 0 | Parse the source | Fixed |
| 1 | Encode with INCLUDE_ALL and decode | Permutations allowed within each role |
| 2 | Add RETAIN_REACTANT_AND_PRODUCT_ORDER and decode | Fixed |
| 3 | Inspect the source again | Fixed, also check raw equality with stage 0 |

The [comparator](../scripts/grant_topology.py) searches for a
bijection respecting labels, degree and every adjacency. Shared
neighbourhood colours reduce the search. A colour match alone cannot
establish equality. First require exact bond orders. Next test whether
triple bonds and the multiset of orders at each atom are preserved.
In this case changed single and double edges balance at each node and
can be decomposed into alternating closed walks. This condition alone
would allow shifts in nonaromatic rings.

The [aromatic audit](../scripts/grant_aromatic.py) repeats the
matching independently for every affected role. Use sanitization on
the original input for aromaticity perception. Encode each unique
atom label with its incident orders as a temporary isotope on a carbon
vertex. This is a graph matching key. No chemistry is perceived on
these artificial vertices. Allow order 1 or 2 only at single or double
edges perceived as aromatic in the source. Require equal atom and edge
counts before substructure matching. Solve the assignment of whole
participants without replacement. Keep catalyst order fixed in this
audit even in stage 1.

## Results

Each build and assertion setting yielded 283,500 role comparisons.
All 70,875 direct comparisons matched exactly. No source changed
on export in the observed fields. Each decode mode gave the same
breakdown.

| Role | Exact order on all bonds | Aromatic shift needed |
|---|---:|---:|
| Reactants | 6,817 | 16,808 |
| Agents | 23,602 | 23 |
| Products | 7,106 | 16,519 |

All 66,700 shifted roles across both modes had an aromatic assignment
on the [pin](../reports/grant-aromatic-pin.json) and
[combined proposals](../reports/grant-aromatic-combined.json).
Master gave identical bytes to the pin. A [raw comparison](../reports/grant-graph-review.json)
found five records with differences between builds. In all 16 differing
role observations exactly one single bond had its endpoints reversed.
The probe omits bond directions, hydrogen counts and coordinates.
This result alone cannot establish stereo or drawing equivalence.
See the [hydrogen check](grant-hydrogens.md) for a separate test.

The test suite includes exhaustive comparisons to small permutation
oracles, distinct graphs with identical degrees, repeated components,
label mutations and order reversals. Negative controls caught an
ordered comparison accepting a swap during development. An independent
agent review also found a missing size check when the aromatic audit
was used alone. Both were corrected before the final repetitions. A
larger target, stale input digest, missing and duplicate rows, unknown
ID, altered bond and shifts around four- and eight-membered rings are
rejected. The agent review did not certify the scientific gate.

## Reproduction

Reuse the two data folders, environment and three libraries from the
original panels. Use Gson 2.11.0. For both full repetitions choose an
empty output directory. The build hashes in the report identify the
exact jars used, including the combined build from before the later
sampling and closest-pair changes.

```bash
python3 scripts/test_grant_topology.py
python3 scripts/test_grant_aromatic.py
for split in data repeat
do
  python3 scripts/grant_graphs.py "$work/data" "$ez/data" "$graphs/$split"
done
for n in 1 2
do
  out="$graphs/check$n"
  python3 scripts/grant_native.py "$graphs" "$out" "$gson" "$pin" "$master" "$combined"
  cmp "$out/summary.json" reports/grant-graphs.json
  python3 scripts/grant_graph_review.py "$graphs/data" "$out" >"$out/review.json"
  cmp "$out/review.json" reports/grant-graph-review.json
  for b in pin combined
  do
    python3 scripts/grant_aromatic.py "$graphs/data" "$out/$b-ea.jsonl" \
      "$out/$b-diff.tsv" "$out/$b-shift.tsv" "$out/summary.json" "$b" >"$out/$b-shift.json"
    cmp "$out/$b-shift.json" "reports/grant-aromatic-$b.json"
  done
done
```
