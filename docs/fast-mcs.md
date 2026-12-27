# MCSFast on connected labeled graphs

`com.actelion.research.chem.mcs.MCSFast` is a separate implementation
from [MCS](common-substructure.md). No active in-tree caller was found.
The two share failure patterns but have different candidate and result
state. The inputs below have at least one edge. The target has at least
as many edges as the fragment. Each input is prepared for ring lookup.
The search marks the supplied fragment as a query. Do not reuse it
as an unchanged target.

## Three independent checks

- **mcs-005**. A CCO match in CCCO has score 2/3. The next comparison
  of CCC with NN has no common edge and returns null. The old two bonds
  are divided by the new two bonds and give 1. A fresh failed search
  instead raises a null pointer error on score access. The proposal
  invalidates the cached result on set and returns zero when absent,
  including before search. The test repeats successful and failed searches
  and checks the two result APIs separately.
- **mcs-006**. Pentan-1-amine and pentan-3-amine share a CCCCC path.
  The isomers have different degree sequences, so five shared bonds are
  impossible. A second maximal path CCCN has three bonds. Across 120
  bond orders, 24 return only the shorter path. The two possible copies
  of CCCN are the same labeled graph. Distinct embeddings are permitted.
  The correction keeps pending subsets because they may take a different
  branch. Only a largest-only request can stop one edge short of a
  previously rejected complete fragment. The current candidate is
  retained for a later enumeration.
- **mcs-007**. A full query such as `[C;R]C` cannot match propane.
  A one-edge fallback should not succeed on the same bond. The separate
  copy loop drops query features, charge, mass and mapping. Copying
  individual atoms and bonds preserves selection, delocalization policy
  and the original restrictions. Check four forbidden matches, including
  the non-ring bond query in cyclopropane, plus the successful transfer
  of a charged mapped nitrogen. This does not promise general stereo
  repair when a neighbour is lost.

Each of the eight patch combinations was compiled on the pin, release,
development snapshot and a combined build including the earlier MCS
proposals. In all 32 runs the six corrected methods failed only at the
expected unmatched proposals. Three Java examples were run separately
before and after each change and on the combined build. The first
comparison of enumeration sizes incorrectly assumed each graph
appeared once. The independent check compares sets of graph identities.

## Independent enumeration

[FastCensus](../validation/differential/FastCensus.java) takes three
five-vertex trees, a path, a branched tree and a star. Keep the first
atom carbon and vary the other four between C and N. Use all 48 × 48
ordered pairs, including relabelings. Enumerate every connected nonempty
edge subset. Represent each rooted subtree by its atom type and the
sorted words of its children in parentheses. The least word over all
possible roots is independent of input order. Intersect the two sets of
words. Remove any common word embedded in a strictly larger common
word. Compare the returned maximum size, graph membership, score and
complete set after a largest-only search. A score of zero is expected
on the 72 disjoint pairs.

```sh
java -Xmx384m -cp "$JAR" validation/differential/FastCensus.java original
```

Use `corrected` with all three proposals. The pin, 2026.12.2,
4a80692d and the cumulative parent all reproduced the original row.

| Correction | Size errors | Non-common results | Score errors | Incomplete sets |
|---|---:|---:|---:|---:|
| None | 1 | 0 | 73 | 35 |
| Score alone | 1 | 0 | 1 | 35 |
| Candidate growth alone | 0 | 0 | 72 | 0 |
| Feature copy alone | 1 | 0 | 73 | 35 |
| All three | 0 | 0 | 0 | 0 |

The search can become more expensive. A separate source copy counted
calls to set the partial query on SSSearcher. Largest-only work rose
from 16,391 to 17,426 partial candidates. With subsequent enumeration
the totals were 16,391 and 22,330 respectively. The per-pair maximum
rose from 12 to 16. These are operation counts on small trees. Larger
branched graphs can have exponentially many connected subsets. Fused
rings, disconnected queries, equivalence of stereochemical embeddings
and scalability need separate evaluation.
