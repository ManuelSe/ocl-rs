# Proper substructures in a list

[SubsumptionTest](../validation/java/src/test/java/SubsumptionTest.java)
covers ExtendedMoleculeFunctions.removeSubStructures. Run
`python3 scripts/project.py test-java`.

For a path of n carbon atoms the map i → i preserves every edge
when another atom is appended. The same map embeds a path in a
cycle with the same number of atoms. The former is a strict vertex
subset and the latter a strict edge subset. The panel varies chain
length from two to seven, query mode, both orders and five helper
levels up to CIP. Distinct bond orders, an unrelated nitrogen atom,
empty lists, repeated references and duplicate graphs are controls.
Surviving references and their relative order are checked directly.

The pin accepts only the shorter chain marked as a fragment and
prepared in advance. Fresh atom counts can both be zero. Preparing
helpers does not mark an ordinary molecule as a fragment. SSSearcher
rejects that query. A marked chain with as many atoms as its cycle
is skipped even with valid helpers. The examples at 2026.12.2 and
4a80692d return two entries each. With the proposal each leaves one.

Use working copies for helper preparation and mark ordinary queries
as fragments. Keep both entries if atom and bond counts agree. This
uses more memory. The two MCS callers already supply fragments and
their common use is less exposed than the public helper. The handling
of edge subsets is a proposed reading of the contract. Existing
query features, default search semantics and matching order matter.
The panel is limited to ordinary single-component examples.

A separate mutation test uses a nitrogen filter as a bias provider.
Inserting an atom into methanol produces five candidates. The one
nitrogen insertion gets four times the weight of the other four.
