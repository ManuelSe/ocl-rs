# Substitution counts in molfile queries

[MolSubstitutionAuditTest](../validation/java/src/test/java/MolSubstitutionAuditTest.java)
runs under `python3 scripts/project.py test-java`. The
[V2000 properties](https://mdli.com/downloads/literature/ctfile.pdf#page=19)
and [V3000 fields](https://mdli.com/downloads/literature/ctfile.pdf#page=82)
encode substitution counts. [ChemAxon's query table](https://docs.chemaxon.com/lts-neon/jchem-base_query-features.html)
distinguishes exact counts through five and the lower bound of six.

## io-006

For C–O with SUBST=1 on carbon, methanol must match. The carbon in
ethanol that touches oxygen already has two non-hydrogen neighbours.
The V3000 reader compares the requested count with zero during atom
input, before bonds exist. It consequently requires another neighbour
and gives the opposite answers. V2000 already has the bonds but ignores
equality. The pin's unchanged carbon query can match both when explicitly
selected for search.

The proposed correction defers positive counts until the V3000 bond
block or the V2000 property records have been read. This avoids dependence
on M ISO order. A sparse map keyed by the internal atom index is allocated
only for positive counts and reset on each parse. Application stays inside
the parser's exception handling. The query remains a fragment even if a
six-neighbour lower bound needs no additional bit. The neighbour count
excludes plain hydrogen and zero-order bonds, including D and charged
hydrogen as neighbours under OCL conventions.

## Scope and checks

Hand-written tables vary carbon degree one to four, atom and bond
direction, sparse file identifiers and seven helper settings. Targets
use nested sets of O, F, Cl and Br. Full carbon valence removes redundant
flags during helper preparation. Other cases cover simultaneous constraints,
bond multiplicity, PF5, SF6, explicit hydrogen, D, hydride, a metal-ligand
bond and reordered isotope records. Positive equality is checked before
any manual fragment selection. Unconstrained structures must be explicitly
enabled for searching. Both writers and repeated use of one reader are
exercised.

The existing approximation for counts above the drawn degree is retained.
OCL requires additional neighbours here and does not enforce a general
exact count. The writers use degree plus one for that flag and V2000 −2
or V3000 −1 for no more neighbours. Negative conventions are unchanged.
No claim is made about contradictory counts, unusual hydrogen bonding,
or exact reproduction of arbitrary external queries.

The observation tests passed twice on 8b796f0e and once on 4a80692d.
Set PIN to false in a temporary copy to test the correction. Compile
MolfileParser with `javac --release 8` and place it ahead of the jar.
All six corrected tests passed on both builds. The extracted example
changed from false/true to true/false. With io-004 and io-005 applied
as well, all 16 tests across these queries, MolQueryAuditTest and the
appropriate IoAuditTest expectations passed on both builds.
