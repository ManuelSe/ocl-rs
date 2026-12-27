# Lowest free valence for atom lists

`AtomListValenceTest` follows the contract of
`ExtendedMolecule.getLowestFreeValence(int)`. After preparing at least
`cHelperNeighbours`, subtract the occupied valence from the lowest allowed
valence that accommodates the existing bonds. Include charge and radical
corrections and ignore implicit H. An inclusion list takes the greatest
remaining capacity across its candidates.

## Independent expectations

Each single bond to F consumes one unit. Neutral C, N, O and F then have
3, 2, 1 and 0 units available. All six pairs are tested with each of the
four underlying elements. The sorted three-argument list setter and the
sorting two-argument setter receive opposite input orders. Tests repeat
after helper preparation and copying. For N/O lists a unit of positive
charge adds one slot, a negative charge or a doublet removes one. For
P/S, allowed valences 3/5 and 2/4/6 give joint capacities 2, 1, 1 and 1
at occupancies 1 through 4. Explicit overrides and list removal are
separate controls.

Exclusion lists carry the `cAtomQFAny` bit. Their entries are excluded
elements. The existing result combines the drawn element's valence table
with corrections for the listed elements. Only compatibility is asserted
here. No calculation over an implied complement is proposed.

## moledit-004

An N/O list on the carbon in CF reports 3, while the same list on O in OF
reports 1. Both should give 2. Commit `453e0349` introduced the candidate
loop. The candidate controls the electron correction but the drawn element
still supplies the allowed valences. The isolated proposal uses each
candidate for both. The pinned observations are kept in `inclusionLists`,
`candidateCharge` and `nextValence`. All three fail with the independent
expectations on unchanged 2026.12.1, 2026.12.2 and 2026.12.3-SNAPSHOT.
With the isolated correction all nine tests pass on the pin and snapshot.
The combined snapshot with the canonical, racemate and graph construction
changes passes 38 tests across five classes.

## Compatibility checks and limits

The initial candidate changed 11 free-valence tie-breaking IDs and caused
223 new decode and re-encode differences in aromatic query stress tests.
The revised candidate retains the drawn valence convention explicitly
for `AromaticityResolver`, `Canonizer` and `SARScaffoldGroup`. The last
caller lives in a subpackage, so `getLowestFreeValenceForStructure(int)`
is a new public compatibility method. The public query result and the
structural calculation can intentionally differ.

A local comparison on the pin and snapshot used 25 structures, ten lists
and single, paired or all positions. The 4,340 queries included 1,007
inclusions admitting the original elements, 2,260 arbitrary carbon
placeholders, including chemically implausible stress inputs, and 1,073
exclusions. Public valence totals changed in 184, 994 and zero cases
respectively. No ordinary ID, tie-breaking ID, re-encoded ID, search result
against the original molecule or SAR exit count changed. These comparisons
check compatibility independently of the chemical expectations above.

SAR assigns vectors before matching the targets. The lowest allowed
valence cannot bound all matches. An uncharged N/O query attached to F
can match both `F[N+](C)(Cl)O` and `F[N+](C)(Cl)N`. Reducing three vectors
to two loses the varying group. Keeping the larger of old and new counts
also exposes existing order sensitivity for equivalent branches.
The final proposal therefore leaves SAR unchanged. All 552 local
target-pair analyses per build retained the same hit counts, scaffold
SMILES, vector and R-group counts. The tests include empty exits, repeated
substituents, reordered branches and expanded-valence matches.

Two observed SAR limitations remain outside this correction. For a C/O
query attached to F drawn over O, only one exit is allocated and the
Br/I difference between `FC(Cl)Br` and `FC(Cl)I` is missed. For a C/N
query attached to F drawn over C, `FC(Cl)(Cl)Br` and `BrC(Cl)(Cl)F` give
two varying groups despite equal connectivity. Assignment of chemically
equivalent positions across reordered inputs needs separate review.
