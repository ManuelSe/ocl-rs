# Structure lookup callbacks and search state

[StructureLookupTest](../validation/java/src/test/java/StructureLookupTest.java)
exercises [StructureSearch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StructureSearch.java),
its data source and controller, and the lower-level graph matcher.
The reference is OpenChemLib 8b796f0e. Tests use synthetic structures
and parameterless JUnit methods.

## Eligibility and identity

The source provides precomputed IDCodes, descriptors and keys for each
structure and its designated largest fragment. OpenChemLib supplies
the stored representations. Chemical relationships and row memberships
are specified separately. The tests check lookup semantics and cannot
independently certify the underlying canonicalization or fingerprint.
The queries are acetaldehyde and one enantiomer of a carbon with four
distinct halogens. Rows are numbered from zero.

| Row content | Strict | No stereo | Tautomer | Tautomer without stereo | Backbone |
| --- | --- | --- | --- | --- | --- |
| 0 · no structures | – | – | – | – | – |
| 1 · missing ID and keys | – | – | – | – | – |
| 2 · ethylamine, acetaldehyde twice | yes | yes | yes | yes | yes |
| 3 · vinyl alcohol | – | – | yes | yes | yes |
| 4 · ethanol | – | – | – | – | yes |
| 5 · queried enantiomer | yes | yes | yes | yes | yes |
| 6 · mirror image | – | yes | – | yes | yes |
| 7 · ethylamine | – | – | – | – | – |

Vinyl alcohol is the enol of acetaldehyde. Ethanol has the same heavy
atom connectivity after unsaturation is removed. Ethylamine replaces
oxygen by nitrogen. Stereo-free modes merge the enantiomers. The second
acetaldehyde in row 2 must never be fetched after the first hits.
Only the selected key channel is read. The source returns null for
an unavailable IDCode and the documented −1 sentinel for missing keys.
The largest-fragment checks repeat all five modes on a disconnected
ethanol and hydrazine query with a unique largest component.

A rejected search and a missing query stop before filtering. Reusing
the search after enabling the source checks that all row indices reach
the controller exactly once. Rejected rows have no structure reads.
The time limit is set and reset to zero before starting. No elapsed-time
boundary is asserted. Worker callbacks are recorded in concurrent queues
and assertions run after the search returns. Only result membership,
multiplicity and within-row short circuiting are prescribed.

## Substructure behavior

The specification excludes substructure searches from largest-fragment
selection. A disconnected CO group on the smaller component remains
searchable. Single-match mode excludes the two disjoint CO groups in
`CO.CCO`. Overlapping occurrences are outside this control.

Direct feature setup with the mass flag rejects carbon-13 for an unlabeled
carbon query. Changing the target to acetic acid and replacing the CO query
by C=O tests element and bond predicates separately. The search is stopped
from the first atom comparison without a timing race. A stop request between
runs must also leave the next run free to return the three C–O edges in
`COCCO`. See [search execution](search-execution.md) for the other
concurrency and status cases.

## search-009 · Generated similarity descriptors

With FragFp at threshold 1, ethanol matches the largest component of
`CCO.NN`. Its whole-mixture fingerprint differs. The query uses the
public option to omit descriptors. The source has a valid descriptor
column in this reproduction.

| Mode | Query fingerprint | Pin | Proposal |
| --- | --- | ---: | ---: |
| Largest fragment | supplied ethanol | 1 | 1 |
| Largest fragment | calculated | 0 | 1 |
| Whole mixture | calculated | 0 | 0 |

The pin computes every descriptor from the complete query if even one
entry is missing. A recording handler sees both full structures for
`CCO.NN` and `CCN.O` when the first fingerprint was already supplied.
The proposal retains the supplied entry and computes only the second,
using ethylamine. The calculation follows fragment selection and charge
normalization in the strict query path. Controls include reversed fragment
order, a chlorine component and sodium ethoxide.

The related column case has weaker evidence. The
[interface](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StructureSearchDataSource.java)
documents −1 from `getDescriptorColumn` for on-demand calculation.
It also requires a support check before scanning and does not explicitly
assign responsibility for computing a missing descriptor. The other
in-tree consumer, `BitSetTree`, forwards the column to the source.
No production implementation of the interface was found in the pin.

The proposal keeps the source callback first, including for column −1.
Only if that column is missing and the returned descriptor is null is
the requested IDCode fetched. The source is responsible for returning
the requested fragment. A thread-safe handler copy computes the row
descriptor once for all queries. Null IDCodes and missing values in an
existing column are skipped. A source that cannot handle the request can
still decline it before any row callbacks. Generating fingerprints costs
additional work and can add hits. The combined proposal is pending review.

## Verification

Run JUnit Platform Console under Java 21 with `-ea -Djava.awt.headless=true`,
the compiled tests and the target library on the classpath, and
`execute --select-class StructureLookupTest`.

All eight characterizations passed on the pin, 2026.12.2, 4a80692d and
the prior combined tree e2f268c4. Only `generatedDescriptors` failed the
corrected expectations on the pin, parent and prior combined build.
Both patched overlays passed all eight corrected tests. Additional runs
with one and four active processors passed on the pin and the patched
combined build. All 12 tests from SearchExecutionTest and
ReactionSearchBoundaryTest passed on the pin and the isolated patch.

The Java 8 example printed 1 and 0 on the parent and 1 twice with the fix.
A separate phenol and chloroethane probe checked eight combinations of
query fingerprint availability, column availability and fragment mode.
Three returned the identical row on the pin and all eight did after
the change. Eight deliberate expectation changes failed all eight tests,
covering row count, mirror selection, filtering, column name, computed
fingerprint result, single-match mode, mass and resumed count.
The focused Evidence scan resolved 40 public call targets including
17 previously unmapped calls. Full-suite integration remains separate.
