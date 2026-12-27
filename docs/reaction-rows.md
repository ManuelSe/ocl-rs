# Reaction search over synthetic rows

[ReactionRowsTest](../validation/java/src/test/java/ReactionRowsTest.java)
uses a small in-memory
[ReactionSearchDataSource](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/ReactionSearchDataSource.java)
to exercise [ReactionSearch](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/ReactionSearch.java).
Run `python3 scripts/project.py test-java` after central registration.
See `SearchExecutionTest` for status, progress and
limits and [subreaction search](subreaction.md) for mapped embeddings.

## Row expectations

* Sort results by row before checking equality. The same row may match
  several queries but should appear once. Two different rows with the
  same chemistry must both appear. Extra high bits on the mode leave
  the masked search type unchanged.
* The two similarity cutoffs must be met by one query. Synthetic
  16-word descriptors place center bits at word 7 and periphery bits
  at word 8. For (3,15) against (1,7), bit intersection over union gives
  1/2 and 3/4. Each inclusive cutoff accepts equality and rejects the
  same row at the next representable float. A row with the first
  query's center and the second query's periphery fails the joint test.
  Empty and null row descriptors yield no hit at positive thresholds.
* Use oxidation and its reverse to check generated descriptors, a mix of
  supplied and missing query descriptors and recomputation after clearing.
  Subreaction searches use independently supplied reactant and product
  fingerprints, both supplied, neither supplied and absent row indexes.
  The positive target must preserve mapped carbon and oxygen.
* Retron queries use encoded molecules with the fragment flag set.
  A new carbonyl contributes a hit only when there are more separated
  occurrences on the product side. Check formation, loss, unchanged
  counts, repeated components, partial maps and mixed query types.
  Plain molecule ID codes without the fragment flag are outside these
  expectations. The underlying graph matcher requires a fragment.
* The source can change between calls. Unsupported searches and missing
  queries return null. A completed search without hits returns an empty
  array. A stop before scanning prevents row callbacks. An atomic
  admission counter allows one row before cancellation. Any one of four
  matching rows may be returned. The next call with cancellation still
  active returns no rows. No scheduling delay is assumed.

## Findings pending review

All three reproduce on pin 8b796f0e, release 2026.12.2 (fca222ea) and
snapshot 4a80692d. The tracked PIN assertions describe the observations.
A separate copy checks the proposed outcomes.

* **rxsearch-001** (`bareExact`). A valid code from
  `INCLUDE_RXN_CODE_ONLY` has no metadata separator. The key remains
  zero, missing the identical row and accepting a synthetic zero key.
  Use the end of the string as the boundary for this case. Strict
  comparison keeps its existing treatment of space-separated tokens.
  The examples cover one participant per side for strict identity.
* **rxsearch-002** (`stereoFreeProducts`). A code with one participant
  per side contains both ID codes separated by `!`. Parsing that token
  as one molecule drops the product. Two queries with different products
  both select a row keyed solely by the reactant. Full reaction keys
  miss on the pin. A bare query also skips the original calculation.
* **rxsearch-003** (`missingScreens`). A missing product index suppresses
  a new carbonyl. With only the reactant index absent an unchanged
  carbonyl is accepted. Skip the missing screen and compare actual
  occurrences from the row code. The four combinations of optional
  fingerprints should agree when the reaction itself is available.

### Proposed no-stereo key and migration

**Existing no-stereo keys must be regenerated before using the proposed
change.** The data source API supplies a long value but gives no formula
for a whole reaction. The proposed public helper
`ReactionSearch.getNoStereoHash(String)` is shared by the query side
and row providers. It decodes participants without coordinates, mapping
or catalysts, uses `Canonizer.NEGLECT_ANY_STEREO_INFORMATION`, sorts
each side in the encoder's descending order and hashes the whole code
including the side boundary. Duplicate participants remain present.
Null, empty and missing-delimiter inputs that decode to no reaction
produce an IllegalArgumentException. The helper assumes valid ID codes.

For an independent expected key use a separately drawn stereo-free
reaction with no atom maps. Compare its ordinary canonical code against
the proposed normalization of both enantiomers and both E/Z variants,
also reversing and reordering participants. A tied ordering of identical
participants produces the same code because the duplicate strings agree.
The strict algorithm and its row keys are unchanged by this proposal.

## Verification

* For each build, JUnit Console ran 13 tests under both expectation sets
  against the unchanged build, three isolated changes and their combination.
  All 30 suites had the exact expected outcomes. The proposed assertions
  had 3, 2 and 0 failing tests respectively. Reverse patch order gave
  identical sources. All 27 draft example runs matched the stated outputs
  after compilation with `javac --release 8`.
* The 13 proposed tests also passed on all builds with the reaction parts
  of search-002 through search-007 applied in either patch grouping order
  (identical sources). On the jointly corrected pin, 29 prior search
  and subreaction tests passed. Original and jointly corrected expectations
  passed with 1, 2, 8 and 16 active processors on the pin.
* Separate direct helper checks covered 432 variants per build, both
  individually patched and combined. Three choices each for a tetrahedral
  center and a double bond, two directions, two multiplicities, four
  participant orders and three encoding modes were compared. Three
  invalid code controls were also checked.
* Focused JaCoCo 0.8.13 on the pin covered 174/178 lines and 100/110
  branches in ReactionSearch, 86/94 and 67/80 in SearchThread and 26/26
  and 13/14 in descriptor workers. Elapsed-time ordering, simultaneous
  reuse, invalid duplicate maps and external row stores remain unverified.
* Local `python3 scripts/project.py verify` passed with temporary inventory
  registration and regenerated review inputs after correcting a local
  documentation link. The Rust gate remains closed.
