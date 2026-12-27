# MCS reaction mapping and chemical identity

[MCSReactionMappingTest](../validation/java/src/test/java/MCSReactionMappingTest.java)
checks the legacy
[MCSReactionMapper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/MCSReactionMapper.java)
through its public methods and `IReactionMapper`. The active editor uses
the [rule-enhanced mapper](../validation/java/src/test/java/ReactionMappingTest.java).
Only the commented `autoMapReactionOld` in
[GenericEditorArea](../upstream/openchemlib/src/main/java/com/actelion/research/gui/editor/GenericEditorArea.java#L2221)
calls the MCS mapper. It reads the original molecules after success and
handles a null result on failure. The interface gives no stronger contract.

## Independent expectations

- For the 36 C/N/O paths of two or three atoms, all 1,296 ordered pairs
  are small enough to check as strings. A common bonded path is a shared
  substring of length at least two, allowing reversal. After a first match
  at most one atom remains per side. The tests check the maximum length,
  adjacency, elements and paired, unique, positive automatic map numbers.
  Unmatched atoms stay unnumbered on fresh input. No particular automorphism
  is required. In ethanol to acetaldehyde only the C–C bond is shared.
- For CO, CCN and FCCl the whole components can be paired uniquely with
  OC, NCC and ClCF. All 36 arrangements check all eight atom pairs. The
  [largest-pair test](../validation/java/src/test/java/PublicSignatureTest.java)
  covers the helper's selection of the first result.
- For `F[C@H](Cl)Br` the priority order Br, Cl, F, H switches the first
  and third written neighbours, giving R. Reversing F and Br in the
  product preserves R only if the SMILES hand also changes. Distinguishable
  ligands must still be paired when configuration changes. The same
  distinction is checked for E and Z in F–C=C–Cl with reversed endpoints.
  These tests require preservation of the two drawings. They do not assume
  configuration always stays the same during a reaction.
- Every pair of the six atom orders of C–O–H and C–O–D is checked from
  fresh input. Plain H is outside the mapped atom prefix and remains a
  vertex. D is distinguished by mass and receives a map. Plain H already
  carrying a manual label is also tested.

## mcsmap-001 under local review

The pin has six observable failures on these paths.

| Method | Observation | Corrected expectation |
| --- | --- | --- |
| `defaultSearcher` | CO to OC returns null after a caught null dereference, both via `matchReaction` and explicit null searcher | Return the input with both pairs assigned |
| `explicitHydrogen` | All 36 ordinary H orders lose the product H | Retain the three atoms on each side |
| `queryState` | Atom constraints disappear even with no common bond | Keep fragment state, lists, atom and bond constraints until explicitly reset |
| `valence` | The valence override on the first atom of `[C]C` changes from 1 to the default | Keep the override |
| `rejectedProduct` | With `C=C` and benzene, null is returned and both carbons are left as element 105. Earlier matches can also leave element 106 in products | Return null with all original structures and labels intact |
| `repeatedPair` | A matcher using the historical editor's artificial masses 513 and 514 maps the same pair repeatedly | Stop on reuse and retain the first assignment |

The [MCS constructor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mcs/MCS.java)
creates a default searcher locally. The subsequent fragment searches
still receive null. Supplying a searcher exposes the other failures.
MCS accepts an ordinary double bond against a delocalized bond when
checking a whole fragment. The mapper retries with the default mode,
which rejects the ethene match in benzene. The proposed change leaves
those search modes and the null result intact.

Marking atoms for exclusion sets atom lists and turns molecules into
queries. Subsequent helper preparation can consume explicit H. Setting
an atomic number clears valence overrides. Resetting fragment state
clears original query features. The fix keeps those edits on working
copies and records assignments separately, using the hydrogen index
maps to transfer them back. This costs an extra copy per participant
and the supplied searcher sees those copies. Ordinary neighbour
preparation can move H to the tail and keeps cold copies usable with
`isMapped()`. Queries are spared that last preparation to avoid consuming
H. A repeated or unusable match ends the greedy search. No claim of an
optimal assignment for arbitrary custom searchers is made.

## Compatibility limits

- The historical fake masses are a matcher convention, unrelated to
  physical isotopes. A deterministic test guard stops the third assignment
  attempt. The first two assignments on the pin already demonstrate reuse.
- With the default searcher a mass on the fragment constrains the target.
  A natural-abundance CO query accepts carbon-13 methanol, whereas the
  reverse direction yields no common bond. A strict mass callback rejects
  the forward direction too. Carbon-13 ethane checks the reversed labelled position.
- Existing labels on matched atoms are replaced and unmatched labels
  remain. The old editor clears labels first. Direct callers can still
  get duplicates. In ethanol to acetaldehyde, prelabelling both oxygen
  atoms 1 gives labels 1, 2, 1 on each side. This policy is separate
  from the marker fix. The [maximum cache](reaction-state.md) and
  [cold atom counts](mapping-readiness.md) are also separate issues.
- No guarantee is inferred for conflicting manual assignments, exclusion
  queries, arbitrary tie breaking, aliasing participants or concurrency.
  `removeMapping` clears reactant and product maps and leaves catalysts.
  `resetFragments` resets participant flags. The palette is global and
  checked as a cycle, independently of its starting point. Mapper output
  is captured under JUnit resource locks.

## Verification

Run offline Maven with `-Dtest=MCSReactionMappingTest,CommonSubstructureTest`
and the absolute pin jar. All 25 methods passed. The 16 mapper checks
also passed on direct pin replay, 2026.12.2, snapshot 4a80692d and the
local combined build. On each build the isolated change distinguishes
exactly the six methods above and the corrected suite passes. The Java
8 example prints `false 3` and `true 2` on each unchanged build, then
`true 3` twice after correction, excluding the mapper's diagnostics.

An additional local differential check compared the 1,296 short path
pairs and 250 shuffled four-component reactions (Java Random seed
2828). Map vectors were identical for the original supplied searcher,
the corrected supplied searcher and the corrected convenience method.
The mapper and adjacent mapping, state and MCS tests passed 55 checks on
both the pin and its isolated correction. No accepted observations were edited.
