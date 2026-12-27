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

The pin has six observable failures in selection and molecular state.
Four further checks below cover repeated mapping and preassigned labels.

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

## Mapping an already mapped reaction

`remapReordered` uses propane and ethane. After mapping, the propane labels
are 1, 2, 0. Swapping only the equivalent ends gives 0, 2, 1. This is still
a valid atom assignment. On a second call, the pin writes 1, 2, 1.
[Reaction.validateMapping](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/Reaction.java#L441)
explicitly rejects duplicate numbers on one side. The test validates
fresh copies to separate this check from the
[maximum map number cache](reaction-state.md). No manual assignments,
changes to molecular structure or custom matcher are needed.

- `chainRemapping` takes all transpositions on an n-carbon path, n from
  three to six, against a k-carbon path, k from two through n−1, in both
  directions. Among 210 cases, 74 yield duplicate maps. All 210 controls
  with explicit clearing pass. After correction all 210 match their cleared
  controls exactly.
- `clearVersusRetain` checks ethanol to acetaldehyde with the oxygen
  pair labelled 7 automatically or manually, with and without clearing.
  The corrected mapper clears automatic labels after a successful match.
  A veto preventing all matches leaves the existing labels untouched.
- `retainedManualNumbers` puts manual labels 1, 2, 3 or 27 on the oxygen
  pair. The pin reuses 1 or 2 on carbon atoms. The correction reserves
  retained labels on either side, including on separate participants.
  With 1, 2 and 4 reserved, the two new labels are 3 and 5.

The historical editor clears old labels before the call. Neither the
interface nor the implementation imposes this precondition on other
callers. The correction uses the same assignment table as the marker
fix to tell matched sites from unmatched ones before committing labels.
Clearing earlier would erase maps even on a rejected product match.

## Compatibility limits

- The historical fake masses are a matcher convention, unrelated to
  physical isotopes. A deterministic test guard stops the third assignment
  attempt. The first two assignments on the pin already demonstrate reuse.
- With the default searcher a mass on the fragment constrains the target.
  A natural-abundance CO query accepts carbon-13 methanol, whereas the
  reverse direction yields no common bond. A strict mass callback rejects
  the forward direction too. Carbon-13 ethane checks the reversed labelled position.
- Existing labels on matched atoms are replaced with automatic labels.
  A manual pair with just one endpoint in the new assignment may become
  one-sided. The fix does not turn manual maps into search constraints,
  repair invalid input labels or guarantee preservation of mixed
  manual/automatic pairs. Previously unmatched automatic labels are
  discarded even when they did not collide. The [maximum cache](reaction-state.md)
  and [cold atom counts](mapping-readiness.md) remain separate issues.
- No guarantee is inferred for conflicting manual assignments, exclusion
  queries, arbitrary tie breaking, aliasing participants or concurrency.
  `removeMapping` clears reactant and product maps and leaves catalysts.
  `resetFragments` resets participant flags. The palette is global and
  checked as a cycle, independently of its starting point. Mapper output
  is captured under JUnit resource locks.

## Verification

Run offline Maven with `-Dtest=MCSReactionMappingTest,CommonSubstructureTest`
and the absolute pin jar. All 29 methods passed. The 20 mapper checks
also passed on direct pin replay, 2026.12.2, snapshot 4a80692d and the
local combined build. On each build the isolated change distinguishes
exactly the ten methods above and the corrected suite passes. The Java
8 example prints `false 3`, `true 2` and `1 2 1` on each unchanged build,
then `true 3` twice followed by `1 2 0` after correction, excluding the
mapper's diagnostics.

An additional local differential check compared the 1,296 short path
pairs and 250 shuffled four-component reactions (Java Random seed
2828). Map vectors were identical for the original supplied searcher,
the corrected supplied searcher and the corrected convenience method.
The mapper and adjacent mapping, state and MCS tests passed 59 checks on
both the pin and its isolated correction. No accepted observations were edited.
