# Mutation proposals and applied molecular graphs

`MutatorTest` exercises all 16 mutation flags, `Mutator`, `Mutation` and
`MutationBiasProvider`. There are no other production callers of
`generateMutationList` in the pinned Java sources. The public contract,
the graph prepared for scoring, the actual product and separately
constructed molecular controls are compared. Java observations remain
separate from proposed corrections. The `PIN` branch records each
discrepancy on the unchanged reference.

## State and reproducibility

- A selected atom is protected in the local addition, insertion,
  substitution and ring examples. Size regulation is exercised at the
  fixed bounds rather than in the probabilistic middle. These bounds
  gate classes of proposals. For example the amide toggle is grouped
  with keep-size edits even though one oxygen is gained or lost.
- The public selection API chooses in proportion to positive weights and
  consumes a list entry. The existing private `Random` instance is seeded
  reflectively only for the weighted selection check. An independent
  draw is compared with the expected cumulative interval. Set generation
  is checked as an unordered sample without replacement. The source
  and other products must remain unchanged when one copy is edited.
- The insertions in methanol give five distinct inserted elements.
  Addition to methane gives ten single, five double and two triple
  options. The tests check actual bond orders, valence and hydrogen
  counts. Other controls include charge repair of a four-coordinate
  nitrogen, migration, branch excision, ring closure and opening,
  and two successive inversions of assigned tetrahedral and E/Z stereo.
- Coordinates are checked for finiteness. Exact layouts and newly
  randomized configurations are outside the oracle. Each captured
  bias candidate is copied because the scoring molecule is reused.
  The record constructor retains the supplied atom list by reference.
  The no-choice and print methods write to standard output. Their
  checks acquire the JUnit output lock and restore the original stream.

## Findings awaiting review

| ID | Affected tests | Observation and proposed scope |
| --- | --- | --- |
| mutator-001 | `nullList` | Both constructors document a missing table. Only the typed list overload dereferences null. Skip initialization for a missing table. Non-null overloads agree for the bundled DrugBank table. |
| mutator-002 | `swap`, `swapStereo` | The scoring copy exchanges two substituents but execution skips this case. Use a shared graph edit and preserve local parity through neighbor-index changes. Both ordered proposals are retained. |
| mutator-003 | `ringPositions`, `pyrrolidine`, `heterocycleOrder` | Using ring positions as bond indices can turn a methyl attachment into a double bond or charge the pyrrolidine nitrogen. Look up both positions in the ring bond list. In reverse, the heteroatom need not be first. |
| mutator-004 | `hydrogenMask` | A substituent deletion indexes the entire atom table using a mask that omits plain hydrogen. Explicit H on either the methyl or ring side of toluene triggers an exception. Allocate the full mask. Implicit and isotopic controls already pass. |
| mutator-005 | `deletionBias`, `groupBias`, `oxygenBias` | Removed atoms stay in the scoring copy as detached fragments. Finish the deletion after index-based frequency calculations and before calling the bias provider. The default path without a provider is unchanged. |
| mutator-006 | `uniformFrequencies`, `fiveAtomClosure`, `substitutedRingWeights` | Starting frequencies are divided out twice, a five-membered path includes its unused sixth slot, and existing rings are scored at absolute atom indices 0 through size minus one. Use each actual ring atom once in the geometric mean of product-to-start ratios. |
| mutator-007 | `neighborWeights`, `oxygenIndices` | The oxo test compares for inequality, excluding both non-oxo neighbors. Use equality and report the actual oxygen index. This affects the generated record and frequency weights. |

### Independent checks of the proposed changes

The ring bond ordering follows `RingCollection.getRingBonds`. Position
zero joins the first two ring atoms. A local permutation check used
nine saturated/aromatic pairs, both directions and 96 atom and bond
orders. It compared the resulting graph with separately supplied SMILES,
ignoring stereo newly assigned on reduction. The original matched
457 of 1,728 cases. The ring correction matched all 1,728. The set
included furan, pyrrole, thiophene and benzene derivatives.

Six substituted ring inputs across the same orders gave 1,536 proposed
swaps. Every connection was left unchanged on the original and exchanged
by the candidate. A simple reconnection could flip stereo when the
new neighbor crossed an atom index. The corrected version retained the
assigned tetrahedral and alkene configurations in fixtures where the
priority order is unchanged. This does not establish arbitrary axial,
allene or enhanced stereo handling.

The weight checks use synthetic tables to isolate one physical site or
give all types the same weight. A common factor of two must cancel in
a six-membered closure. The current value is `Math.pow(4096, 1.0 / 6)`.
A weight of 32 at the product furan oxygen gives the fifth root of 32
regardless of which end of the chain is numbered first. Weighting the
sulfonamide nitrogen eightfold gives a cube-root factor of two over
the central atom, nitrogen and carbon. With the existing boost of ten,
the expected two directions give 20 and 5. These checks establish the
local calculation. They do not validate statistical preferences in a
chemical population.

### Verification

Run `mvn -f validation/java/pom.xml -Dtest=MutatorTest test` with the
configured pin. All 31 tests were checked on the pin (8b796f0e),
2026.12.2 release and snapshot (4a80692d). The corrected assertions
change 15 tests. The isolated fixes on the pin and snapshot change only
the listed tests. The combined corrections pass all 31 corrected tests.
Five headless pin runs gave identical per-class JaCoCo probe counts.
The broader permutation runs and example checks are local evidence.
These proposals have not been accepted as scientific defaults.
