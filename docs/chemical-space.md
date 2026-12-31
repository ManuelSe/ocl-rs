# Reaction roles and synthon creation

[ChemicalSpaceTest](../validation/java/src/test/java/ChemicalSpaceTest.java)
uses [ChemicalSpaceCreator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/chemicalspaces/ChemicalSpaceCreator.java)
and [SynthonCreator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/chemicalspaces/synthon/SynthonCreator.java).
Examples specify graph edits. No inference about yields, mechanisms or
reagent suitability is intended.

## Independent controls

- `exclusiveRoles` matches alkyl bromide and amine templates. Ethyl bromide
  and ethylamine each match only their own role. An aminoethyl bromide
  matches both and is excluded from both. Propane matches neither. When
  both roles are the same bromide query the exclusion is lifted. Check
  cached and computed fingerprints and repeat after the negatives.
- `substitution` requires a carbon and a nitrogen synthon, one terminal
  connector 92 on each, then a single C–N bond. A second product is
  explicitly rejected. `ringOwnership` keeps a three-membered ring
  containing an unmapped oxygen intact because its two mapped atoms have
  one source. Only the external C–N bond should be cut.
- `initialFunctionalization` uses the constructor to specify a chloride
  to bromide exchange before amine substitution. The direct product is
  methylamine. A second coupling at nitrogen allows dimethylamine.
  Check neutral atoms, degrees, bond orders, original building block
  codes and the per-role Code column in the written DWAR files.

## Findings pending review

### syncreator-001 · roleContributions

[PR 362](https://github.com/Actelion/openchemlib/pull/362) was opened on December 31.

Inserting oxygen 5 between acetone atoms 2 and 4 splits the first
reactant's contribution into acetyl and methyl pieces. The pin stores
only map 4 and connector 93. The other role supplies oxygen and both
connectors. Reassembly therefore leaves a terminal connector. The
correction collects both pieces in one disconnected synthon before
coordinate generation and RXN output. Read the written molfile blocks
without the embedded reaction code. Both stored and returned fragments
must retain maps 1–4, with paired connectors 92 and 93. Reassembly must
give exactly five mapped atoms with single bonds 1–2, 2–5 and 5–4 and a
double bond 2–3. Disconnected synthon consumers and stereo cases remain
open. The existing assembly proposals concern other stereo fixtures.

A hand-built C and N pair also exposes dependence on caller preparation.
Reading `getAtoms()` before neighbour helpers are available omits the
source maps and leads to a null lookup. Preparing the reactants before
the index is built makes the result agree with the explicitly prepared
control. The insertion witness already uses CIP helpers on both sides.

### chemspace-001 · reactionSelection

The constructor separates unary transformations from couplings and edits
its input list. The setter does neither. Adding the exchange by setter
gives zero products. Removing it leaves both amines. The proposed split
is shared and leaves caller lists intact. If no block qualifies for A,
the pin writes nitrogen to A because the directory counter advances only
when a file is written. The proposal uses the original role index.

Two identical alkyl bromide roles accept methyl and ethyl. Four ordered
pairs yield ethane, propane twice and straight-chain butane. The sole
production sampler call asks for up to 1,000 examples per reaction.
The pin targets four unique keys and cannot finish. The test stops
after 64 draws using an instrumented reaction name getter. In separate
runs with an ordinary reaction the unmodified example was stopped after
four seconds. The contradiction between four requested keys and three
graphs establishes the defect independently of elapsed time.

The proposal traverses all direct combinations when the library fits
within the request. Larger or multistep previews keep random selection
and stop after a run of misses as long as the request. This limit is a
review choice. Some previews may finish short. The count of combinations
remains four in the example. No distribution guarantee is assumed.

An intermittent bounds exception also occurred when parallel searches
prepared the same fresh exchange query. The proposed workers copy mutable
reaction templates. A separate eight-processor stress run used 80 new
exchange rules without precomputed helpers and the IDCodes for CCl, CCCl,
C, CO, CC, CCO, CCBr, CCC, N, CN, C=N, C=O, CN(C)C, COC, O and CBr.
The PR base failed once. The pin, isolated correction and combined
correction each completed 80 runs. These counts are observations only.
The JUnit comparison precomputes query helpers to isolate rule selection.
Copy overhead and behavior on larger input sets remain unmeasured.

## Focused verification

Compile with JUnit standalone and the OCL JAR and run
`java -ea -jar junit.jar execute -cp classes:ocl.jar -c ChemicalSpaceTest`.
Temporary directories confine RXN files. Child JVMs confine `space.dwar`
and the library output. A separate `PIN = false` copy asserts the proposed
results. The two Java 8 examples were run in fresh working directories on
all seven configurations. The library example uses no arguments, `empty`
and `pair`. The insertion output changes from `CO[U]` to `CC(OC)=O`.
The library changes from zero to two rows, role A to B in the empty
case and nontermination to three rows in the symmetric case.

| Build | Characterization | Proposed assertions |
| --- | --- | --- |
| Reference 8b796f0e | 6/6 twice | 4/6 |
| PR base 4a80692d | 6/6 | 4/6 |
| Combined c76ab9e9 | 6/6 | 4/6 |
| Base plus syncreator-001 | — | 5/6, reactionSelection fails |
| Base plus chemspace-001 | — | 5/6, roleContributions fails |
| Base plus both | — | 6/6 |
| Combined plus both | — | 6/6 |
