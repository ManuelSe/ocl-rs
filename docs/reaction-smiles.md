# Reaction SMILES, SMARTS and explicit hydrogen

[ReactionSmilesTest](../validation/java/src/test/java/ReactionSmilesTest.java)
exercises all three reaction entry points in
[IsomericSmilesCreator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L81-L108).
The records are synthetic. Changes of configuration are format checks and
do not imply a reaction mechanism.

## Participant and agent policy

The default emits participant maps. The SMARTS convenience method requests
both mapping and query output. Commit `f81d342a` added the mode overload
for the two participant roles and kept a separate default writer for
catalysts. Thus catalyst maps are omitted and a benzene agent stays
aromatic even if the participants are requested in Kekulé form. The
original catalyst retains its map. This is an OCL compatibility observation.
The writer joins molecules with one dot. Reconstruct separate participants
with `MODE_SINGLE_DOT_SEPARATOR`. The default parser can instead return
one disconnected graph per role. Empty reactions give `>>`.

Each role contains a tetrahedron, an alkene and an allene in opposite
participant order across the two sides. The tetrahedral priority is
Br, Cl, F, D, so @ gives S. Matching slash directions put F opposite Cl.
The two allene markers select opposite configurations. Compare all 64
combinations between sides, using both mapped and unmapped output, with
atom and bond swaps. Check sparse map identities, elements, isotope masses,
charges, adjacency, bond orders, atom and bond descriptors. The 64
ordered records must remain distinct. This does not assign an absolute
axial direction from SMILES.

For SMARTS, vary the number of H atoms required at the nitrogen of an
amide independently on each side. The three counts distinguish primary,
secondary and tertiary amides. An ester and an amine must always fail.
The nine pairs exercise both mapping settings. The [earlier SMARTS
findings](smiles-audit.md) about bond alternatives, negation and charge
remain separate.

## smiles-005 · hydrogens added from a count

`F[CH]=[C@]=[CH]Cl` is another spelling of `FC=[C@]=CCl`. The allene
hydrogens follow their terminal carbons in the local ordering under the
[Daylight allene convention](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html).
An explicit leading H followed by the F branch exchanges their positions,
so the marker must be inverted. Check both hands, bracket counts at
either or both ends, separate H tokens, closure references and the
mapped SMILES emitted from a reaction.

The explicit H option appends atoms after the SMILES index map is built.
Looking up their positions throws in `checkAlleneInversion`. The candidate
uses implicit ordering for these appended neighbours, retaining them in
the graph. Existing separate H tokens retain their own indices. This
concerns valid stereogenic allenes. A terminal CH₂ with identical H atoms
does not define an axis. Incorrect stereo markers on such inputs are
outside this test.

## smiles-006 · stale allene indices

With one parser, `[H]C(F)=[C@@]=CCl` followed by `FC([H])=[C@]=CCl`
gives opposite identities even though the exchange of F and H was
compensated. Fresh parsers agree. When the second allene is longer,
a reactant, catalyst or product can instead raise an array bounds error.

The proposed change clears the public reverse map `mol2SmilesMap`
when each molecule starts. It is populated lazily on the first allene
and remains available to later axes in that molecule. A subsequent
molecule without an allene now leaves the field null. No other upstream
class was found using it.

## smiles-007 · preserving a transferred hydrogen

With `MODE_MAKE_HYDROGEN_EXPLICIT`, input
`[H:27][Cl:3]>>[H+:27].[Cl-:3]` has map 27 on both sides. Export drops
the reactant label because ordinary H falls outside the canonical
traversal. The [Daylight reaction rules](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
keep mapped H explicit in absolute reaction SMILES. The exclusion of
maps from molecular identity is documented separately in
[ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3983-L3989).

The writer candidate emits present mapped plain H atoms as branches,
sorted by map number. Their count is deducted from the bracket H count.
An explicit branch follows closure digits, so the tetrahedral neighbour
order is adjusted. No graph mutation is needed. An earlier experiment
making mapped H a distinct ligand in a copy was discarded because
3D CH₂ClF acquired a false stereocenter. The corresponding control
remains in the suite. Default reading may already remove a simple H,
and no lost label is inferred. D, T and an isolated proton are controls.

## Verification

Set the test-local `PIN` to false in a temporary copy for corrected
expectations. The 13 methods were checked on 8b796f0e, 2026.12.2,
4a80692d and the combined review build through wave 185. Each isolated
change flipped exactly its two checks. All six switched together with
the three changes. Seven controls were unchanged. The three Java 8
examples ran on each unmodified, isolated and combined build. On the pin
and the three candidates together 70 checks passed, including the earlier
stereo, dative, isotope and aromatic suites. The offline Maven run with
SmilesAuditTest and DativeStereoTest passed all 39 methods.

A separate mapped H comparison took 123 inputs, both atom orders and
both aromatic output settings. It included all 24 permutations of H, F,
Cl and Br in both hands, rings, alkene and allene pairs, and charged
controls. On each build 488 of 492 round trips preserved the mapped
graph, total H counts and molecular identity. Four reads involving
aromatic `[cH]` and explicit H mode lost aromaticity. This also happens
without the candidate, including for the unmapped bracketed benzene.
Kekulé output passed. A supplementary RDKit 2025.09.3 comparison with
hydrogens retained accepted the output graphs after removing maps.
It provides no independent allene stereo assignment.
