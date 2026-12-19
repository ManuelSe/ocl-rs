# Reaction audit

[ReactionAuditTest](../validation/java/src/test/java/ReactionAuditTest.java) uses
synthetic SMILES, exact comparisons and paired controls. All three discrepancies
are pending review. Run `python3 scripts/project.py test-java` after integration.
Focused Maven runs select `-Dtest=ReactionAuditTest` and the absolute
`-Docl.jar` path. The two builds checked were the project pin 8b796f0e and
9cb9923f (snapshot jar SHA-256
`f7ee077f46f31777583820544e8f0d2fa6c534a94f3c71b0eb14b87528d59017`).

## reaction-002 · Stale maximum after mapping edits

Map carbon and oxygen to 6 and 8 in both CO and C=O. Calling validateMapping
renumbers them 1 and 2. The largest map is therefore 2, yet getHighestMapNo
reports 8. A copy reports 2. In a separate reaction read the maximum, then
call removeAtomMapping(false). All atom maps become zero. The maximum stays
8 and getReactionCenterMapNos returns nine false flags. The same removal
without the earlier read gives 0 and null as documented for unmapped reactions.
Both edits use Reaction methods directly. Rebuilding molecular CIP helpers
does not refresh the reaction's [cached maximum](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/Reaction.java#L425-L490).

## reaction-003 · Atom order changes reaction center flags

Use a fully mapped tetrahedron with F, C, Cl, Br and I assigned maps 1–5.
The reference F[C@](Cl)(Br)I has S configuration by priority I, Br, Cl, F.
Changing @ to @@ inverts the center. Swapping F and Cl in the SMILES also
reverses the winding, so doing both preserves configuration. With unchanged
order OCL flags carbon only for inversion. With swapped order it flags carbon
only for retention. Independent permutation counting agrees with CIP and
canonical identity in all four cases. Every map keeps its element and all
four single bonds are conserved. The [center calculation](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/Reaction.java#L530-L543)
compares raw index-dependent parities directly and already contains a TODO.
This case establishes the tetrahedral failure only.

## reaction-004 · IDCode extraction crosses the product delimiter

Encode CCl + [OH-] to CO + [Cl-] with INCLUDE_RXN_CODE_ONLY.
The format has two reactant codes and two product codes. ASCII spaces
separate participants on one side and ! separates sides. For a sequence
`A B!C D`, requesting reactants gives `A` and `B!C`. Requesting both gives
`A`, `B!C`, `C`, `D`. Only `B` should be returned for the second entry.
Product-only extraction works. Grouping both products into one disconnected
molecule removes the extra space and restores correct extraction.
Full reaction decoding also preserves the reactants. The [byte scanner](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/ReactionEncoder.java#L795-L818)
accepts the next space even when beyond the end of the reactant region.
