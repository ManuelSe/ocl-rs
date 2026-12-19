# Pilot dossier

Pinned [parser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L149)
converts strings to UTF-8 and catches parse exceptions in its byte overload.
MODE_NO_STACKTRACES suppresses printing. SmilesParser uses getHandleHydrogenMap
around line 742. ExtendedMolecule prepares neighbours before ring perception,
moves plain H to the end and can reorder bonds. The H–C–O construction records
old-to-new atoms [2,1,0] and bonds [1,0] before initialization. Ring deletion
must invalidate cached membership. Compare the opened triangle with fresh CCC.

[StereoMolecule.getIDCode](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L385)
requests parity helpers and uses the cached canonizer. The runner requests
cHelperRings first. IDCodeParser inherits string decode from
IDCodeParserWithoutCoordinateInvention. Test custom site-A on methanol with
Canonizer.ENCODE_ATOM_CUSTOM_LABELS for a labelled IDCode round trip outside
ordinary SMILES. Do not infer label persistence for default encoding.

The parser SCC comprises two files. The graph/identity SCC rooted at
AromaticityResolver comprises 18. Follow dependencies and literal resource
consumers in [the catalog](../inventory/generated.json). Static links cannot
rule out conditional resource loads. Compare default hydrogen suppression
(water and explicit water share a code) with deuterium and retain reverse ethanol.
C1CC yields null while C( yields the methane code. Preserve this permissiveness,
investigate intent and parser modes before any defect classification.
