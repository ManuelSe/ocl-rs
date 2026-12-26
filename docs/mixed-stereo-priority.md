# Pseudoasymmetry with competing ligand priorities

[MixedStereoPriorityTest](../validation/java/src/test/java/MixedStereoPriorityTest.java)
combines the [pseudoasymmetric arms](pseudo-stereo.md) with
[alkene and isotope priorities](cip-audit.md). Run
`python3 scripts/project.py test-java` after setup. All inputs are synthetic.
Predictions follow the sequence rules described in those panels.

## Derivation

Attach Br, Cl and two arms of the form CH(F)–(CH₂)ₙ–CH=CHF to a tetrahedral
carbon, with n = 0, 1, 3 or 7. At CH(F), fluorine comes first. The inward
carbon leads to Br, Cl and carbon, outranking both a methylene and the
alkene carbon. H comes last. Reading from the center, `[C@H](F)` therefore
gives R. Two forward slashes put the chain opposite terminal fluorine (E).
Changing the second slash puts them on the same side (Z).

The arms have equal constitution. Label the CH(F) carbon with carbon-13
or leave its mass unspecified. The eight arms rank as follows.

| Mass at CH(F) | Descending priority |
|---|---|
| 13 | Z,R then Z,S then E,R then E,S |
| Natural | Z,R then Z,S then E,R then E,S |

Isotope priority comes before alkene geometry, which comes before the
enantiomorphic comparison. For example, an unlabelled Z,S arm outranks
an unlabelled E,R arm even seven methylenes away. Labelling the E,R site
reverses this order. With Br, Cl and descending arms, @ gives S (s for an
enantiomorphic pair). Exchanging arms reverses the marker needed for the
same stereoisomer. Identical arms remove the central configuration.

Each length has 64 ordered pairs at @. Reversing the marker exchanges the
pair. Reflection inverts both arm sites and the central marker while
preserving both alkene geometries. Exactly eight ordered pairs are fixed
by reflection, those with matching masses, matching geometries and opposite
arm configurations. In these cases reflection reverses priority and
orientation together, preserving r or s. OCL uses the corresponding
uppercase flags. Its separate pseudo parity bit remains clear.

## Controls and results

- Across 512 drawings, require 256 distinct classes including 32 meso
  classes. Check local labels, geometry, chirality and IDCode decoding by
  canonical index. The [CIP calculation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L4219)
  is checked independently of the identity partition.
- At n = 1 the 36 unordered pairs with no central marker include eight
  identical pairs. The remaining 28 have unknown central parity and must
  differ from both specified configurations.
- At n = 3 start with each of the 12 ordered pairs of distinct natural
  arms. Label the first site, then both, then only the second, then neither.
  Compare all 48 states after `cHelperAll` with fresh parses using
  `cHelperCIP`. Require exact restoration of the original ID.
- JDK 21 with assertions enabled passed all three methods twice on 8b796f0e,
  once on release fca222ea and once on 4a80692d. Three isolated mutations
  of the pin reversed the direct mass comparison, skipped E/Z ranking or
  reversed R/S ranking. Each failed the priority and mass-edit methods
  and preserved the unspecified-center control.
- A separate local RDKit 2025.09.3 comparison used `MolFromSmiles`, cleared
  atom and bond `_CIPCode` values, ran `AssignCIPLabels` and compared
  `MolToSmiles` partitions for the same 512 drawings. All arm and alkene
  labels agreed. The central counts were 192 R, 192 S, 32 r, 32 s and
  64 unassigned because of equal arms. Each length gave 64 identities.
  The comparison supplies no expected values to the Java tests.

The isotope choices avoid the equal-rounded-mass case and leave constitution
tied at the central site. These controls cannot resolve cip-001, cip-002,
multiple stereogenic sites within one arm under Rule 4b, or the repeated-arm
[mirror matching](mirror-balance.md) discrepancies.

## Bidirectional exchange

Run `.cache/comparison/bin/python scripts/stereo_exchange.py` in the
[comparison environment](chains.md) after build-java. The 512 specified
drawings are expanded to three forms each, including RDKit canonical
SMILES and a noncanonical traversal with atom indices reversed. Only
the original drawings are used for the independent atom and alkene
label checks. Each form is read with OCL. RDKit then parses both the
direct OCL export and the export after decoding its IDCode. Compare
against the independently predicted identity partition, including the
central marker reversal on arm exchange. A different traversal need
not produce a different string.

The [two captures](../reports/stereo-exchange.json) matched byte for
byte. All 1,536 rows per capture preserved the 256 identities through
both routes. In each pass, substituting a record from another class
was detected separately in the input, IDCode and both exported SMILES
columns. This panel tests synthetic forms and does not adjudicate
prior isotope discrepancies.
