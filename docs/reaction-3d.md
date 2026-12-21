# Reaction coordinate field boundaries

[Reaction3dAuditTest](../validation/java/src/test/java/Reaction3dAuditTest.java)
reproduces reaction-005 under `python3 scripts/project.py test-java`.
It uses a synthetic 3D reactant with four different halogens around
carbon, a 2D C=O product and one Pd catalyst. The test concerns record
framing only. The reaction has no implied chemical interpretation.

## Why the boundary matters

[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java)
prefixes 3D coordinates with # when all hydrogens are explicit. This
also holds for a molecule with no hydrogens. With the normal 16-bit
resolution, the next byte is a for relative or q for absolute
coordinates. [ReactionEncoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/ReactionEncoder.java)
also uses # between optional fields. Looking for the next # alone
consumes the first coordinate marker as the separator before drawings.

On both 8b796f0e and 8172df5a, the separate string and byte field
decoders retain the 3D reactant and the Pd. With INCLUDE_COORDS alone,
both combined string readers lose the 3D reactant geometry. With
INCLUDE_ALL, the record is split at the wrong positions and both
combined readers and the byte catalyst extractor throw
ArrayIndexOutOfBoundsException. No atom helper choice can repair the
boundary after it has been consumed.

## Comparison

Recognize a coordinate marker only at the start of the coordinate field
or immediately after a molecule separator, and only if the next encoded
byte has its 3D flag set. An empty field can instead precede a drawing
descriptor starting with <, the next separator or the end of the record.
The comparison changes the read paths only. In the corrected test both
coordinate-only reads retain 3D geometry and all three catalyst reads
return Pd. Empty molecules, coincident coordinates, ordinary 2D input and
omitted fields are controls.

A separate sweep compared all 32 masks for both settings of absolute
coordinates. Independently choose a reactant and product from an empty
molecule, a C–O bond with coincident endpoints, 2D CO, the 3D tetrahedron
above and a 3D variant replacing F by carbon with implicit hydrogens.
The last case uses the ! coordinate prefix. With Pd present in the source,
require its return only when the catalyst bit is set. Both combined
readers must preserve 3D geometry exactly when the input participant is
3D and coordinates were requested. The byte extractor must recover the
same catalyst choice. All 1,600 comparisons passed with the patched class
on each revision. Both corrected JUnit methods passed on both builds.
Malformed input, arbitrary drawing text and compatibility with external
writers remain outside this check.
