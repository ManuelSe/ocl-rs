# Custom templates and fragment placement

[CoordinateTemplateTest](../validation/java/src/test/java/CoordinateTemplateTest.java)
covers custom [CoordinateInventor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/coords/CoordinateInventor.java)
templates, normalized coordinates, ordered overlap masks and
[FragmentAssociation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/coords/FragmentAssociation.java).
Run `python3 scripts/project.py test-java` after setup. For inventor-003 the
[expectations patch](../validation/deviations/expectations.patch) selects
the proposed marker contract separately.

## Geometry and stereo

Use the same templates with and without a long fragment fingerprint.
Build the fingerprint after setting the fragment flag and query features.
Recompute stereo from the resulting drawing before comparing the IDCode.
All positions must be finite with zero z. The absolute tolerance of
10⁻¹⁰ applies to small synthetic drawings in normalized bond units and
to the corresponding area comparisons. No coordinate quantization or
format conversion is involved.

| Panel | Cases | Independent check |
| --- | ---: | --- |
| Normalization | 24 | A right angle with legs 3 and 4 has mean bond length 3.5 and diagonal 5. All three distances are divided by 3.5. Check three input scales, both atom orders, both search paths and both orientation flags. |
| Overlap | 12 | NCO and COC share two atoms in NCOC, so the earlier template wins. Two NCO matches sharing only O in NCOCN can both be kept. Replacing the list and unmatched inputs must update the mask. |
| Alkene | 32 | In F–CH=CH–Cl the two terminal atoms lie on opposite sides for E and the same side for Z. Multiply signed cross products to avoid relying on a particular rotation. Only matching geometry can satisfy the template's stereo query bit. |
| Tetrahedral | 64 | The ligand priorities at the substituted carbon descend Br, Cl, F, C. The SMILES neighbour order F, Cl, Br, C is one swap away, giving R with @ and S with @@. Eight seeds exercise each search and orientation combination. |
| Marked core | 6 | In both preservation modes a marked NCO core keeps its scaled right angle and markers when the template is absent from the molecule. |
| Association | 24 | Two sets of three and four points give priority 12. Both sets must retain every internal distance and signed triangle area. A fixed first fragment retains its position. All interfragment atom distances meet the requested gap. |

The association fixture subclasses `InventorFragment` to initialize
protected point arrays. It checks centroid anchors, one anchor pair and
two anchor pairs with four gap values and both orientation options.
These geometries leave room for both fragments. No general claim about
minimal packing or crowded drawings follows from these tests.

## inventor-003 · Marker lifetime

The public `setAtomMarker` accepts marks for external use. The caller
can mark the N in NCO before matching a CO template. That nitrogen
is outside the match, yet its marker is removed. With the same
inventor even an unmatched NCC loses its marker on the next call.

Cross indexed and direct search, fixed and relative templates, four
inventor modes and each of three marker positions. For each of 48
combinations, call the same inventor on fresh NCC, NCO and NCC.
The first call retains the caller marker in all 48 cases. All
96 remaining calls lose it. An interrupted absolute template also
leaves two newly added markers behind. A subsequent successful call
is checked after the exception.

On the pin any match sets a flag even when the matched template
does not request absolute orientation. The flag survives subsequent
calls and causes all markers to be cleared. The proposal records only
markers added for the first matching absolute template and removes
them on exit, including exceptional exit. A caller that relied on
implicit clearing would have to remove its own markers. The inventor
documentation does not specify the lifetime of caller markers.

## Verification

Two focused runs on 8b796f0e, release 2026.12.2, parent 4a80692d
and the earlier combined tree at f0508a6e passed all seven
characterizations. Only the marker case failed the corrected checks
on the pin, parent and prior combined build. The isolated and
combined overlays passed all seven corrected checks. The compact
Java example printed false on the parent and true with the change.
Independent temporary changes to the normalization denominator,
overlap and E/Z masks, stereocenter priority, marker expectation and
association priority caused all seven tests to fail.
