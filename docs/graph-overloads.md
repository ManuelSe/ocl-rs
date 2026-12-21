# Partial graph copies, masks and coordinate encoding

[GraphOverloadTest](../validation/java/src/test/java/GraphOverloadTest.java)
adds five tests and 16 explicit signatures to the [graph suite](graph.md).
Run `python3 scripts/project.py test-java` after setup. All five tests
passed on 8b796f0e, 8172df5a and the combined local corrections.

## Index oracles

Use N–C–¹³C–O–C, with atom map numbers 7 through 11. Coordinates here
are input values, without a physical geometry assumption. Check default
carbon and z = 0 on insertion, label lookup and rejection of an unknown
label. Prime CIP helpers before editing.

- Copy each of the 15 nonempty contiguous atom ranges after an argon
  atom. A source atom i in a range starting at s must map to 1 + i − s.
  Require the expected isotope, map number, element and edges. Compare
  all five prefixes to the count-based overload. No sentinel value is
  assumed for uncopied atoms.
- Check exclusion of the final atom and its edge separately from an
  excluded element list. A wedge is directed from the first endpoint.
  The endpoint check concerns bond direction alone.
- For all 32 deletion masks, number surviving atoms and edges in input
  order. An edge survives exactly when both ends survive. Compare the
  boolean mask with a descending index list. The empty mask returns
  null and leaves the graph intact.
- For all 16 ignored-edge masks, a chain has one more component than
  the number of cuts. The expected component number of each vertex is
  the number of preceding cuts. Repeat without cuts on the same instance.

## Coordinate cache

Use the byte parser on ethanol. Compare the default 2D resolution with
explicit eight-bit encoding of the same coordinates. Translate an
independent coordinate array by (10, −8). Relative encoding should be
unchanged. Absolute encoding should differ. Neither changes graph identity.
Call `invalidateCoordinates()` between encodings, as in
[ConformerSet](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/ConformerSet.java).
The cached value belongs to the previous request. This test makes no
claim about automatic cache invalidation or 3D quantization accuracy.
