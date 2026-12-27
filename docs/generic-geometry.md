# Geometry used for depiction and selection

[GenericGeometryTest](../validation/java/src/test/java/GenericGeometryTest.java)
exercises [GenericPolygon](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/gui/generic/GenericPolygon.java)
and GenericRectangle without opening a display. Run
`python3 scripts/project.py test-java` for the pinned observations.

- For 1,296 boxes, calculate bounds using independent coordinate
  intervals. Intersect in both orders, including empty intersections,
  and check the containing box, input preservation and center points.
  Touching edges have no area in common. Rectangle point containment
  includes the upper corner.
- For both square orientations, the polygon ray test instead includes
  the lower bounds and excludes the upper bounds at integer coordinates.
  Check all 81 positions in each orientation, then clear and reuse.
- **polygon-001**. An initial capacity of zero is accepted, but doubling
  zero fails on the first point. The proposed fix allocates one slot
  at first growth. Verify 130 coordinate pairs at each capacity, removal,
  clearing, reuse and rejection of negative capacities. In-tree drawing
  and editor call sites use positive or default capacities.

Both expectation sets matched all required outcomes on the pin,
release, snapshot, isolated and cumulative candidates. The four-test
suite and independent example retain the original exception explicitly.
