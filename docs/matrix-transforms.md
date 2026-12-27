# Matrix transformations and formatting

[MatrixTransformTest](../validation/java/src/test/java/MatrixTransformTest.java)
and [MatrixFormatTest](../validation/java/src/test/java/MatrixFormatTest.java)
extend [storage](matrix-storage.md) and [statistics](matrix-statistics.md).
Use `python3 scripts/project.py test-java`. The class under test is
[calc.Matrix](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/Matrix.java).

Use V D Vᵀ reconstruction and V Vᵀ orthogonality on four small
symmetric inputs, including a repeated eigenvalue. An absolute bound
of 1e−12 allows numerical rounding on these small matrices without
assuming eigenvalue order, signs or a particular basis. The method
mutates V and resizes D and E. SimPLS uses this decomposition.
Further controls cover 625 periodic indices by floor modulus, four
successive rotations, row ordering, aliasing and signed zero in a
local serialization round trip. Fast distances are squared. The
logarithm returns zero for nonpositive values.

## Proposed changes

- **matrix-008**. Reshaping the second row returns the first for all
  four divisor widths tested. Use the requested index. Keep the
  flattening round trip through row zero.
- **matrix-009**. Diagonalization drops the only entry of a length-one
  vector. A one-element vector is also a column vector.
- **matrix-010**. For two rows the shuffled index lists are [0,1]
  and [1,0]. The first performs two self-swaps and the second swaps
  twice. Neither permutation moves the rows. Shuffle the list backed
  by the row array once. The test traces swap calls and checks the
  row references as a set. The example samples the result. No CI
  decision depends on seeing both random outcomes.
- **matrix-011**. Rows are labeled using column indices, then the
  nonexistent final data column is read. Emit one tag per row.
- **matrix-012**. Use the supplied column separator in the header
  and the body. Null defaults to a space. Field padding remains
  but the old trailing separator is removed. Check consumers of
  exact text before accepting.
- **matrix-013**. A partial table has delimiters for missing rows
  and columns. Test plain and numbered output against the same
  explicitly sliced matrix for six nonempty windows.

All six methods lack active production callers in the pinned source
for the failing cases. These are proposals for public API behavior.
Retain existing locale-dependent overloads, append behavior and
fixed-width trailing tabs. Restore both global separators in a
finally block. Malformed rows of different lengths currently print
a diagnostic and end parsing early. The intended recovery policy,
invalid shapes and zero-width tables remain open.
