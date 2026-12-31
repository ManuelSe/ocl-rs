# Matrix defaults and the smaller Gram matrix

[GramOperatorTest](../validation/java/src/test/java/GramOperatorTest.java)
uses a [package access helper](../validation/java/src/test/java/smile/math/matrix/GramAccess.java)
for the internal ATA class constructed by Matrix.svd. The public
Matrix interface supplies all assertions. The operator does not
expose individual entries.

## Two dispatch paths

Previous tests declared a Matrix variable but obtained JMatrix through
the factory. The override stores a symmetry flag. A view that implements
only the required methods instead inherits the default false result
and the default setter, which rejects both arguments. Marking the
underlying matrix as symmetric leaves the view's answer unchanged.
The values and trace still describe the identity. The flag does not
constitute a numerical test of symmetry.

## Products

For every m and n from one through seven use rectangular matrices with
entry ((11i + 7j + 3ij) mod 13) − 6, starting indices at zero. The
operator is AᵀA for m ≥ n and AAᵀ for m < n. Compute entries directly
as dot products of columns or rows. For each column j the product
with unit vector j must return that column. The transpose is the same
operator. Reuse a caller-supplied output vector, presetting it to 17
before each transposed multiply.

Use the factory matrix to cover the small dense implementation, which
materializes the product. The view forces two successive vector
multiplications and throws if asked to materialize a Gram matrix.
There are 98 operators, 280 column checks and 560 multiplies per
run. Integer entries of magnitude at most six and dot products of
magnitude at most 252 are exactly representable. No tolerance is
needed. Both forms of entry lookup, both Gram requests on the operator
itself and four scaled or accumulating methods throw without changing
the supplied output. Large dense threshold behavior is outside scope.

## Attribution through a Java package

The inventory now follows test methods declared in named packages,
including private helpers. This recovers two calls to the same public
ATA constructor via GramAccess in products and unsupported. Both had
previously been attributed only indirectly by suite-wide execution.
The constructor belongs to a package-private class. Its visibility
to library clients has not changed. A [scanner fixture](../scripts/test_inventory.py)
checks overloads and a method reference, excludes a disconnected
helper and keeps a package-private upstream constructor out of the map.
