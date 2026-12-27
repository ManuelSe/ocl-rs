# Nested arrays and shape checks

The overloaded Smile helpers accept Java arrays. The clone overloads
copy each row at its own length, and the equality and copy loops use
each source row's length. Matching nonuniform rows already work.
Neither a numerical meaning for ragged matrices nor an extension of
linear algebra operations to such inputs is assumed here.

**arrayrows-001**. For arrays {{1},{2}} and {{1},{2,3}} the pin, release
and development version all return true in one order and throw an index
error in the other. A copy into {{8},{9}} overwrites the first row before
failing at the second. A difference in first-row lengths explicitly
raises IllegalArgumentException. Even with different row counts, an empty
outer array causes a separate index exception while the message is built.

The proposed policy extends the existing shape rejection to every row
before comparing or copying any elements. Empty outer arrays compare
equal and copying them does nothing. The error text changes. The added
row scan uses the standard Java reflection helper for primitive and
reference array lengths. This adds work on rectangular inputs. Null rows
and aliasing between different rows remain outside these checks.

`MatrixShapesTest` exhausts 4,096 ordered pairs of three-row shapes of
lengths zero through three on the corrected branch. It checks the other
element types independently, including comparable values and deep
copies. The unmodified builds each fail one corrected method. Both the
isolated change and the combined build, including the NaN comparison
correction, pass all four methods. The example was run on all five.

Other controls exercise single and paired swaps, mutable destinations
and return identity, input preservation, sorting permutations, exact
powers and strict zero thresholds. Unique values are sorted before
comparison to avoid assuming iteration order of a hash set.
