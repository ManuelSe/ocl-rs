# Conformer set byte arrays

[ConformerSetAuditTest](../validation/java/src/test/java/ConformerSetAuditTest.java)
compares byte arrays with the String constructor. Run
`python3 scripts/project.py test-java` after setup. Count the poses
independently. An enantiomer suffix doubles the count. Check the flags
and the reflection (x, y, −z) for each added pose.

The byte reader checks the suffix after advancing to the next separator.
At end of input this index is −1. With only one pose and a suffix it
instead attempts to read the suffix as coordinates before using −1.
The isolated correction checks the exact suffix before parsing the next
pose. Cases without a suffix and with two or more poses, and the
single-pose case with a suffix, now pass. A single pose without suffix
and multiple poses with a suffix already passed. The two independent
counts were checked for one to twelve poses. Comparing positions to the
String path allows 1e−12 for binary64 rounding. Both readers share a
decoder, so see [coordinate decoding](coordinate-decoding.md) for the
separate numerical check.

The minimal two-pose snippet failed on 8b796f0e, 8172df5a and the
coordinate-only correction. It returned 2 with this isolated fix.
These checks use valid records without a torsion deduplication helper.

## Combined experiment

The two proposed fixes together were exercised on 960 sets. Use CCO,
CC(=O)C, C1CCCCC1, [Na+].[Cl-], ClCl and OC(F)Cl with and without adding
explicit hydrogens. Use layout seeds 1 through 20. Force 3D coordinates
and neglect stereochemistry in the canonical graph. For each seed, use
a fresh java.util.Random with that seed to assign four successive arrays
in atom and x, y, z order with components 6 × nextDouble() − 3. Alternate
absolute and relative encoding, starting with absolute. Test both
constructors with and without the suffix. All 5,760 poses matched
individual full decodes, with z negated for reflections, across 32,640
atom positions at 1e−12. These synthetic arrays exercise the codec only.
