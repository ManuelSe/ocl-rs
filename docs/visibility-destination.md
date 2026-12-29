# Visibility after flexophore destination reuse

## hidden-006

A [view with hidden points](hidden-points.md) has an absolute list,
a hidden set and a visible-to-absolute index array. Calling the public
`MolDistHistViz.copy(MolDistHistViz)` replaces the points in a supplied
destination. In the hidden subclass the old set and absolute indices
are retained. A five-point source copied into an unmasked two-point
destination reports five visible points. Reading the fifth throws
`ArrayIndexOutOfBoundsException`. Shrinking to two points after hiding
four returns a count of −2. No ordering or mask-transfer convention
makes those results usable.

The [four JUnit checks](../validation/java/src/test/java/VisibilityDestinationTest.java)
exercise these cases, changing a mask at fixed size, and both copy
constructors. The typed hidden constructor copies the source mask.
The ordinary view constructor starts with all points visible, even
when called with a cast. Preserve that distinction. The new path
applies to existing destinations only, with a package-private final
method and no calls to overridable visibility accessors during
construction. Explicit destination copies replace the mask from a
hidden source or clear it for a plain source. The two views own
separate sets. The proposal is S2-B. No internal production call
through this subclass was found. External use and intent for existing
same-size masks are uncertain.

## Cartesian product of masks

[VisibilityCopy](../validation/differential/VisibilityCopy.java)
takes sizes two through six. Each point carries a distinct atom
index. Each unordered pair has a separate occupied distance bin.
For each of the 124 possible source masks and five plain sources,
copy to all 124 destination masks. Check the expected count, hidden
positions, node identity, atom rows and all visible histograms, then
reset the destination and check that the source count is unchanged.
Use the unmodified absolute source list as the reference for each
pair. This is a test of state transfer, with no assertion about
physical conformer populations.

| Source | Incorrect count | Wrong mask | Wrong index | Bounds exception | Passed |
|---|---:|---:|---:|---:|---:|
| Hidden view | 12,010 | 3,034 | 94 | 10 | 228 |
| Plain view | 595 | 0 | 0 | 10 | 15 |

The table reports the first failed check for each combination on the
pin, December release fca222ea, review parent 4a80692d and combined
proposals before the change. Both the isolated and integrated revisions
passed all 15,996 cases. Two runs agreed per build. Counts represent
one issue exercised repeatedly. The four JUnit expectations passed
twice on the pin and on the release, parent and prior combined build.
All four corrected expectations passed on the two revised builds.
The inherited no-argument copy, general edits to an existing node list
and aliases supplied by callers are outside this change.

Compile with Java 21. Set CP to the JAR or the directory of overlaid
classes followed by the JAR. Omit the count argument to survey another
revision.

```sh
tmp=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$tmp" validation/differential/VisibilityCopy.java
java -ea -cp "$tmp:$CP" VisibilityCopy '{hidden.ok=15376, plain.ok=620}'
```
