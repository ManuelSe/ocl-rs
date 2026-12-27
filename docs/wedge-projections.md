# Projection checks for graphedit-003

[ProjectionSweepTest](../validation/java/src/test/java/ProjectionSweepTest.java)
checks the removal of a plain hydrogen from a drawn C(H)(Br)(Cl)F
centre by both subset-copy methods. The output is explicitly returned
to molecule mode and CIP helpers are ensured. All retained coordinates
and indexes must be unchanged. One implicit hydrogen replaces the
omitted H. The same CHBrClF stereoisomer must be recovered by both
routes. The opposite wedge is a negative control.

## Geometry

The centre is at the origin and Br, Cl, F, H are on a unit circle.
Br is at 0 degrees, Cl precedes F counterclockwise, and every pair
of adjacent directions is separated by at least 30 degrees. The grid
has 24 directions spaced by 15 degrees. The four angular gaps consume
at least two units each, leaving 16 units to distribute among the
four gaps. There are 969 compositions and three positions for H among
the other substituents, or 2,907 arrangements. Each is exercised
with an up and a down wedge. StrictMath is used for the projection.

The priority order Br, Cl, F, H follows atomic number. Source labels
are recorded in OCL's drawing convention. The independent assertion
is conservation under explicit to implicit H replacement and opposite
configurations for opposite source wedges. The grid includes unusual
projections with an empty semicircle. It tests preservation of the
input drawing's assigned parity and makes no energetic assumption.
Throughout the grid OCL assigns definite CIP labels without a stereo
problem flag. For every projected pair the pin loses one configuration
by both routes, or 2,907 losses in 5,814 starts per route.

A second fixture uses a neighbouring carbon with Br and I. The shared
wedge belongs to that neighbour and its narrow end must stay there.
Both directions at both centres, both copy routes and four source helper
levels cover 32 copies. Only the centre losing H can change on the pin.

## Verification

The two tests passed twice on 8b796f0e and on 2026.12.2 and 4a80692d.
Both corrected assertions failed on each original build. The isolated
graphedit-001 and graphedit-002 snapshot changes retained the observations.
The isolated graphedit-003 parity-based change passed corrected checks on
the pin and snapshot, including all 11,628 single-centre copies.
The earlier wedge-direction-only candidate failed the projection test.
For example, directions 0, 30, 90 and 60 degrees inverted both labels.

Run the integrated suite with `python3 scripts/project.py test-java`.
For an isolated corrected classpath, compile a separate copy of this
test with `PIN = false`. No accepted observation is rewritten.
