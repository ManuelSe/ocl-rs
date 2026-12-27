# Macrocycle template closure

`RingTemplateTest` covers inventor-002, a separate cause of the two
shorter-ring failures in [large molecule stereo](large-stereo.md).
The proposed change affects the template table in
`CoordinateInventor.createLargeRingFragment`. The issue is under review.

## Geometric oracle

In an isolated carbon cycle each successive edge is drawn with length
one in layout units. An undistorted simple ring has a unit closing edge
and the sum of signed turns has magnitude 360°. For two successive edge
vectors the signed turn is atan2(cross, dot). The tests sum these angles
in ring order. The 1e−9 tolerance in turns and unit lengths accommodates
floating-point trigonometry over at most 31 edges. It is unrelated to
physical bond lengths in a 3D conformer.

Template edges turn by ±60° plus a common correction. A Z bit preserves
the sign of the base turn and an E bit switches it. With the orientation
chosen for positive total rotation, r positive and l negative base turns
require a correction of (360° − 60° × (r − l)) / (r + l) per edge.
The unit vectors must also sum to zero. Total rotation alone is
insufficient.

| Ring size | Evidence from the table and proposed correction |
| --- | --- |
| 15 | Base totals 300° and 540° require +4° and −12° respectively. |
| 21 | Totals 540° and 180° require −60°/7 and +60°/7. The second pattern still misses closure by 5.28 units with the corrected turns. The binary comment corresponds to 0x952A5, which closes. |
| 22 | 0x1066D9 gives 240°. The documented bits give 0x2066D9 and a closed ring. |
| 24 | Fifteen zero entries describe alternating left and right turns with no net turn. They can be selected for an all-E polyene. Removing them lets the remaining template or regular layout handle it. |
| 25 | The 300° base sum requires +2.4° per vertex. |

The pin already corrected analogous signs for other sizes in upstream
commits 65e296c5 and 5c3d243b. The candidate was checked by summing unit
vectors and turns for all 92 remaining patterns. Each closes in one turn.

## Executable checks

* `closureStereo` reproduces the changed E to Z assignment at 15 atoms
  and the unassigned 25-atom case. The closing lengths exceed 5.4 and
  6.4 respectively on the pin. The expected E follows from the two
  oppositely directed slashes leaving the double-bond endpoints.
* `winding` checks the second 15-atom pattern and first 21-atom pattern
  on examples where the pin makes two full turns.
* `masks` covers a 21-membered E,E diene and two equivalent traversals
  of a 22-membered all-Z pentaene. Only one traversal of the latter has
  distorted edges on the pin.
* `fiveTrans` reproduces a bond longer than 19.9 units at 24 atoms.
* `controls` checks E and Z at twelve ring sizes, including unaffected
  templates at the same sizes as the affected pentaenes.

## Verification

On 8b796f0e, 2026.12.2, 4a80692d and the combined review build through
wave 192, the four affected methods switched exactly as expected when
the pin tests were compared to a temporary copy with `PIN = false`.
The change worked alone and alongside inventor-001. Applying the two
patches in either order produced identical source. The Java 8 example
printed Z before and E after in every build. The offline Maven check
passed all 52 methods. All 89 adjacent and focused checks passed on the
pin, with inventor-002 alone and with both changes.

A supplementary pin sweep checked 5,202 monoene, diene and triene
layouts at sizes 15, 21, 22, 24 and 25. This included different bond
positions, both geometries, conjugation and repeated monoene controls.
Another 8,246 layouts covered four through six double bonds for 22-atom
all-Z and 24-atom all-E inputs. Bond lengths or turns were distorted in
2,000 and 68 cases respectively before correction and in none afterwards.
Both runs preserved the requested stereo assignments in these sweeps.
The E/Z changes in the closure-digit examples above require separate
checks. The evidence concerns isolated ring drawings and says nothing
about the synthetic accessibility of every polyene.
