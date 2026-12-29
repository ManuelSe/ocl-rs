# Shape coordinates and Flexophore distance records

The independent checks support **S3-A** for both diagnoses. Labeled
coordinates and the contents of saved distance histograms can change
silently. The measurements below use synthetic inputs. They cannot
estimate how often either issue arises in a compound collection.

## shape-009

The [CCD panel](ccd-shape.md) excluded isotopes. To complement the
[shape record checks](shape-handler.md), `ReviewPhysical` uses three
tetrahedral carbons with four distinguishable substituents each.

| Index | Substituents in priority order | Assigned distances from carbon in Å |
| --- | --- | --- |
| 0 | Cl, F, D, H | 1.78, 1.36, 1.09, 1.10 |
| 1 | F, T, D, H | 1.36, 1.08, 1.09, 1.10 |
| 2 | I, Br, Cl, F | 2.14, 1.94, 1.78, 1.36 |

The distances label the test inputs. No equilibrium geometry or physical
isotope effect is inferred. Assign the four unit vectors proportional to
(1,1,1), (1,−1,−1), (−1,1,−1), (−1,−1,1). Every pair has dot product
−1/3. For radii r and s the squared separation is r² + s² + 2rs/3.
The determinant of the first three vectors is positive. Reflecting x
changes its sign while leaving all distances unchanged. Each reflected
fixture is deliberately tested against the other sign and must fail.
The second pose applies a quarter turn around z followed by translation
(0.31, −0.43, 0.28) Å.

Every case uses both mirrors and all 120 atom insertion orders. Labels
come from elements and masses. The checks use Cartesian vectors,
determinants, distances and connectivity independently of canonical
identity. Direct updates use an absolute tolerance of 1e−10 Å. Small
serialized coordinates use 0.003 Å for 13-bit quantization, as in the
earlier fixtures. These limits do not cover larger coordinate ranges.

The output groups by molecule index and path number. Path 0 writes
both poses, checks repeated encoding and source volumes, then verifies
Gaussian element references and both conformer accessors. Paths 1
and 2 move the first volume to the second pose using a molecule and a
conformer respectively. Path 3 uses public conformer-set preprocessing,
serialization, decoding and the returned inverse transformation.

| Build | Two-pose failures / 720 | Molecule update / 720 | Conformer update / 720 | Inverse replay / 720 |
| --- | ---: | ---: | ---: | ---: |
| Pin and parent | 698 | 480 | 480 | 718 |
| shape-009 alone | 0 | 0 | 0 | 240 |
| shape-009 with shape-007 | 0 | 0 | 0 | 0 |
| shape-009 with shape-group-006 | 0 | 0 | 0 | 0 |
| Combined | 0 | 0 | 0 | 0 |

On the parent, 688 two-pose failures first showed wrong element
references and ten first failed handedness. Both update methods failed
every isotope case. The hydrogen-free controls passed those updates.
The remaining 240 inverse replay failures on shape-009 alone all occur
on index 1. Only C and F contribute atomic Gaussians there. With tied
projections the final Z turn can be missing from the returned rotation.
The independent [shape-007 correction](pharmacophore-vectors.md)
restores those poses without changing the storage fix. Keep that
distinction in any claim about restoring original coordinates.

## disthist-004

The [earlier tests](flexophore-entities.md) exercise codec boundaries.
`ReviewHinge` instead generates six mutually consistent point distances
in each of 100 frames. Two arms of length 20.25 Å share a pivot. The
moving endpoint traces a circle with prescribed chord d from the fixed
endpoint. The fourth point is 3.7 Å above the fixed endpoint, normal
to the circle. The two variable distances are d and √(d² + 3.7²).
The other distances are fixed. This is a kinematic model of four
centers. No force field, conformer population or molecular assignment
to the four node labels is assumed.

Frame i uses d = 3.25 + 0.5(i mod n) Å. No point pair is on a bin
boundary. Distances are below 40 Å. With 100 frames each count equals
its percentage. All 80 bins on each edge from
`MultCoordFragIndex.getDistHist` must agree with the analytic counts.
The same checks run after a rigid movement and reversal of frame order.
Every graph is then encoded through DescriptorHandlerFlexophore for
each of the 24 node permutations. Checks include reverse edge access,
node labels, string and byte decoding, and stable re-encoding.

| Occupied bins on the two moving edges | Parent round trip | Corrected round trip |
| --- | --- | --- |
| 1/1, 62/59, 63/60 | 72 exact | 72 exact |
| 64/61 | 24 changed silently | 24 exact |
| 65/62, 68/65, 73/70 | 72 rejected | 72 exact |

The pin and parent wrote identical records. The isolated and combined
builds also agreed byte for byte. The first 72 records were identical
across all builds. The old reader rejected all 96 extended records.
The corrected reader still returned 24 changed graphs and 72 failure
objects on old dense records. **Both handlers advertise version 5.0.**
Version alone cannot establish reader compatibility. Coordinate the
reader rollout or change the format version before distributing extended
records. Regenerate affected legacy data from its source.

## Reproduction

Use Java 21 and Bash from the project root. PIN, BASE and UNION are
absolute paths to local OCL JARs at 8b796f0e, 4a80692d and
d179ee18c437a2ed8fc58130a58a7689c6e7ae14. PARENT is a local OCL checkout
containing the specified commits. Each overlay uses only changed source
files from its immutable revision. Run without shell fail-fast mode.
A nonzero driver exit records any discrepancy, including the pin,
parent, isolated inverse and two mixed reader checks above. The drivers
are outside the default JUnit and coverage runs.

```bash
d=$(mktemp -d)
javac -proc:none -cp "$BASE" -d "$d" validation/differential/Review{Physical,Hinge}.java
overlay() {
  mkdir "$d/$1"
  git -C "$PARENT" archive "$2" $(git -C "$PARENT" diff --name-only "$2^" "$2") |
    tar -C "$d/$1" -xf -
  javac --release 8 -proc:none -cp "$BASE" -d "$d/$1" $(find "$d/$1/src" -name '*.java')
}
overlay shape 03ce58902c3c198b82e26e63c6910a0e656dbc5f
overlay rotation 4372f3927ef29541dd37a3acd47ae913705a2e86
overlay group d6848919f0d86d6e6e77e8dbd8c59d8815b67af7
overlay hist f80aaec1e07518a96823c9faeca593061c58c6de
probe() {
  java -ea -Xmx384m -XX:ActiveProcessorCount=2 -cp "$d:$1" "${@:2}"
}
for cp in "$PIN" "$BASE" "$d/shape:$BASE" "$d/shape:$d/rotation:$BASE" \
          "$d/shape:$d/group:$BASE" "$UNION"; do
  probe "$cp" ReviewPhysical core
  probe "$cp" ReviewPhysical inverse
done
probe "$PIN" ReviewHinge write "$d/pin"
probe "$BASE" ReviewHinge write "$d/old"
probe "$d/hist:$BASE" ReviewHinge write "$d/new"
probe "$UNION" ReviewHinge write "$d/combined"
probe "$BASE" ReviewHinge read "$d/new"
probe "$d/hist:$BASE" ReviewHinge read "$d/old"
cmp "$d/pin" "$d/old"
cmp "$d/new" "$d/combined"
cmp <(head -72 "$d/new") <(head -72 "$d/old")
```
