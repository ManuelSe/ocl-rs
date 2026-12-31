# Methyl isotope assignments across mapped 3D reactions

Use valine, leucine and their D partners from the [CCD development
panel](ccd-rxn.md). A glycine participant on each side exercises the
multi-molecule coordinate decoder. The reactions are synthetic.
Every atom map on the heavy skeleton retains its element, mass, charge
and neighbours. Swapping the locations of the two terminal methyl maps
on the product moves the attached isotope with its map.

## Independent prediction

At valine Cβ the backbone carbon has neighbours N,C,H. At leucine Cγ
the corresponding carbon has C,H,H. Both outrank methyl H,H,H by
[atomic number before isotope mass matters](cip-audit.md). When the methyl masses differ
the heavier methyl ranks second and the lighter third. Hydrogen ranks
last. With equal masses the site has no R/S designation. The alpha
centre retains the priority order in the [unlabelled study](ccd-rxn.md).
The signed tetrahedron using the explicit H determines each prediction.
For 3D output the sign is independently checked relative to the centre.
The default embedded reader instead generates a 2D layout.

Cross both methyl locations with natural/13 and 13/14, plus equal
natural and equal 13 controls. Both equal cases must lack an R/S label
at the branch even with distinct maps. The existing alpha centre
makes the two methyl groups diastereotopic. With a single labelled methyl,
premature mass comparison swaps first and second, reversing R/S.
With both 13 and 14 it cycles the top three priorities, preserving
the descriptor. The latter is an important control because a correct
final sign alone cannot establish the ranking order.

## Results

Four components, six mass pairs, two CTfile versions, three coordinate
transforms, two atom and participant orders and two product assignments
give 576 records. Each row counts eight paths per record, including
the unchanged source after writing. One wrong-label path means both
sides have the predicted inversion at the branch alone. An exception
leaves that path without a label observation.

| Build | Matched | cip-001 | reaction-005 |
| --- | ---: | ---: | ---: |
| Pin 8b796f0e | 1,536 | 768 | 2,304 |
| Pin with #226 | 2,304 | 0 | 2,304 |
| Pin with #248 | 3,072 | 1,536 | 0 |
| Both changes | 4,608 | 0 | 0 |
| Upstream 46b34fc3 | 4,608 | 0 | 0 |
| Combined tree 18becf9a | 4,608 | 0 | 0 |

All six captures replayed byte for byte with assertions disabled.
The final three builds also matched each other. All 3,456 source and
after-writing pairs agreed field by field. Eight damaged copies
were rejected for mass, CIP, mapping, connectivity, hydrogen count,
stereo group, charge or geometry. The [run summary](../reports/ccd-methyl.json)
records the hashes. These are extensions of two merged fixes.
Only the development records named above were used.

## Reproduce

Use the [CCD preparation](ccd.md), Gson 2.11.0 and Java 21. In separate
copies of the pin apply the first-parent diffs of merges 9ecc2431d
(Canonizer) and 6d2e59e1f (ReactionEncoder), then both. For the recorded
runs each changed file was compiled with javac -proc:none against the
pinned JAR. The resulting classes were added to a copy with jar uf.
Repackaging may change the JAR hash. Compare the observation digests
and path counts. Use a new output directory.

```sh
python3 scripts/ccd_methyl.py "$CCD_DEVELOPMENT" "$OUTPUT" "$GSON" \
  "$PIN" "$CIP_ONLY" "$ENCODER_ONLY" "$BOTH" "$MASTER" "$COMBINED"
```
