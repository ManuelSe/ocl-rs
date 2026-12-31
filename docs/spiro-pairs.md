# Two substituted rings at a spiro center

[PR 352](https://github.com/Actelion/openchemlib/pull/352) was opened on December 31.

Use ring sizes 4–7 independently. Each ring has CH(X) on either
side of the shared carbon. X is F on one ring and Cl on the other.
For each pair of sizes, mark all four sites and the junction with
@ or @@, use both closure orders and write either ring first.
These are synthetic graph configurations. No claim is made that
every drawing is physically accessible.

At an incoming site the order is junction, X, chain, hydrogen.
At the closing site it is chain, junction, X, hydrogen. This is
an even cycle. Thus each pair of marks can be compared directly.
Changing the order of the two ring digits inverts the junction
marker. Exchanging both pairs of bonds preserves the orientation
at the junction. If the digit order is held fixed, changing the
first written branch alone swaps only the two opening bonds and
inverts the junction. The halogens prohibit any graph
automorphism exchanging rings. Within either ring the two paths
can be exchanged with inversion of the junction. These are all
the possibilities since fixing each path fixes every atom.

If either pair is equal the junction has no independent state.
Sort the two marks within each ring. There are eight such classes.
With both pairs opposite, each sorting swap inverts the marker.
Two classes remain, distinguished by the resulting junction sign.
Reflection inverts every marker. A matching pair cannot coincide
with its reflection. When both pairs differ, restoring their order
requires two swaps, leaving the junction inverted. All ten classes
are chiral. Expect 160 classes in 2,048 drawings. Test this partition
independently of CIP priorities. Compare the IDCode before and after
decoding, the isomeric SMILES round trip and the molecular chirality.

The first checker treated a branch exchange at fixed digit order
as a whole-ring exchange. That error split 32 classes in both
RDKit and OCL. Keep the omitted branch sign as a negative control.

As a separate symmetry control, take equal ring sizes and F on both
rings. Ring exchange is now allowed. Sort both pairs as before,
then sort the pair of rings. A whole-ring exchange has even parity.
The unordered pairs of states (00, 01, 11) give six choices, with
two signs for the 01/01 pair. Only 00/11 is its own mirror. Expect
seven classes per size, one meso and three mirror pairs.

## Expanded range

The follow-up uses all sizes from 3 through 10. For each configuration
the same class must survive IDCode decoding and writing and reading
isomeric SMILES. All three readings must have the predicted number
of stereocenters and the correct molecular chirality.

| Rings | Drawings | Predicted classes | Pin | Isolated and combined changes |
| --- | ---: | ---: | ---: | ---: |
| Equivalent F/F | 1,024 | 56 | 48 | 56 |
| Different F/Cl | 8,192 | 640 | 640 | 640 |

[Standard InChI via RDKit 2025.09.3](../scripts/spiro_pairs.py)
agreed with the predicted partition on every row. Sanitization is
performed before conversion with the original tags retained. RDKit
canonical SMILES cleanup itself discards the junction tag on the
equal-ring panel, so it cannot be used as the independent reference.
Omitting the branch sign splits 16 equal-ring and 128 mixed-ring
classes in this expanded set.

**spiro-001** groups two failures in the same symmetry decision.
The pin drops the junction in 256 drawings, merging one pair of
enantiomers for each size. The three-membered rings also produce
32 incorrect meso assignments in this group. Separately, 112
drawings of the 00/11 configuration at sizes 4–10 are reported as
known enantiomers. A reflection followed by ring exchange can match
the local signs. Since the two signs within one ring agree, its
directions can be swapped to restore the junction orientation.
This improper symmetry does not require a plane of symmetry.

## Coordinate and compatibility controls

[Integer coordinates](../scripts/spiro_frames.py) for 64 four-membered
examples give an independent check. Enumerate graph automorphisms
preserving elements, all squared distances and the sign of a nonzero
volume. Compare the reflected coordinates in the same manner.
The [Java reader](../validation/differential/SpiroFrames.java)
builds the graph directly. Moving the junction to every index and
warming six different helper levels left the outcomes unchanged.
The corrected comparison gives seven F/F classes with one meso
class and ten chiral F/Cl classes.

The isolated correction at 4ffa00280 on 4a80692d and the combined
comparison agreed. The unchanged pin, release, parent, master
46b34fc3 and previous combined build agreed separately. All seven
builds matched across assertion modes. Each of 196 related tests
kept its outcome within each paired build and assertion mode.
With original pin expectations five editor outcomes varied across
assertion modes on both combined builds. They passed with the
editor correction's corresponding expectations.

All old codes were re-encoded identically by the changed reader.
The lost junction configurations remained unknown. In the reverse
direction the old library dropped 256 junction assignments when
writing the corrected codes again. This compatibility risk remains
open for upstream review. No frequency estimate in real collections
is implied. The proposed check is restricted to simple saturated
ring paths with absolute adjacent carbon centers and one terminal
substituent per site. Relative groups and more complex rings remain
outside this evidence.

## Reproduction

Compile SpiroPairs, SpiroFrames and ReadCodes from validation/differential
against the pin. Set BEFORE and AFTER to classpaths containing the
drivers and one library each. Use the comparison Python environment.

```sh
mkdir -p before after
for group in equal pairs
do
  python scripts/spiro_pairs.py "$group" >"$group.txt"
  java -ea -cp "$BEFORE" SpiroPairs <"$group.txt" >"before/$group.tsv"
  java -ea -cp "$AFTER" SpiroPairs <"$group.txt" >"after/$group.tsv"
done
python scripts/spiro_pairs.py before after | cmp - reports/spiro-pairs.json
python scripts/spiro_frames.py >frames.txt
java -ea -cp "$BEFORE" SpiroFrames <frames.txt >before.geom
java -ea -cp "$AFTER" SpiroFrames <frames.txt >after.geom
python scripts/spiro_frames.py before.geom after.geom
java -ea -cp "$BEFORE" ReadCodes <after/equal.tsv | sort | uniq -c
java -ea -cp "$AFTER" ReadCodes <before/equal.tsv | sort | uniq -c
```

## Which step loses the junction?

[Molfile exchange](../reports/spiro-files.json) retains both versions
of each drawing. With a fixed coordinate seed, write V2000 and V3000
directly and repeat after encoding and decoding the native IDCode.
Capture the IDCode, chirality and center count before and after writing
and after reading each file. Pass the exact file to Standard InChI
through MolBlockToInchi. Compare with the original marked input. For
the affected class also compute the result after deleting just the
junction mark.

| Standard InChI matches among 9,216 structures | V2000 | V3000 |
|---|---:|---:|
| Pin, direct | 9,216 | 9,216 |
| Pin, through IDCode | 8,960 | 8,960 |
| Isolated correction, direct | 9,216 | 9,216 |
| Isolated correction, through IDCode | 9,216 | 9,216 |

All 256 losses per format agreed exactly with the deliberately
unspecified input. The native readback comparisons alone missed
this loss. A drawing with its wedges still intact can carry more
information than its IDCode. This result concerns the same
spiro-001 discrepancy. All combined captures were byte-identical
to the isolated correction. Both assertion modes agreed throughout.

The report retains warnings including 1,120 ambiguous stereo messages
per format and route. V3000 enhanced stereo was ignored by the external
reader. The cases use absolute stereo only. Agreement here cannot
validate relative group semantics.

Compile validation/differential/SpiroFiles.java against the pin.
Concatenate the equal and pairs input lists in that order. Run
SpiroFiles with no argument and again with the argument `decoded`.
For each of source, fixed and combined, save stdout as
`BUILD-ea.tsv` and `BUILD-da.tsv` according to assertion mode. Prefix
the second route with `decoded-`. Supply their directory and the probe
source to the checker.

```sh
python scripts/spiro_files.py "$DIR" validation/differential/SpiroFiles.java | cmp - reports/spiro-files.json
```

## Substituent and ring variants

The [scope check](spiro-variants.md) tests 48 equivalent-ring
families and 48 corresponding unequal-ring families. Across 12,288
drawings, symmetry and Standard InChI agreed on 816 classes.
The pin gave 768, collapsing one enantiomer pair per equivalent-ring
family. The proposed correction recovered all 816, changed 1,536
identifiers and corrected the 832 mistaken chirality assignments.
All 6,144 unequal-ring controls were unchanged. Native and SMILES
readback agreed within each build. The combined tree and isolated
correction gave byte-identical outputs. This extends the evidence
for the same discrepancy.

Generate the list with `python scripts/spiro_variants.py`. Run
SpiroPairs on that list for the pin, isolated correction and combined
build using assertions on and off. Name the six captures source,
fixed and combined with suffixes -ea.tsv and -da.tsv. Use the
[report](../reports/spiro-variants.json) to check the comparison.

```sh
python scripts/spiro_variants.py "$DIR" | cmp - reports/spiro-variants.json
```
