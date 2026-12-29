# Sketch correction interactions

[SketchInteraction](../validation/differential/SketchInteraction.java)
checks every subset of the three corrections in sketch-group-002.
The [individual record tests](sketch-records.md) isolate causes and
the [development CCD study](ccd-sketch.md) covers stored molecule
drawings. This panel combines growth, local absolute stereo, isotope
and map labels, atom lists and reaction-coordinate limits. No external
data or desktop services are used.

## Construction and checks

An alanine peptide has five heavy atoms per residue plus a terminal
oxygen. Replacing the last alanine with glycine removes one heavy atom.
Replacing an alanine with serine adds one. The seven drawings have 11,
255, 256, 257, 511, 512 and 513 atoms. Carbon-13 labels the first alpha
carbon. At this center the bonds to N, side chain and carbonyl carbon
are clockwise in index order in the downward-positive drawing. The
side-chain wedge points out, giving parity 1 with absolute assignment.
Each drawing is also tested with an inclusive or exclusive O/S list on
the terminal oxygen. That checks fragment propagation when the reader
combines components.

Each peptide accepts a proton from hydronium at its N terminus, giving
a charged peptide and water. This is a balanced drawing with implicit
hydrogens. Every heavy atom is mapped, starting at 301 for the peptide
and using 1200 for the water oxygen. Two participants are required on
each side in the original order. Independent comparisons check indexed
elements, charges, isotopes, maps, absolute stereo type, atom parity,
query flags and lists, bond endpoints and order. The OCL IDCode
comparison is supplementary. Startup controls change the charge, map,
isotope, wedge and fragment status one at a time. All five changes must
be detected.

Each of nine layouts spans 4,000 units horizontally before scaling.
An x origin of 28,457 puts the product's rightmost atom at 32,457 and
the right edge of its chiral marker exactly at 32,767. The next origin
exceeds the signed range by one. At 28,767 and 28,768 the atom itself
reaches and crosses the boundary. The other cases include negative
coordinates, high positive offsets and a 50,000-unit vertical shift
between sides. The raw reaction bytes are inspected independently of
the OCL reader. Both plus signs and the arrow must separate adjacent
participants horizontally. The two chiral markers must retain their
dimensions and sit beside their molecules within the one-unit
integer truncation bound. A box wrapped entirely to negative coordinates
can have the right width and still be misplaced.

The reaction writer must leave the input coordinates unchanged. The
decoded coordinates must agree with a common translation and positive
scale, allowing a float unit in the last place per stored endpoint and
propagating the two endpoints used to measure scale. This tests shape
and orientation without prescribing the writer's internal offsets.

## Results

The first two columns check round trips. The third checks raw reaction
rectangles even when the reader fails. Full passes include all passing
molecules plus reactions that meet both requirements.

| Build | Molecules / 21 | Reactions / 63 | Rectangles / 63 | Full / 84 |
| --- | ---: | ---: | ---: | ---: |
| Parent 4a80692d | 0 | 21 | 21 | 9 |
| 001 only | 9 | 21 | 21 | 18 |
| 002 only | 0 | 27 | 63 | 27 |
| 003 only | 0 | 49 | 21 | 21 |
| 001 + 002 | 9 | 27 | 63 | 36 |
| 001 + 003 | 21 | 49 | 21 | 42 |
| 002 + 003 | 0 | 63 | 63 | 63 |
| Pooled b2eb28f26 | 21 | 63 | 63 | 84 |
| union40 on 80ffdd15f | 21 | 63 | 63 | 84 |

The pin 8b796f0e and release fca222ea matched the parent exactly.
The three isolated heads were 986441c46, 939fe5b76 and 899442d7a.
The two reader changes were tested together at c2f8e5125. The other
pairs applied the relevant reader diff to 939fe5b76 without fuzz.
Changed Sketch classes were compiled for Java 8 against the parent.

The reader-only patches left all serialized bytes unchanged. Every
variant containing 002 produced the same set of byte digests. Exactly
42 reaction records changed, all with failed original rectangle checks.
Every case passing in any subset remained a full pass with identical
bytes in the pooled and union builds. The pooled Sketch source and
union40 copy are identical. Their agreement checks integration with
other changes. It is not a second implementation of the format.

No semantic interference was detected in this panel. An old reader
still fails on larger molecules and can still lose standalone absolute
stereo. New readers alone cannot recover a reaction already written
with wrapped object bounds. The results concern these OCL-generated
drawings, without conclusions about external viewers, severely crowded
layouts, general query serialization, larger index limits or frequencies
in real datasets.

## Reproduction

Use Java 21. Put any compiled replacement classes first on the classpath
before the parent jar. Each row reports the atom count, case name,
round-trip status, rectangle status and SHA-256 of the serialized bytes.
A dash in the rectangle field identifies a standalone molecule.
The probe keeps failures visible for baseline comparisons. Apply the
final assertion to the corrected builds.

```sh
java -ea -Xmx1g -cp "$CLASSPATH" validation/differential/SketchInteraction.java > panel.txt
sha256sum panel.txt
awk '$3 != "ok" || ($4 != "-" && $4 != "ok") {bad++} END {exit (NR != 84 || bad)}' panel.txt
```

Two fresh JVM captures per parent, pooled and union build agreed.
For LF-terminated output the parent hash is
`3a800ccf63213d5101ba72093c41a8257ebf5a12a04480d72dbc39dfd6776c95`.
Both corrected hashes are
`485d3ad23831e6498a5adbb5126c5b94b8c4df88226401227e564ee9b4eb88af`.
