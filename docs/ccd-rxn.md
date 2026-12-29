# Mapped 3D amino acids in RXN records

The [panel generator and comparator](../scripts/ccd_rxn.py) use only
the two checksummed [CCD development files](ccd.md). The participant
structures are public. The reaction records, atom maps, retention and
inversion examples are synthetic. This exercise tests serialization
and does not establish a mechanism, yield or unique atom origin.

## Independent expectations

Use six pairs from the development split, ALA/DAL, SER/DSN, VAL/DVA,
LEU/DLE, PRO/DPR and ILE/DIL. A second participant on each side is
glycine, GLY. Compare the SDF coordinate fields, atom counts and chiral
flags to the intended inputs. The graph and ideal positions come from
the mmCIF reference in CCD source order. All participants are neutral.
Use valences four, three and two for C, N and O, respectively. Explicit
H atoms in the input are unmapped. Check the count attached to each
heavy atom using the original edges.

Assign maps 7, 999, 31, 11 and 13 to N, alpha C, carboxyl C, carbonyl
O and hydroxyl O. Start the side chain at 67, followed by 71, 73 and
79 as needed. Equivalent methyl branches keep a chosen correspondence.
The source row indices vary by component. Glycine uses 101 through 105.
Check each map once per side, its element, natural mass, charge, hydrogen
count and all mapped neighbors and orders. Participant comparison is
independent of position within each side.

At alpha C the priority order is N, carboxyl C, beta C, H. Carboxyl C
is compared as O, O, O. Even the serine side chain gives only O, H, H.
At isoleucine beta C the priority order is alpha C, ethyl, methyl, H.
Calculate the determinant of the first three positions relative to the
fourth. A positive determinant gives S and a negative determinant R.
Require both members of each mirror pair to have the same mapped graph
and opposite signs. The first member gives S, including the second
center in ILE. GLY has no stereocenter. Check the absolute stereo type
and the CIP labels independently of the atom indices.

For decoded 3D records the heavy neighbors are compared relative to
the center, which is inside the reference tetrahedron. This preserves
the sign without using the position of any particular H in OCL's
hydrogen ordering. The fixed fixtures require determinant magnitude
above one cubic coordinate unit before interpreting a sign. Absolute
distances are outside this check. Flipping both Y and Z at molfile
import and applying positive scaling preserve handedness.

## Metamorphic and negative controls

The two input versions, six pairs, two choices of starting hand,
retention or inversion, two ordering choices and three rigid transforms
give 288 external RXN records. Reverse atom and bond row order together
with participant order on one side. Exchange the reversed side in the
other ordering. Use original coordinates, a quarter turn about Z plus
translation, and reflection of X. Only the reflection changes the signs.
Each successful read checks 672 assigned centers across the panel.
Reject seven independent product mutations affecting a map, CIP label,
charge, H count, edge list, ESR type or signed volume.

[The Java driver](../validation/differential/CcdRxn.java) reads the
original tables without an OCL comment. After writing both versions,
check the source again for changes to captured fields. Force each
table read with `ignoreIdCode=true`. Also read normally to exercise
the embedded code. That path requests 2D coordinates, with ordinary
H implicit. Separately decode the comment with
`ReactionEncoder.decode(code, false)` to retain 3D coordinates and
explicit H. The latter distinction follows
[IDCodeParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParser.java).
Every read checks the same maps, connectivity and configurations.

## Results

Each entry below counts matched reactions in a fresh JVM. Both runs
for each build were byte-identical. The two paths within each column
are listed in V2000 and V3000 order where relevant.

| Build | Input / after writing | Rewritten tables | Default reader | Direct 3D comment |
| --- | --- | --- | --- | --- |
| Pin 8b796f0e | 288 / 288 | 288 / 288 | 0 / 0 | 0 / 0 |
| Pin with #248 alone | 288 / 288 | 288 / 288 | 288 / 288 | 288 / 288 |
| Comparison 4a80692d | 288 / 288 | 288 / 288 | 288 / 288 | 288 / 288 |
| Combined c67b5174 | 288 / 288 | 288 / 288 | 288 / 288 | 288 / 288 |

The pin reported ArrayIndexOutOfBoundsException in all 1,152 embedded
observations per JVM. All were retained. The isolated change was the
ReactionEncoder diff from the first parent of merge 6d2e59e1 to that
merge, applied to the pin. All three successful builds produced the
same raw observations. This extends the evidence for the already merged
[reaction-005](reaction-3d.md). No new discrepancy was observed.

## Reproduce

Use Java 21, Python 3.11 or later and Gson 2.11.0. Supply the checked
development directory and a new local output folder. The driver keeps
the generated inputs, per-build records, errors, audit outcomes and
hashes there. Review the counts even when the process completes normally.
The standalone panel adds no coverage-agent or fast-suite counts.

```sh
python3 scripts/ccd_rxn.py "$CCD_DEVELOPMENT" "$OUTPUT" "$GSON" "$PIN" \
  --candidate isolated="$PIN_WITH_248" --candidate comparison="$COMPARISON" \
  --candidate union="$COMBINED"
```

The input SHA-256 was
`f710dc157dbd4513dac1e5903bc04f7c4ef295d41c8aa1e793ce2e0564839916`.
The pinned capture was
`04fd5595ddbd84bba70fe45189065966120c907b09a42ed83dd299807d351a1d`.
The three matching captures were
`d578abd7e5503c914d69a69b7021eb750738dfd60b4b78db9ddb46dd6d9737e5`.
