# Stereochemistry in external reaction files

Run `python3 scripts/project.py test-java` after setup. The fixtures are
synthetic. They test file semantics without a claim of reaction feasibility.
The earlier [substitution records](reaction-files.md) cover other properties.
No example relies on the reaction-centre flags discussed in
[reaction-003](reaction-audit.md).

## Independent connection tables

[ReactionStereoAuditTest](../validation/java/src/test/java/ReactionStereoAuditTest.java)
assembles original V2000 and V3000 RXN text directly from fixed coordinates,
edges, atom maps and stereo fields. Each side contains two participants in
opposite order to the other side. The comment contains no OCL code.
Each tetrahedral participant has the following atoms, with implicit H at
each carbon. The drawing uses the file's positive y direction upwards.

| Map | Atom | x | y | Neighbours by map |
|---|---|---:|---:|---|
| 19 | C | −1 | 0 | 3, 11, 7 |
| 3 | C | 1 | 0 | 19, 13, 5 |
| 11 | Cl | −2 | 1 | 19 |
| 7 | F | −2 | −1 | 19 |
| 13 | I | 2 | 1 | 3 |
| 5 | Br | 2 | −1 | 3 |

* With both Cl and I on solid wedges, implicit H points away. Priority at
  the left centre is Cl, F, C, H. The first three run anticlockwise, hence
  S. On the right I, Br, C run clockwise, hence R. Each dash reverses
  just its own centre. For index-based parity, count swaps from each
  priority order to ascending file indices, keeping H last.
* For the alkene add 40 to each map, shift x by seven, remove both H
  and use a double bond between the carbons. With Cl and I above the
  double bond the configuration is Z. Exchanging the two right-hand
  y positions gives E. Raw parity inverts when the higher-priority
  halogen has the higher atom index on exactly one end.
* Independently check elements, all edges, bond orders, charge and H
  counts by map. The two encodings use 720 atom permutations and all eight
  configurations, giving 11,520 records. Product configurations cycle
  through retention and changes at one or more stereo elements. Bond
  line order also varies. For 256 source and target combinations covering
  every configuration pair, compare both the rewritten tables and the
  default reader's embedded-code path. Recheck the original reaction
  after writing. Coordinates may be rescaled.
* A further 200 V3000 inputs and their V3000 table round trips check
  STERAC and STEREL membership, including the relative hand of the two
  centres. Their specific drawn hands are observations of this encoding.
  Inverting both together would preserve the relative relationship.
  Four crossed-bond records require unknown double-bond parity regardless
  of the depicted E or Z geometry, including both writer paths.
* In each version reversing a single wedge or exchanging one pair of
  alkene ligands must fail the unchanged expectation and pass the
  corresponding inverted one. In an isolated mutation of the pinned
  reader, decoding CFG=1 as down failed four tests. The crossed-bond
  control remained green.

## molfile-002 · Larger relative group lost on V2000 export

[RacemicGroupAuditTest](../validation/java/src/test/java/RacemicGroupAuditTest.java)
sets up three stereocentres with a singleton AND group followed by a
two-centre AND group. The
[writer](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/MolfileCreator.java#L99-L125)
stops counting at the first qualifying atom. The
[bond logic](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/MolfileCreator.java#L244-L251)
explicitly aims to retain the largest AND group. Instead the singleton
gets the wedge while the pair gets two independent “either” codes.
The OCL reader places those centres in separate groups, losing the
constraint on which configurations can occur together.

The proposed correction counts all eligible atoms and retains the first
group if tied for largest. A trial simply removing the early exit failed
the interleaved tie control. For groups A, B, B, A it retained B in place
of A. All 16 wedge patterns now preserve A. For unequal groups the
comparison checks raw bond fields, the reconstructed group partition and
relative parity in MOL and RXN tables. Seven helper settings and eight
patterns cover 56 singleton-first cases. Controls cover a single group,
other singleton positions, independent groups and V3000. This V2000
convention still cannot retain several independent multi-centre groups.

## rxn-002 · Multi-digit V2000 participant counts

[ReactionCountAuditTest](../validation/java/src/test/java/ReactionCountAuditTest.java)
gives opposite tetrahedral hands to the two sides and forces the table
reader with `ignoreIdCode=true`. The
[writer](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/RXNFileCreator.java#L68)
always prepends two spaces. The reader takes columns 1–3 and 4–6.
Thus ten reactants with one product are read as one and zero. Format each
integer at width three with the root locale. Each side was varied through
10, 11, 99, 100, 101 and 999, plus 10 on both sides. Controls cover digits
1 through 9 and V3000. Both corrected count tests also passed on 4a80692d
with `-Duser.language=ar -Duser.country=EG`. The three-column check makes
no claim about counts over 999.

## Verification and limits

All ten observation tests passed twice on 8b796f0e and once on 4a80692d.
In temporary copies set the two `PIN` constants to false and compile each
isolated writer with `javac --release 8`, placing its classes ahead of
the matching jar. The two witnesses failed before corrections on each
build. The corrected group tests passed 3/3 with the molfile change and
the count tests passed 2/2 with the RXN change. All ten passed together.
On both builds the extracted PR examples changed from false to true
and from 1/0 to 10/1 respectively. The discrepancies remain under review.
The panel excludes arbitrary query atoms, alternative chiral-flag
conventions, catalytic agents and absolute coordinate accuracy.
