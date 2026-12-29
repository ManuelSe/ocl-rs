# Coordinate record grouping and order

**Keep pdb-007 and pdb-008 together at S3-B.** The two changes have a
semantic dependency in mixed groups. Applying only the first can cause
a previously separate non-water record to be returned as solvent. Both
changes together preserve the mixed group and its edges in this panel.
This review is limited to synthetic input records and the library's
current grouping rules. No general water assignment policy is inferred.

[CoordinateGroups](../validation/regression/CoordinateGroups.java) extends
the [two-record checks](pdb-assembly.md) through the public parser and
`PDBFileEntry.extractMols`. The inputs contain one generic ATOM record A,
zinc Z, generic HETATM oxygen O, HOH oxygen W and a distant HOH record D.
The labels are stable under changes of serial number. Every extraction
must preserve each record exactly once, including serial, element, residue
name and number, chain and position. The independent coordinate comparison
accounts for inversion of y and z on input. The 1e−6 Å tolerance allows
floating-point parsing error and is well below the 0.001 Å input precision.

## Mixed records

O has two nonzero offsets from Z. Their squared lengths sum to
1.26² + 1.68² = 2.10² Å². W has a single 2.10 Å offset on the third
axis. D is 7 Å away and must survive as a separate solvent record.
A is either distant or at the opposite offset to O. The latter gives
one ATOM and two HETATM neighbors at Z. The implementation counts distinct
neighbors before reassigning groups. The HETATM majority leaves Z
eligible for grouping with O and W.

There are six permutations of Z, O and W, two positions for A, reciprocal
CONECT records or inference alone, both extraction flags independently
toggled and forward or reversed parsed record lists. The 192 cases check
group membership, the existing detached flag, and the endpoints, type,
order and uniqueness of each zero-order edge. With A distant, O, W and Z
should form one non-solvent group. With A close, the joined view also
contains A while the detached view retains the O, W, Z group and its flag.
The water-assignment switch is a negative control because there is only
one ATOM record.

| Implementation | Mixed group discrepancies out of 192 | Entire O, W, Z group in solvent |
|---|---:|---:|
| Pin, release or parent | 96 | 24 |
| pdb-007 alone | 48 | 48 |
| pdb-008 alone | 72 | 0 |
| Both, isolated | 0 | 0 |
| Both, combined build | 0 | 0 |

For example, assign increasing serial numbers to A, W, O, Z and D with
A distant. On the parent, O is separate and W and Z go to solvent.
With pdb-007 alone, O is merged, but W still occupies the first slot
and all three records go to solvent. That path skips bond construction.
With pdb-008 alone, the W and Z edge is recovered but O stays separate.
Together they restore both recorded edges. The source comments on group
merging explicitly describe moving connected water to the other group.
Upstream revision 5d219d811 retained this handling while adding the
metal exclusion. Classification by the assigned key implements that
choice without changing the residue labels.

## Exclusion controls and remaining limit

Replacing O and W by just one of them gives a tie between one ATOM and
one HETATM neighbor. The source explicitly assigns this metal to the
ATOM group when the count is at least equal. Z stayed with A in all 192
controls on every build. These controls permute all three serial numbers
for both choices of the remaining HETATM and repeat the four flag and
ordering variations. ATOM lines still precede HETATM lines. Cases with
nonmonotone numeric serials characterize the parser's behavior only.

A separate ambiguity survives in the other record's classification.
With A at serial 2 and inferred connections only, the joined extraction
of Z, A, W in numerical order includes W in the A group. Exchanging
the serials of Z and W keeps W in solvent. For O the detached group
can also lose its attachment flag. The same outcomes occur before and
after the proposals. Reciprocal explicit records plus the inferred
connections remove this difference on the tested inputs.

The metal assignment itself is consistent. When the A edge is processed
first, a subsequent contact sees an already assigned group and takes the
join or detach branch. When the HETATM edge comes first it instead sees
the metal exclusion. The expected precedence of these two rules for an
additional record is unclear. The probe preserves the observed difference
as a review point. Neither patch attempts to decide this policy.

## Replay

Use Java 21 and a classpath for the build under review.

```sh
java -ea -cp "$OCL_CP" validation/regression/CoordinateGroups.java legacy
```

Use `assignment` for pdb-007 alone, `solvent` for pdb-008 alone and
`pooled` for the pair or the combined classpath. Only pooled mode
requires the intended grouping in every mixed case. The other modes
assert their respective discrepancy totals. All modes require intact
record metadata and the same observed exclusion controls.

Pin 8b796f0e passed its characterization twice. Release 2026.12.2,
parent 4a80692d, both single patches, the isolated pair and combined
550471aa6 passed their respective checks. The two application orders
produced byte-identical Java source and the overlays compiled with
`javac --release 8`. Requiring pooled behavior on the parent and on
each isolated member failed in the A, W, O, Z, D example above, each
with a different grouping. This is additional review evidence only.
