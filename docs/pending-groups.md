# Whole-group inversion while a parity is pending

The same Cl–(CHF)₅–Cl chain gives two IDs if all five markers in
one AND group are reversed. Inverting every marker merely exchanges
the two represented alternatives. The OR case is checked separately.
A whole-group inversion of word 1 gives 30. Reversing the chain
exchanges left and right at each site, so the absolute configurations
are compared up to bit reversal and complementation. Words 1, 2, 5
and 6 represent four disjoint pairs.

[PendingGroupTest](../validation/java/src/test/java/PendingGroupTest.java)
covers both group types, seven helper settings and group renumbering.
On the pin, words 1 and 5 also change after a coordinate round trip.
[PR 357](https://github.com/Actelion/openchemlib/pull/357) fixes that
round trip in this panel. The whole-group split remains.

The middle parity depends on the distinction between the two arms.
Ranking withheld their known relative parities until the middle
parity was determined. The proposed change allows one extra pass
only when the regular ranking stalls. The highest rank with unanimous
known parity provides an orientation for that pass. Ranking progress
clears that temporary choice. No group membership or stored parity
is changed by the helper.

This S2-A case shares the PR 357 prerequisite with
[the S3-A anchor case](outside-groups.md). The two changes are
pooled as canonical-group-012. The earlier patch alone is unsafe.
The parent revision must be verified after merge. The combined
tree for this check is `44d57f6947e6c402c3d2ca97f433ce535159a92e`.
The 462 heads were integrated without a text conflict.

## Controlled comparisons

[PendingFrames](../validation/differential/PendingFrames.java) uses
3D chains with two through eight sites. For seven and eight sites
only reversal-symmetric masks are selected. All 416 failing whole-group
inversions among 20,736 drawings were corrected on the integration.
All 20,320 previously passing keys were unchanged. Using provisional
orientations immediately instead changed 96 passing keys. That version
was rejected. PR 357 in isolation retains 1,808 other order failures
before and after this change. The same comparison with PR 329 included
has none of those failures.

[TwoMasks](../validation/differential/TwoMasks.java) independently
inverts two disjoint nonempty groups on two through six sites. Of
45,192 assignments, 4,024 have indistinguishable middle arms in an
alternative and were excluded. The remaining 41,168 retain 32 failing
inversions in the integration. Complete resolution of relative stereo
is still open.

## Independent wedge checks

[Chain](../validation/differential/PendingProbe.java) and
[ring](../validation/differential/PendingRing.java) generators use
2D wedges. Controls include absolute sites, an unmarked site and a
separate singleton group. The two permutations use seeds 95 and 24.
The first also renames the groups. The reader enumerates whole group
inversions, permits both signs at an unknown site, and accounts for
atom order when extracting parities. Compare the sets under chain
reversal or reflection through the distinguished ring site. The
[reader](../scripts/pending_groups.py) verifies the entire frame
sequence. An earlier tally compared whole rows, counting cleared
error flags as changes to IDs. The counts below compare only the
ID field for that column.

| Panel | Drawings | Failures cleared | IDs changed | New failing rows |
| --- | ---: | ---: | ---: | ---: |
| Chains | 16,984 | 1,120 | 840 | 0 |
| Rings | 12,744 | 2,016 | 1,768 | 0 |

The same improvements were measured on the PR 357 parent and the
integration. No previously passing ID changed. The integration retains
112 singleton inversion failures and 224 flags in the ring sensitivity
group. In that group an alternative has opposed signs on mirrored
arms. The simple enumeration is insufficient to decide the pseudo-axis
cases. These are unresolved observations. The isolated patch retains
1,680 more chain flags and 320 more ring flags than the integration.

The bit values 1 and 2 mark group inversions, 4 and 8 the two atom
orders, 16 the coordinate round trip, 32 the represented set and 64
a repeated ID for different expected sets. Flag 99 combines four
of these. Residuals are recorded in the [report](../reports/pending-groups.json).

## Reproduction

Compile the four differential classes with
[RelativeOrbit](../validation/regression/RelativeOrbit.java) using
Java 21. Run each with assertions enabled and one OCL build at a time.
Save stdout from PendingProbe and PendingRing to LABEL-Probe.tsv
and LABEL-Ring.tsv, using labels pr357 (46a1935c6), pool (96cd50a9b),
union88 (25dbe46ab) and union89 (e0b0a8848). Candidate and integration
revisions are local. Run `python3 scripts/pending_groups.py DIR`
against that directory. Exit 2 preserves the known differences.
Run `python3 scripts/test_pending_groups.py` for the five reader
controls. The stored observations are separate from the reference
suite and confer no scientific acceptance.
