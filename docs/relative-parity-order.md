# Relative parity before ranking

The [equal rank](equal-group-ranks.md) and [OR membership](or-group-ranking.md)
changes still gave seven IDs for six relative classes on a chain with
three adjacent pairs. The discrepancy also occurs before either edit.
Inverting the middle AND pair of a six-centre chain changes the original
ID even though both drawings specify the same relative configuration.

The local proposal omits parity from the ranking input while that
parity is awaiting normalization. A rank change can also make an
earlier normalization possible without revealing a new stereocentre.
The pending groups are therefore checked again after the rank change.
The restored guard follows the existing comment in
canRecursivelyFindCanonizedParities. This is a proposed correction
to canonical identity with rating S3-A. Previously generated database
keys may change.

## Independent enumeration

ThreeRelativeGroups enumerates the 15 partitions of six CHF centres
into pairs. Within each partition all 64 configurations, six group
numberings and both group types give 11,520 drawings in total.
Independent group inversions and chain reversal, when it preserves
the partition, determine the relative classes. Each row is checked
for an ID collision between distinct classes, lost centres and drift
on re-encoding. Compile the class in validation/differential and run
without arguments for strict checks or with observe to inspect failures.

| Changes | Wrong counts out of 30 | Label splits out of 1,920 | Unstable rows |
| --- | ---: | ---: | ---: |
| None | 16 | 416 | 1,152 |
| Membership and ties | 14 | 0 | 0 |
| Deferring parity only | 14 | 320 | 1,152 |
| All three | 0 | 0 | 0 |

No cross-class collisions or missing centres were seen. Pin, 2026.12.2,
4a80692d and the full review tree before these changes agreed on the
original failures. The isolated pool and complete review tree both
passed the strict run and retained the two-group results on all
9,344 chain and 1,440 branched drawings. A successful comparison of
the two minimal drawings produces a different common key with deferral
alone than with all three corrections. The PR example therefore compares
the IDs directly. No migration of historical records has been tested.

The domain of this enumeration is linear chains. General nested mirror
and enhanced stereo interactions still need separate assessment.

The [anchored group extension](meso-anchor.md) tests linked meso
fragments and one external centre. It exercises the same correction
as canonical-010 with a separate regression and absolute controls.
