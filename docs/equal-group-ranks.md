# Equal rank lists in enhanced stereo groups

The [OR membership](or-group-ranking.md) correction must be paired with
the tie correction. Neither change alone passed the combined controls.
The classifier here is the canonical molecular key. This S3-A proposal
remains pending scientific review and compatibility assessment.

## Independent expectation

Consider CH3–(CHF)n–CH3 with n even. Put the centres into two equal
groups so that reversing the chain exchanges groups. A group of n/2
centres has k = 2^(n/2 − 1) relative patterns, because reversing every
configuration in one group describes the same relative configuration.
Orient each group from its own end of the chain. End exchange gives an
unordered pair with repetition, so the count is k(k + 1)/2. The only
backbone symmetries are identity and reversal. When read in SMILES
order, reversal exchanges the preceding and following ligands at every
centre. The resulting global inversion is already among the two group
inversions and their product.

RelativeGroupChains enumerates all such partitions, configurations,
both numeric assignments and both group types. Its independent orbit
key minimizes the bit pattern over both orientations and the four
group inversions. Different partitions and types are assessed separately.
For n of 4, 6 and 8 the expected counts per partition are 3, 10 and 36.
The results cover 2, 4 and 8 partitions respectively. Compile the class
in validation/differential against each jar. Use the argument observe
for the unchanged and single-change runs. Omit it to enforce all checks.

## Observations

| Change | AND splits | OR splits | Unstable re-encodings |
| --- | ---: | ---: | ---: |
| Neither | 2,000 | 0 | 0 |
| OR list only | 2,000 | 2,000 | 0 |
| Ties only | 0 | 0 | 2,000 |
| Both | 0 | 0 | 0 |

Splits compare the two assignments for each of 2,336 drawings per type.
Re-encodings cover all 9,344 records. The unchanged classes per partition
were 4, 16 and 64 for both group types, even for OR with no numeric
split. Ties alone left the OR counts unchanged. Both changes restored
all three counts without collisions between orbits or missing centres.
The reference pin, release 2026.12.2 and 4a80692d agree. Combined
review builds before and after both edits reproduced the respective
results. Both corrected builds also reproduced the corrected 1,440
branched rows byte for byte.

The earlier code gave identical sorted atom-rank lists different
priorities according to numeric group order. The proposal assigns one
rank to every tied list on each iteration. A subsequent iteration may
distinguish the groups as the atom ranks change. This does not equate
distinct groups or change stored group labels in the input.

## Limits

The checks establish the chain result and the stated branched examples.
An exploratory nested mirror panel still had label-dependent results on
some deeper trees, including on the original. This proposal does not
resolve general meso normalization. Existing database keys may change.
