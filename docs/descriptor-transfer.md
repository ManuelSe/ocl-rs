# Descriptor transfer review

Two independent calculations challenge the S3-A impact ratings for
[shape-009](shape-handler.md) and [disthist-004](flexophore-entities.md).
Both findings reproduce. The evidence concerns what happens to an affected
record. It cannot establish how many stored records are affected.
The Flexophore probe was written by the contributor who prepared the original
correction. This follow-up supplies additional evidence and confers no sign-off.

## PheSA alignment after storage

[ShapeTransfer](../validation/regression/ShapeTransfer.java) passes the same
fully hydrogenated, seeded 3D pose through two public overloads.
`createDescriptor(StereoMolecule)` in single-base mode canonicalizes the
molecule early. `createDescriptor(ConformerSet)` accepts the supplied order.
The source geometry is checked before encoding and after a repeat encoding.
The decoded shape then enters `DescriptorHandlerShape.getSimilarity`.
The alignment optimizer reconstructs both conformers and returns their
aligned geometries through `getPreviousAlignment`.

Rigid motion must preserve the sorted multiset of all bond lengths.
For the three amino acid inputs, the probe additionally computes the scalar
triple product of the vectors from the alpha carbon to the amine nitrogen,
carboxyl carbon and side-chain carbon, in that order. These labels follow
connectivity alone. The two alanines give opposite signs. A proper rotation
cannot change either sign. The probe allows 1e−8 Å before encoding for
floating-point rigid transformations and 0.004 Å after storage. For a
coordinate span below 8 Å, 13-bit rounding gives at most about 0.0017 Å
of distance error from two endpoints. The tolerance leaves room for the
subsequent alignment. It applies only to this panel.

| Supplied pose | Parent score | Parent longest bond before and after (Å) | Parent triple product before and after (Å³) | Corrected score |
|---|---:|---:|---:|---:|
| Benzamide | 0.5675 | 1.483 → 4.907 | — | 1.0000 |
| Alanine, first configuration | 0.8389 | 1.548 → 4.422 | +2.624 → +0.012 | 0.9998 |
| Alanine, opposite configuration | 0.8576 | 1.551 → 4.436 | −2.609 → +0.001 | 1.0000 |
| Serine | 0.7749 | 1.551 → 5.266 | +2.597 → −2.256 | 0.9997 |

The score is observed, with geometry providing the independent oracle.
All four single-base controls had unchanged record bytes between parent
and isolated correction. Both paths in the corrected build preserved signs
and had at most 0.00075 Å observed bond drift. The combined build generated
slightly different initial coordinates, so each run compared against its
own inputs. Its maximum drift was below 0.0006 Å.

An old reader recovered all four corrected supplied poses. The corrected
reader still returned distorted geometries from all four old supplied records.
The original ordering cannot generally be recovered from stored data.
**Regenerate affected records from the original conformers.** The patch
does not promise arbitrary partially hydrogenated inputs. Canonizer encodes
ordinary explicit hydrogen coordinates only for fully explicit 3D inputs.
In an exploratory test deleting a single terminal H from a generated alanine
pose, both parent and correction decoded six atoms from twelve.

## Flexophore comparisons after storage

[FlexTransfer](../validation/regression/FlexTransfer.java) uses five molecular
graphs from aminoethanol through a phenethyl carbamate. The public
`createWithoutCoordinates` path supplies an all-ones 80-bin placeholder
on each edge. The test preserves the node-to-atom mapping in each record.
Additional synthetic histograms use 100 point pairs with distances at
half-angstrom bin centers. Each distance increments an independently
counted bin. `MultCoordFragIndex.getDistHist` must give the same weights.
Those profiles test the codec boundary, with no claim that the specific
molecules span that range of distances. The 64-bin case requires a wide
distribution spanning over 31 Å. Ordinary small-molecule generation has
not been shown to reach it.

All 25 inputs scored 1 against themselves before storage. The probe checks
both string and byte readers, including node payloads, original atom indices
and every edge. Scores below are for the original against the text round trip.

| Writer and reader | 1 or 63 occupied bins, 10 records | 64 occupied bins, 5 records | 65 bins or placeholder, 10 records |
|---|---|---|---|
| Parent to parent | exact, 1 | accepted, NaN | rejected, 0 |
| Parent to corrected | exact, 1 | accepted, NaN | rejected, 0 |
| Corrected to parent | exact, 1 | rejected, 0 | rejected, 0 |
| Corrected to corrected | exact, 1 | exact, 1 | exact, 1 |

The six-bit occupied count wraps to the end marker at 64. The public
failure check tests the node count and therefore misses the loss of edges.
The marker extension prevents silent loss on new writes. Old readers reject
the extended records. The ten sparse records kept identical bytes and all
25 corrected records were byte-identical across isolated and combined builds.

**Coordinate the reader rollout or change the format version before affected
records are distributed.** The draft retains the shared 5.0 version. A reader
upgrade alone cannot fix old damaged records. Recompute from the original
inputs or use a known compatible source. Severity reflects the possibility
of silent data loss. The real placeholder failure is detectable and the
frequency of the synthetic boundary case is unknown.

## Replay

Use Java 21. Set `legacy` and `corrected` to classpaths for a parent and the
same revision with the two fixes applied. Write to a fresh temporary
directory. Writer and reader each run in a separate JVM.

```sh
out=$(mktemp -d)
javac -cp "$legacy" -d "$out" validation/regression/{ShapeTransfer,FlexTransfer}.java
for writer in legacy corrected
do
    wcpath=$legacy
    if [ "$writer" = corrected ]; then wcpath=$corrected; fi
    java -ea -cp "$out:$wcpath" ShapeTransfer write "$out/shape-$writer"
    java -ea -cp "$out:$wcpath" FlexTransfer write "$out/flex-$writer"
    for reader in legacy corrected
    do
        rcpath=$legacy
        if [ "$reader" = corrected ]; then rcpath=$corrected; fi
        java -ea -cp "$out:$rcpath" ShapeTransfer read "$out/shape-$writer" "$writer"
        java -ea -cp "$out:$rcpath" FlexTransfer read "$out/flex-$writer" "$writer" "$reader"
    done
done
```

Both probes passed their designated characterizations on pin 8b796f0e,
parent 4a80692d, the parent with the two candidate patches and combined
80ffdd15f. The two candidate patches touch disjoint classes. Compiling
each separately and replaying its own eight or 25 records gave identical
results to the paired correction. Parent records also reproduced all three
Flexophore outcomes on the combined reader. Passing old records as corrected
inputs failed at benzamide geometry and the 64-bin aminoethanol histogram.
These standalone checks do not alter the registered gate.
