# Pharmacophore point vectors and shape orientation

[PharmacophoreVectorTest](../validation/java/src/test/java/PharmacophoreVectorTest.java)
checks [point implementations](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp)
and [ShapeVolume](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/ShapeVolume.java).
Run `python3 scripts/project.py test-java` after central registration.

## Independent expectations

* For endpoints at zero and +X the donor or exit vector is +X.
  Translation changes the center alone. A positive quarter turn about Z
  takes X to Y. A nested sequence must agree with its constituent
  transforms, including OCL's scaling of directional vectors.
  For orthogonal neighbors the normalized outward bisector has components
  of magnitude 1/√2. Three orthogonal arms give 1/√3.
* The point type, identifiers, weight and centroid must survive supported
  copies and round trips. Check paired remappings, nonmatching features,
  an invalid zero charge and independence after mutation.
* Hold the centers coincident during rotation by adding
  (1 − cos θ, −sin θ, 0) to the rotated +X point. For identical donors
  the Gaussian overlap factor cancels in the ratio to self overlap.
  The expected ratio under the existing scoring rule is
  (2 + max(0, cos θ)) / 3. The separation control exceeds the cutoff.
  Agreement with this rule makes no claim about its predictive value.
* The five equal-weight points have zero centroid, diagonal covariance
  (4.8, 0.4, 0.1) and distinct principal moments. A half-turn about Z
  negates X and Y. Compare both the transformed axis vector and the
  transformed center. The rectangular box has distinct moments but ties
  in axis signs. Replay the returned transformation on each original
  point without assuming a unique canonical frame. The absolute tolerance
  of 2 × 10⁻¹⁴ covers roundoff on these small unit-scale fixtures.

## Differences pending review

The tracked PIN assertions describe Java observations. A separate test copy
checks the proposed outcomes. The findings reproduce on pin 8b796f0e,
release 2026.12.2 (fca222ea) and snapshot 4a80692d.

| ID | Test | Observation and proposed behavior |
|---|---|---|
| ppoint-001 | exitCopy | The exit connection label becomes zero in copies. Copy the parsed ID. |
| ppoint-002 | aliphaticEncoding | An aliphatic feature returns as a ring through the factory. Give LIPO its own tag `l`. Existing ambiguous `r` records remain rings. Older readers need support for `l`. |
| ppoint-003 | aliphaticRotation | A null direction causes an exception in overlap. Use a fresh copy of the direct placeholder like other non-directional points. |
| ppoint-004 | sequenceDirection | A point's direction skips rotations and scales in a sequence. Apply the steps in order, including nested sequences. |
| ppoint-005 | absentNeighbours | A missing charge neighbor list is accepted for positioning but fails on encoding, copying and remapping. Skip absent neighbors and preserve the central atom. |
| ppoint-006 | centerLifetime | A copied Gaussian loses a preceding shift after transformation. Share the point center internally. The setter then copies the supplied values and no longer retains the argument object. |
| shape-004 | lazyCopy | A volume copy throws before the first center calculation. Preserve the lazy state. |
| shape-005 | removeRings | Benzene's ring survives removal. Check AROM_RING_ID (6) as well as AROM_ID (4). |
| shape-006 | canonicalDirection | With no conformer the final axis adjustments rotate only centers. Apply those turns to directions too. |
| shape-007 | symmetricReplay | The last Z turn is applied but omitted from the matrix on ties. Return the applied rotation and keep the selected geometry. |

The two orientation fixes address different invariants. On ties the original
direction and returned matrix can agree with each other while disagreeing
with the centers. Test them against the actual movement. The conformer path
refreshes directions from atom coordinates. MolecularVolume delegates its
half-turn to ShapeVolume.

## Verification and limits

* Local `python3 scripts/project.py verify` passed with temporary test
  registration and refreshed inventory and candidate review inputs.
  The Rust gate remains closed.
* Per build, JUnit Console with assertions enabled ran all 21 tests against
  each of the observed and proposed expectations. Original, individual
  and combined fixes differed from observed behavior in 0, 1 and 10
  named tests respectively, and from proposed behavior in 10, 9 and 0.
  All 11 controls passed. Reverse application produced identical sources.
  Each draft Java example was compiled with `javac --release 8` and run
  on all three builds unchanged, individually patched and jointly patched.
* On the combined pin, 54 existing model, alignment, transformation, shape,
  ionization and rotation tests also passed. In a separate pin replay check
  with Java Random seed 89, 100 shuffled boxes failed center replay and
  79 of 100 centered Gaussian random clouds failed direction replay before
  correction. All 200 agreed within 10⁻¹² after both orientation changes.
* Focused JaCoCo 0.8.13 on the original pin covered 71/72 lines and 7/8
  branches in PPGaussian, 202/316 and 53/84 in ShapeVolume and all 12,
  12 and 20 branches in AliphaticPoint, AromRingPoint and ChargePoint
  respectively. Coverage is partial. No Cartesian derivative convention,
  general fitting accuracy or complete serialization compatibility is
  established here.
