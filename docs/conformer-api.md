# Conformer state, torsion descriptors and angle tables

[ConformerApiTest](../validation/java/src/test/java/ConformerApiTest.java)
uses deterministic coordinates, integer graphs and bundled COD records.
The Evidence scanner resolved 72 distinct public calls in the eleven tests.
Of these, 56 were absent from the pre-integration test map. The additions
span 15 Conformer, 17 TorsionDB, 9 TorsionDetail, 7 TorsionDescriptorHelper,
5 TorsionDescriptor, 2 TorsionRelevanceHelper and one Molecule member.
The earlier JaCoCo report had no entries for 24 of the 56. Static witnesses
alone cannot establish behavior on every path.

## Independent checks and pinned observations

- **metadataAndDeletion** compares all 65,536 signed short inputs with
  Euclidean remainder modulo 360. A fresh torsion slot has sentinel −1.
  Copying isolates coordinate and torsion arrays. The copy's name gains
  one suffix, energy resets to NaN and likelihood to zero. These metadata
  defaults are observations. Removing the two endpoints of pentane
  preserves the order of three coordinates and clears the torsion slots.
  The underlying molecule must be edited separately.
- **rotorTopologyAndWeights** counts n − 3 internal bonds in carbon chains
  of lengths 4 through 18. The smaller side of a cut has k atoms. The
  model gives 2k/n to an internal bond and 1/n to a terminal bond. Ring
  weight is 0.33. For saturated rings of sizes 3 through 10, the descriptor
  excludes triangles, while TorsionDB excludes sizes below six or all
  rings depending on its flag. These are separate algorithm conventions.
- **extendedAxes** inserts zero through three conjugated triple bonds
  between ethyl groups. The entire linear axis represents one rotation.
  The original four-atom torsion and expanded path must agree on both
  ends and both adjacent atoms, allowing either orientation. A reusable
  TorsionDetail classifies a rejected terminal bond before the valid axis.
- **circularDistance** places the central butane bond along +x, with
  terminal projections (1, 0) and (cos θ, −sin θ) in the yz plane.
  Signed torsion is θ. For all 359 integer degrees from −179 to +179,
  dissimilarity from zero is |θ|/180 in degrees. The angular tolerance
  of 1e−14 radians covers binary64 trigonometry. Normalization uses
  binary32, giving a 2e−7 tolerance for a full turn scaled by π.
  The equality check covers both sides of 15°. The rounded boundary
  itself is included in distance checks only.
- **symmetryOrbits** checks 2,166 index results. The six ID endings
  represent full turns, half turns and mirror reductions, with inversion
  before reduction. The oracle uses integer modular arithmetic over the
  signed domain −180° through 180°.

## Initialization and inversion

[TorsionDB](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDB.java)
holds process-wide state. ConformerGenerator and MolecularFlexibilityCalculator
request angles. StatisticalTorsionPotential requests bins. The public API
also permits a combination. Fresh class loaders isolate initialization
orders using the same class files and packaged resources. Lookup IDs in
the tests come from the [COD tables](../upstream/openchemlib/src/main/resources/resources/cod).
The data are compatibility inputs. The checks concern transformation and
retrieval of those values, without inferring population accuracy.

| Pending finding | Control | Pin observation | Expected behavior |
| --- | --- | --- | --- |
| torsion-001 · combinedModes | mergedPeaks | Both modes together retain 4° and 6° at span 15° | Equal frequencies of 50 give 5°, total 100 and range [−11°, 23°] |
| torsion-002 · stagedInversion | stagedControl | Looking up an inverse before adding a mode causes a null dereference in get72BinCounts or mergeTorsions | Both orders give a 71° peak and 72 bins |
| torsion-003 · inversePeriod | inverseControl | A generated half-period inverse reaches 534°. An isolated zero becomes 360° | Sorted peaks at 20°, 66°, 174°, 200°, 246°, 354°. Zero remains zero |

**torsion-001.** The merge step checks equality with the angles flag.
A bit test restores merging for both flags while preserving span zero.
After merging, points up to 23° on the positive side of the tested peak
are green, 24° through 28° yellow and 29° through 30° red.

**torsion-002.** The inverse of the 289° record is generated on demand.
Only the orientations present in the resource files are updated when a
second mode is loaded. The generated copy lacks the newly requested data.
A separate cache invalidated when a mode is added prevents mixing those
copies into the source table. No concurrent initialization claim is made.

**torsion-003.** The source half-period peaks 6°, 114° and 160° reflect
to 174°, 66° and 20°. After sorting, add 180° to obtain the other half.
The proposed change mirrors over the stored period, retaining a leading
zero and permuting ranges and frequencies with the peaks. The bin centers
are outside this conclusion. The lookup documentation describes centers
at multiples of 5° while StatisticalTorsionPotential samples at half-bin
offsets. No histogram convention was changed.

## Verification

Use `python3 scripts/project.py test-java` after integration. The isolated
JUnit selection was `execute --class-path <tests>:<jar> -c ConformerApiTest`.
All eleven passed twice on pin 8b796f0e and on 24c640de and 8172df5a.
Changing the circular distance denominator to 360 failed circularDistance.
The three corrected expectations failed on the pin. Each proposed change
passed its focused test and control. All eleven passed with the combined
changes on each revision.

A separate differential sweep compared all 7,382 stored rows at merge
spans 0 and 15 against separate initialization without intervening lookups.
Angles, ranges, frequencies and bins were unchanged. The sweep derived
323 missing inverse IDs by swapping the final sign of an existing positive
orientation and excluding IDs already present. For each full-circle peak
at a°, the inverse must contain (−a mod 360)° with equal frequency and
negated, exchanged endpoint offsets. All 1,288 raw and 955 merged inverse
peaks passed. The two staged orders also agreed with intervening inverse
lookups. These are local candidate checks pending independent review.

The proposed cache uses ConcurrentHashMap.putIfAbsent so simultaneous
lookups share the winning value. Sixteen workers read all 323 synthesized
inverses after single-threaded initialization. Test angle then both
modes, bins then both and simultaneous mode flags, with spans 0 and 15,
on both the isolated patch and all three changes. All 12 runs agreed
on outputs and shared first-hit values. Adding a mode cleared the cache.
Repeating an already loaded mode retained it. Concurrent mode changes
and caller mutation of returned arrays remain outside the contract tested.
