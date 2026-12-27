# Torsion indices in generated conformer sets

`ConformerIndexTest` exercises `ConformerSetGenerator.generateConformerSet`.
The public method promises distinct conformers of the canonical largest
fragment. Commit `0dac2c64` added a relevance-weighted descriptor helper
before small-fragment removal and atom reordering. The helper's contract
requires each conformer to use the same underlying molecule. The helper
saves atom indices at construction, so evaluating the same indices on
a canonical copy can select a different axis or an unrelated atom.

## Independent checks

For butane, the four connected carbons define the torsion. For
propanamide the sequence starts at O, follows the carbonyl bond and
continues through the remaining two carbons. Project the two terminal arms
onto the plane normal to the central bond and use their dot product and
oriented area to compute a signed angle. Both rotors span a full turn.
Each divides off two heavy atoms, so the relevance is 4/4 or 4/5. The
maximum normalized discrepancy of 2e−7 covers binary32 angle rounding
and a possible wrap at 2π. These measurements use the generated coordinates
and graph, independently of the stored atom sequences.

The propanamide control also takes raw poses from `ConformerGenerator`
before deduplication. With seed 12345, the likely-random strategy and a
limit of 32, the independently measured torsions are near 0°, 314°, 46°,
88°, 272° and 180°. Retain the first angle outside all previously accepted
windows, using shortest circular distance times 4/5 and the existing
7.5° relative threshold. All six are distinct. Their count is specific to
this input and protocol. This check concerns selection from the raw stream
and makes no claim about coverage of the conformational landscape.

## conformerset-002

The unmodified engine gives one propanamide pose in SMILES order and six
in canonical order. Butane retains three in both orders but can report a
0° descriptor for a 180° structure. In `CCC.CCC.CCC.CCC.CCCC` the original
butane indices begin at 12. After the four smaller components are removed,
even the fully hydrogenated fragment contains only 14 atoms. Generation
throws an array bounds exception on the pin.

The correction constructs the same helper on the canonical largest
fragment. No force field settings, angle thresholds, sampling parameters
or atom coordinates are adjusted. The original input no longer receives
the incidental symmetry-helper preparation from this constructor.
The [conformer set byte decoding](conformer-set.md) case is separate.

| Graph permutations | Unchanged pin | Isolated correction |
| --- | ---: | ---: |
| Sets tested | 288 | 288 |
| Retained conformers | 1,104 | 1,584 |
| Stored angles outside tolerance | 1,016 | 0 |
| Propanamide sets reduced to one pose | 48 | 0 |

The permutations comprise every atom order of both molecules in forward
and reverse bond order. The linked methods are `centralBond`,
`separatedTorsions`, `atomAndBondOrder` and `largestFragment`. Controls
use canonical input, minimization both enabled and disabled, zero and
single limits, and a stop callback.

## Downstream effects and verification

A separate local comparison used 35 molecules including stereocenters,
isotopes, rings, chains, a disconnected graph and explicit H. Each was
tested in input, canonical and reversed atom order with a cap of 24.
The number of molecules with inconsistent counts fell from 14 to zero.
All 35 canonical counts stayed the same. The other 70 runs retained more
poses in 17 cases and the same number otherwise. Recomputing descriptors
on the actual conformer molecules found 374 disagreements in 710 poses
before and none in 828 afterward. This last comparison checks internal
consistency and is separate from direct angle measurements.

`DescriptorHandlerShape` already canonicalizes its input.
`GlobularityCalculator` averages over retained poses. In this panel the
propanamide average from `assessGlobularity(ConformerSet)` changed from
0.333 to 0.460, matching the canonical-input control. `DockingEngine`
uses the generator for starts and minimum energy. Changes to selected
coordinates can change scores and runtime. No invariance of scores or
improved binding predictions is claimed.

Maven `-Dtest=ConformerIndexTest` and two direct JUnit pin runs passed all
six tests. The four corrected expectations failed on the unchanged pin,
2026.12.2, 2026.12.3-SNAPSHOT and local combined build `5569b248`.
All six passed after isolated compilation on the pin, snapshot and combined
build. The Java 8 example printed 1 and 6 on all three unchanged versions
and 6 and 6 on all three patched builds. An adjacent panel of 54 classes
passed 284 tests before and after the change on both the pin and combined
build, including their respective docking reference controls. The first
combined panel used pinned expectations for two earlier shape fixes.
Both failures occurred with and without this patch. Repeating with the
existing corrected shape checks resolved both. No accepted data changed.
