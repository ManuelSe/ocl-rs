# Which tests actually enter each method?

The [first panel](method-windows.md) considered only components with no
declared dependencies and complete overlap. The [extended run](../scripts/method_panel.py)
takes every signature in the intersection of static test references
and suite-wide execution. It asks whether any one attributed test
enters that method in both execution orders.

## Reproduce

Use the project environment with the validation dependencies installed.
After a fresh coverage capture run the following from the root.

```sh
python3 scripts/test_method_windows.py
python3 scripts/test_method_panel.py
python3 scripts/method_panel.py --jobs 2
cp reports/local/method-panel.json reports/local/first-panel.json
python3 scripts/method_panel.py --jobs 2
cmp reports/local/first-panel.json reports/local/method-panel.json
```

The first six groups partition test classes by initial letter modulo
six. A seventh runs tests that inspect stack frames with fast throw
stack omission disabled. JUnit runs serially in each JVM. The reverse
selection runs in another JVM. The report records which groups changed
order. It records hits only within the test window. Work on other threads
and indirect calls during that window can contribute.

The [listener](../validation/differential/MethodWindows.java) resets
parent probes before each test and reads them on completion. A temporary
destination supplied through the test harness captures child JVM data
for the same window. Child launches can depend on previously cached
state. The report lists both the union of tests with child captures and
the tests where only one order produced such data.

[Runner and StateTrace](../scripts/protocol_hits.py) are counted as
two separate program invocations per pass. Each is replayed in a fresh
JVM. Runner checks the 36 original responses and decodes the 35 successful
identity codes again. StateTrace compares its output byte for byte with
the accepted traces. Both repetitions must agree on the targeted hits.
There is no attribution to individual requests inside either program.

For unresolved pairs a separate test subset uses temporary copies of
classes with first-instruction markers. Tests with child captures and
classes that explicitly depend on process or class location are deferred.
Exception paths and class initialization can differ in this smaller
process. Keep marker hits separate from the paired result.

## Independent checks

For dense squared distance, coordinate i varies by either zero or
2^i. Each differing bit contributes 4^i. Dilating the XOR bits into
even positions gives the integer answer for 4,096 ordered pairs.
Both argument orders are tested. For donor similarity, seven integer
directions of length five give 49 ordered comparisons. The squared
chord is 50 times one minus the cosine. Clipping the negative part
gives the directional contribution without calling the vector helper.
The [mutation checks](mutations.md) remove the final coordinate and
substitute the first donor's direction for the second.

These checks address two cases where an indirect execution and an
unexercised reference could previously satisfy the aggregate criterion.
Other matches can still reflect internal calls, shared fixtures and
unchecked results. The release gate requires separate scientific review.

## First full run on the 3,220-test suite

| Measurement | Result |
|---|---:|
| JUnit methods selected from the intersection | 3,218 |
| Protocol programs | 2 |
| Groups represented in the API inventory | 547 |
| Test or program roots with at least one paired hit | 3,209 / 3,220 |
| Matched references | 39,673 / 40,595 |
| Distinct signatures with a match | 8,046 / 8,050 |
| Pairs without a two-order match | 922 |
| Pairs entered in just one order | 33 |
| Additional first-instruction markers | 104 |
| Pairs deferred from the marker run | 159 |

All seven JUnit groups changed order. The classifier caches the results of
a child run. Whichever of changes and smallerChains ran first received
the child data for 15 references. These two windows account for 30 of the
33 differences. Three charge tests share a cache of MMFF parameter tables.
The 24 test windows with child data are the union over the two orders.
The command-line programs account for 16 and 36 paired references
respectively.

The four signatures without a stable attributed hit were equals on
ListWithIntVec and IntVec, ChargePoint.copyPharmacophorePoint and the
five-argument RandomForest constructor taking an attribute array.
Each was seen by the separate marker in a failure-path test. Equality
through JUnit assertions can execute code that is absent from explicit
source calls. No marker changes the JUnit or mutation verdict.

## Positive cases for the four unmatched signatures

Each case calls the named method directly. A mutation check changes
one behavior at a time.

- Compare all 64 selections of bits 0, 31, 32, 63, 64 and 95 with
  every selection constructed in reverse order. Check equality in
  both directions. Equal selections have the same hash.
- Enumerate the 85 sequences of up to three words over zero, minus one
  and both signed integer extrema. Compare a copy of each with all 85
  originals in both directions, including the empty sequence.
- Copy a negative charge point on a three-atom carboxylate group.
  Remap its center and ordered neighbour indices in three different
  ways. The mean coordinate is (−1, 1, 3). Changing the copy must
  leave the source center and encoded indices intact.
- Exercise the explicit two-node limit on three trees, using features
  of widths three, six and nine. All responses equal −2.5. Every
  bootstrap sample therefore yields the same mean and all feature
  importances are zero.

Two complete 3,224-test runs reproduced the same report byte for byte.
All 8,050 panel signatures now have a matching window in both orders.
At least one window matched in 3,213 tests. Of 40,621 pairs, 39,699
matched in both orders. The other 922 still need interpretation.
These matches attribute execution. They do not establish the correctness
of each result or cover the declarations outside the panel.

## December 30 cache checks

The 3,235-test panel matched all 8,052 signatures in both orders.
There were 39,792 stable matches among 40,714 pairs and 3,224 tests
with a match. The 922 remaining pairs include 159 deferred from the
marker pass. Comparing pair identities with the 3,224-test run found
93 additional stable matches and no losses. The new signatures were
NumericalRecipes.svdcmp and svbksb. All 922 unresolved pairs were
unchanged. They span 315 tests and 469 signatures. Each signature
has a stable match in at least one other window.

Launching [classifier tests separately](child-sessions.md#cold-classifier-launches)
accounts for 105 deferred pairs. The classifier and the charge table
cache account for the 30 and three order-dependent pairs respectively.

ChargeAssignmentTest stores parameter tables by name using
computeIfAbsent. The applicability test uses only MMFF94. When it
runs first, chargeParameters still needs two additional variants.
When sulfurControls runs first it loads all variants. In isolation
all eight methods entered Tables.newMMFF94 in both runs. The probe
records presence in a window, so repeated calls inside a method
cannot be counted this way.

Run after the complete panel, from the project root with the project
environment active. Keep the Maven build fixed during the run.

```sh
PYTHONPATH=scripts python3 - <<'PY'
import os
from tempfile import TemporaryDirectory
from common import Path, jar, local, read, run
from method_panel import TEST_SOURCE, jacoco, receivers, windows

pairs = sorted((n, k) for n, k in read(local / "method-panel.json")["missing"]
               if n.startswith("ChargeAssignmentTest.") and ".Tables#newMMFF94(" in k)
assert len(pairs) == 8 and len(set(k for n, k in pairs)) == 1
with TemporaryDirectory() as work:
    tmp = Path(work)
    cp, tests = receivers.compile_tests(TEST_SOURCE, tmp)
    agent = jacoco("agent", "runtime", "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b")
    cli = jacoco("cli", "nodeps", "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3")
    cp = os.pathsep.join([cp, str(tests), str(cli), str(agent)])
    run("javac", "-proc:none", "-cp", cp, "-d", tmp, windows.PROBE)
    for order in ("forward", "reverse"):
        for n, k in pairs:
            single = windows.launch(tmp, cp, [(n, k)], jar, order)
            assert list(single) == [n] and k in single[n]
        warm = windows.launch(tmp, cp, pairs, jar, order)
        assert sorted(warm) == [n for n, k in pairs]
        expected = ["applicability", "chargeParameters"] if order == "forward" else ["sulfurControls"]
        assert [n.split(".")[1] for n in warm if k in warm[n]] == expected
        print(order, len(pairs), "isolated hits and warm hits in", expected)
PY
```

## Small-ring limit supplement

For the subsequent 3,237-test suite, select the two SmallRingLimitTest
methods and their exact inventory/test-api.json signatures. Compile
the class and MethodWindows with the existing coverage classpath.
Run windows.launch in forward and reverse order in fresh JVMs. The
listener observed controls before limit and then limit before controls.
All nine control and ten regression references matched within the
respective windows both times. This was an isolated follow-up. The
40,714-pair shared-run counts above still refer to 3,235 tests.

## Indexed search and conditional references

Isolate constructorMode, countModes, modeControls and excludedRingSize
in [IndexedSearchTest](../validation/java/src/test/java/IndexedSearchTest.java).
Use the same two fresh JVMs as for the small-ring supplement. Restrict
the first three tests to the six setFragment and six setMolecule
signatures each. For the last test select only getGraphMatcher and
getMatchList. This gives 38 pairs in each order. The expected omissions
can be derived from the arguments passed to Input.load and the guard in
checkExclusion.

| Test | Why the calls are absent on the pin | Pairs absent |
| --- | --- | ---: |
| constructorMode | All routes use long arrays. Neither role uses int arrays. | 6 |
| countModes | The query uses a string, which also calls the byte overload. The target uses bytes. Neither uses molecule inputs. | 6 |
| modeControls | Route zero with long arrays selects the molecule overload for each role. | 10 |
| excludedRingSize | The pinned zero count skips both match-list accesses. | 2 |

Both orders produced exactly these 24 absent pairs. With the
combined proposals at tree 6118389b, use the same four tests with
the expectations patch and the matching candidate JAR first on the
classpath. A positive count now reaches both match-list accesses.
Exactly the other 22 pairs remained absent in each order. The
supplement explains these windows without changing the static
inventory or promoting any test to scientific sign-off.

## December 31 export call sites

Two replays of the previous 3,237-test build agreed. In both orders
39,811 of 40,733 pairs matched, with at least one stable match for
8,052 of 8,052 signatures and 3,226 tests. All seven reorderable
groups changed order. The 922 unmatched pairs included 159 deferred
from the marker pass. The 33 order differences remained.

A supplementary replay of 54 deferred pairs outside the classifier
found two hits in forward order on the pin and none in reverse.
With the proposals at 6118389b and corrected tests, 30 matched in
both orders. Two calls in CompoundExportTest illustrate why a hit
alone cannot establish which assertion ran.

Run compactDwar and moleculeDwar in both orders, starting a fresh
JVM per order. In the temporary entry marker for Coordinates.distance
and Molecule.getAverageBondLength(), record the class and method of
the calling frame, two frames above MethodWindows.entered including
the marker itself at frame zero. The first test in either order
initializes InventorTemplate. Its normalizeCoordinates calls
getAverageBondLength, which in turn calls distance.

| Build | Direct calls from dwar in compactDwar | Direct calls from dwar in moleculeDwar |
| --- | --- | --- |
| Pin | Neither method in either order | Both in either order |
| Combined proposals at 1e7d10c7 | Both in either order | Both in either order |

The pinned compact representation joins structure and coordinates
in one column. The separate coordinate check is conditional on
separate columns. Keep the two indirect hits outside the count
of verified direct calls.

## December 31 Base64 windows

The 3,253-test panel gave 39,976 stable matches among 40,901 pairs.
8,086 signatures had at least one match, across 3,242 tests. All
seven reorderable groups changed order. There were 33 order differences
and 159 deferred pairs. Of the 925 unmatched pairs, exactly three
were new compared with the 3,237-test panel. No previous gap vanished.

* Two were one-line Base64 wrappers in Base64TransportTest.invalidInputs.
  The delegate rejects the input before either wrapper returns. Entry
  markers confirmed both encodeObject(Serializable) and decode(String),
  raising the marker count from 104 to 106.
* The call to Base64.decode(String) in MmpPngTest is guarded by
  remainder zero in a shared helper. Only alignedImages takes that
  path. The call is statically reachable from completeImages, which
  deliberately supplies only remainders one and two.

## December 31 classifier and anchor windows

At 1771ac6 two runs produced identical reports. Across 3,265 tests
there were 40,134 stable matches among 41,062 pairs. All 8,086 shared
signatures had a stable match somewhere, spanning 3,254 tests.
All 925 earlier unmatched pairs remained. Two new ones come from
ClassifierWordTest.aligned and registry. Through a shared helper both
can statically reach classify(Reaction), but both select the indexed
full-permutation overload. MesoAnchorTest.absoluteControls never
calls setAtomESR because its absolute type fails the guard. These
three unexecuted paths remain visible in the count of 928.

## December 31 fragment worker windows

At 6f9be39 both audit runs and both method panels reproduced identical
reports. All 22 additional fragment worker pairs matched in both
orders. The 3,266-test panel had 40,156 of 41,084 stable pairs and
3,255 tests with a match. The unmatched count remained 928. The
separate unmapped audit retained 1,235 signatures without measured
entry, 462 entered indirectly and 148 without counters.

## December 31 polar and renderer windows

On the 3,272-test panel, 40,240 of 41,173 pairs matched stably. All
8,104 shared signatures had a stable match across 3,261 tests. Of
933 unmatched pairs, five are new. ChemistryCellTest.listAndTable
and reuse both call the direct paint path of the shared pixel helper
and skip update. PolarImageTest.controls returns as soon as the point
list is verified empty. It skips the simple point's centre and type
accessors and the coordinate distance call used for positive cases.

## December 31 protein and force field windows

Both full measurements agreed for 3,281 tests. The matched pair count
rose by 142 to 40,382 of 41,315. Every one of the 8,104 shared signatures
retained a match, with 3,270 tests contributing one or more. All 933
unmatched pairs are identical to the preceding panel. The unmapped
audit repeated with 1,213 unentered, 466 indirect and 148 signatures
without counters.

## December 31 alditol windows

Both 3,283-test runs produced identical reports. Of 41,347 pairs,
40,413 matched across 3,272 tests. All 8,104 signatures have matches.
The new unmatched pair is AlditolTest.reversalAndMirror calling
Molecule.setAtomMass through a shared helper. That test only compares
unlabelled molecules. The terminalCarbon test enters the mass setter
and requires symmetry to be restored. All 933 earlier gaps remain.

## December 31 Gram windows

The 3,286-test panel recorded 40,420 matches in 41,361 pairs across
3,275 tests. All 8,106 shared signatures had a stable match. The
934 previous unmatched pairs remain. The seven additions are dispatch
cases. Five older calls on JMatrix now appear in the panel because
the Gram view enters Matrix.isSymmetric and Matrix.setSymmetric
elsewhere. GramOperatorTest.products and unsupported call isSymmetric
and apply on ATA, which overrides both. The [dispatch audit](dispatch.md)
explains the difference between an interface target and its receiver.
Two unmapped audits gave 1,203 unentered, 476 indirect and 148 without
a method counter.

## December 31 ring methine windows

The 3,287-test panel gave 40,438 matches among 41,379 pairs.
All 8,106 shared signatures had a match across the two orders,
with 3,276 tests contributing. All 18 added pairs matched. The
941 previous gaps remain unchanged.

## December 31 mixture and nearest pair windows

The 3,291-test panel matched 40,452 of 41,393 pairs, including all
14 additions. At least one match was found for each of 8,107 shared
signatures and for 3,280 tests. The 941 missed pairs were unchanged.
The two unmapped audits counted 1,200 unentered methods, 478 entered
indirectly and 148 without a counter.

## December 31 peptide sequence and radial regression windows

The 3,295-test panel matched 40,494 of 41,435 pairs. All 42 additions
matched. The previous 941 misses were unchanged. All 8,112 shared
signatures and 3,284 tests had a match. The repeated unmapped audits
counted 1,195 unentered, 478 indirect and 148 without a counter.

## December 31 cyclic handedness windows

The 3,300-test panel matched 40,553 of 41,494 pairs. All 59 new
pairs matched. The same 941 pairs remained outside their declared
windows. At least one match was recorded for each of the 8,112
shared signatures and for 3,289 tests. Both unmapped audits recorded
1,195 unentered signatures, 478 indirect entries and 148 without
a counter.

## December 31 methane and water windows

The 3,302-test panel matched 40,583 of 41,524 pairs. All 30 new
pairs matched. The 941 previous misses remained unchanged. Each
of the 8,112 shared signatures and 3,291 tests had a match. Both
unmapped audits recorded 1,195 unentered, 478 indirect and 148
without a counter. The [isolated process study](isolated-windows.md)
examines a subset of these misses under a different execution model.

## December 31 · Inverse torsion lookups

The two method panels matched 40,615 of 41,556 declared pairs.
All 32 new mappings were exercised. The same 941 misses remain.
Every one of the 8,112 covered signatures had a match and 3,295
of 3,306 tests had at least one. The unmapped replays still counted
1,195 unentered signatures, 478 entered indirectly and 148 without
a counter.

## December 31 · Repeated arms and constrained relaxation

The method panel matched 40,637 of 41,578 declared pairs. All 22
additional mappings were exercised and the same 941 misses remain.
All 8,112 covered signatures and 3,298 of 3,309 tests had a match.
The unmapped audits agreed on 1,195 unentered signatures, 478 entered
indirectly and 148 without a counter.

## December 31 · Two ring digits and reaction transport

All 21 additional mappings in BridgeheadTest matched in the method
panel. Of 41,599 pairs, 40,658 matched and the same 941 were
unmatched. Every one of 8,112 signatures and 3,299 of 3,310 tests had
a match. Both audits of the remaining signatures counted 1,195
unentered, 478 entered indirectly and 148 without a counter.

## Checking the direct entry recorder

Each instrumented method has an integer index. Workers set its flag
in an atomic array shared for the duration of a single test. The
listener converts those flags back to sorted signatures at the end.
As before, workers must finish within their test for attribution to
be reliable. A late worker could otherwise register during a later
test. Ordinary coverage runs still use JaCoCo.

A comparison on the 3,310-test panel ran the two recorders in
alternating order across seven groups. All 106 targeted entries
agreed. The complete sets of 32,234 test and method pairs from
303 test executions agreed too. In a separate stress test eight
workers shared one index and wrote disjoint sets of even indices
in each of 100 windows. All odd indices stayed clear across 16
million calls. The stress test checks recording with joined threads.

To repeat on a fresh panel with the current suite, use the same
environment as above. Counts depend on the suite. The comparison
fails if any incidental entry differs. Inspect the difference before
drawing conclusions about the recorder, as the tests can take
different execution paths.

```sh
work=$(mktemp -d)
git show afab5c8:validation/differential/MethodWindows.java > "$work/MethodWindows.java"
python3 scripts/marker_check.py reports/local/method-panel.json "$work/MethodWindows.java" validation/differential/MethodWindows.java "$work/report.json"
cp="$(cat validation/java/target/cp):$(find .cache -maxdepth 1 -name 'org.jacoco.cli-*-nodeps.jar' -print -quit):$(find .cache -maxdepth 1 -name 'org.jacoco.agent-*-runtime.jar' -print -quit)"
javac -proc:none -cp "$cp" -d "$work" validation/differential/MethodWindows.java validation/differential/MarkerStress.java
java -ea -cp "$work:$cp" MarkerStress
```

## December 31 · Fit weights and covariance

The 3,317 tests contributed 41,638 pairs. Both orders matched
40,697, covering all 8,130 signatures in the intersection. All
39 additional pairs matched. The set of 941 misses was unchanged
after switching the direct recorder. Of 1,803 declarations outside
the explicit map, 474 were entered, 1,181 were unentered and
148 had no counter. These are diagnostics. Entry evidence alone
does not check the weight formulas or the covariance layout.

## December 31 · Zinc shell

All 20 new pairs matched. Of 41,658 pairs, 40,717 matched in
both orders. Each of the 8,130 signatures still had at least one
entry. The missed set was unchanged, as were the 1,803 unmapped
declarations. The standalone redocking experiments do not add
entries to this JUnit measurement.

## December 31 · Nitrogen charge

Of 41,678 pairs, 40,736 matched. All 8,130 signatures have an
entry. The only new unmatched pair is the neutral control calling
the shared helper with swapping disabled. The order test enters
`Molecule.swapAtoms` through that same helper. The number of
unmapped declarations is unchanged at 1,803.

## December 31 · Scale labels

All four new pairs matched, bringing the total to 40,740 of 41,682.
All 8,133 signatures have an entry. Three newly mapped declarations
bring the unmapped count to 1,800. Of these, 475 were entered, 1,177
were unentered and 148 have no counter.

## December 31 · Substituted double bonds

All 17 additional test and declaration pairs matched. The panel now
matches 40,757 of 41,699 pairs with at least one entry for each of
8,133 signatures. The same 1,800 declarations remain unmapped.

## December 31 · Portable alkene traces

The new trace comparison runs outside the JUnit method panel.
The input digest changed and all method measurements stayed
the same, including 40,757 matches among 41,699 pairs.

## December 31 · Shared direction marks

All 16 additional pairs matched. The panel now matches 40,773 of
41,715 pairs with a hit for every one of 8,133 signatures. The 942
missing pairs and 1,800 unmapped declarations are unchanged.

## December 31 · Raw coverage and release checks

The replay and release checks change no Java test. The new panel
still matches 40,773 of 41,715 pairs and all 8,133 signatures. The
942 missing pairs and 1,800 unmapped declarations remain unchanged.

## December 31 · Packed endpoints and spiro junctions

The panel matches 40,799 of 41,743 pairs. Every one of the 8,141
signatures has a hit. The two additional misses among 944 are
EncoderIntegerNumbers.encode and decode in the endpoint test.
On the pin the constructor throws inside encode before a return
probe, and decode is only used on the corrected path. Both methods
are observed on ordinary inputs. There are 1,792 declarations
without an explicit mapping.

## December 31 · Four ligand positions and utility boundaries

The panel matches 40,855 of 41,799 pairs across 3,340 tests. All
8,153 signatures have a hit. All 56 added pairs match. The 944
missing pairs are unchanged. There are 1,780 declarations without
an explicit mapping.

## December 31 · Carbonyl environments

The panel matches 40,924 of 41,868 pairs. All 8,153 signatures
have a hit. The 69 new pairs match and the earlier 944 misses
are unchanged. There are 1,780 unmapped declarations. The additional
cases exercise existing calls on different functional groups.

## December 31 · Nitrogen cages and coordinate templates

The panel matches 40,992 of 41,938 pairs. All 8,156 signatures have a
hit. Of 70 new pairs, 68 match. Both additional misses among 946
come from the conditional call to Molecule.setAtomCharge in the
shared builder. NitrogenCageTest.flatQuery and reflection skip that
branch. There are 1,777 unmapped declarations, including 465 entered.

## December 31 · Bond-order inference

All 54 new pairs match. The panel matches 41,046 of 41,992 pairs.
Each of the 8,156 signatures has at least one hit. The 946 missing
pairs and the 1,777 declarations without an explicit map are unchanged.
The added tests cover different chemical environments on existing calls.

## December 31 · Relative stereo configurations

All 40 added test and method pairs match. The panel now matches
41,086 of 42,032 pairs, covering all 8,156 signatures in the overlap.
The 946 missing pairs and 1,777 unmapped declarations remain unchanged.
The new tests compare labels and configuration sets through existing
stereo APIs.

## December 31 · Regression parameter construction

The panel matches 41,208 of 42,160 pairs. All 8,183 signatures in
the overlap have a hit. Of 128 added pairs, 122 match. All six new
misses are in SvmNuConstructorTest.constructor. Its corrected branch
uses the no-argument constructor, equals, getProperties, getNu,
getSvmParameter and setNu. The pinned branch checks the failure of
the constructor taking a double. That overload is explicitly called
but has no measured entry. There are 1,749 unmapped declarations,
including 439 entered methods.

## December 31 · Restored maps and singleton training

The panel matches 41,282 of 42,235 pairs and all 8,189 signatures
in the overlap. Of 75 added pairs, 74 match. The new miss is the
call to getReferenceVector in SingletonTrainingTest.ordinary. Its
shared exercise method reads the final reference only for a one-cell
map. That branch is covered separately. There are 1,739 unmapped
declarations, including 433 entered methods.

## January 1 · Group order and recovered stereocentres

All 40 new pairs matched, bringing the total to 41,322 of 42,275.
All 8,189 signatures in the overlap have a hit. The 953 missing
pairs and 1,739 unmapped declarations are unchanged. The additional
checks compare configurations under group renumbering and inversion
using already exercised APIs.

## January 1 · Line search and packaged test helpers

All nine additional pairs matched in both orders. Following helpers
in named packages contributes two ATA constructor calls and three
calls to Lnsrch. The other four pairs are optimizer calls from the two
recovery tests. The panel matched 41,331 of 42,284 pairs, including
at least one match for all 8,191 common signatures. The same 953 pairs
lack a match. Of the 1,737 declarations without a direct test reference,
431 were entered, 1,162 were unentered and 144 lacked counters.

## January 1 · Bridge traversal, reaction overlap and circular torsions

The 18 new methods contributed 177 matching pairs. Of 42,461 pairs,
41,508 matched in both orders. The same 953 pairs missed. All 8,224
shared signatures had a match. Of the 33 signatures with new direct
references, 32 were previously entered indirectly. The remaining
1,704 declarations without references include 399 entered, 1,161
unentered and 144 without counters.

## January 1 · Identity comparators and incoming mapping records

All 30 new pairs matched. Across 3,415 tests, 41,538 of 42,491
pairs matched in both orders. All 8,233 signatures in the overlap
had a match. The 953 missing pairs were unchanged. The 1,695
unreferenced declarations included 397 hits, 1,154 misses and 144
without counters. The standalone four-rotor captures add no pairs.

## January 1 · Third-sphere priorities

The two new tests contributed 19 pairs with a coverage hit in both
orders. Of 42,510 pairs across 3,417 tests, 41,557 matched. The
953 misses did not change. All 8,233 signatures in the overlap had
a match. Of 1,695 signatures without a direct reference, 397 had
hits, 1,154 had misses and 144 lacked counters. The separate
development panel is outside these pair counts.

## January 1 · Paired docking

The 512 docking searches and the shape audit run outside JUnit.
The method report was unchanged apart from its input binding.
All 8,233 overlapping signatures had a match and 41,557 of 42,510
pairs matched. The unreferred signature audit was unchanged.

## January 1 · Mapping constraints and tautomer sequences

All 77 new pairs matched. Across 3,425 tests, 41,634 of 42,587
pairs matched and all 8,247 overlapping signatures had a match.
The same 953 pairs missed. All 14 newly referenced signatures
already had suite-wide hits. MappingScorer and TautomerHelper bring
the number of groups with full overlap to 345. The 1,681 signatures
without a direct reference include 383 hits, 1,154 misses and 144
without counters.
