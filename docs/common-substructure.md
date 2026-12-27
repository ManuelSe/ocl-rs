# Maximum common substructure in small labeled graphs

`CommonSubstructureTest` targets the public API of `chem.mcs.MCS` and its `MCSFunctions` callers. The documented input order is respected throughout. Targets have at least as many bonds as fragments. A common substructure here contains at least one bond. `PAR_CLEAVE_RINGS` is the default. Other modes are exercised separately. The score is the matched bond count divided by the larger bond count.

## Independent expectations

For a pair of connected simple paths or cycles, a connected common graph is either a path or a complete cycle. The latter requires equal lengths and the same cyclic word up to rotation and reversal. Otherwise the longest shared contiguous word in either direction gives one more atom than the number of matched bonds. On cycles a word may wrap once but may never reuse an atom. No OCL matcher or encoded structure supplies the expected word.

* All 3,969 C/N/O paths with 2–4 atoms in the target and 2–3 atoms in the fragment were checked in supported size order. All 64 exclusion masks on CCOCCO against CCO were checked by blocking those target positions.
* All 1,280 binary C/N cases for 3- and 4-atom cycles against the corresponding chain, chain against cycle with an extra target atom, and equal-sized cycle pairs were checked. Atom and bond indices are perturbed. The identity of a symmetric match is left open. Every selected edge must be supported by the reported injective, element-preserving atom map. Additional controls include an unmatched double bond, ring retention, a whole aromatic ring, a charged isotope-labeled partial hit and explicit hydrogen.
* All 120 atom orders × 6 bond orders of NN.CNO against FCNO were checked. The unique CNO component maps to the final three atoms. A smaller matching component is deliberately ignored when the largest one cannot match. Supplied arrays are reused, and subsequent connected searches check that the component translation does not persist.
* A disconnected target checks distinct maximal hits, CC and NO. Convenience methods cover a shared structure across three inputs, scores and the remaining structure after removing matched bonds.

## Findings awaiting review

The committed `PIN` branch records observations from 8b796f0e. Only a temporary test copy uses the corrected expectations.

| Finding | Observation and source | Proposed change |
| --- | --- | --- |
| mcs-001 | After CCCO versus CCO, reusing `MCS` with NNN returns no common graph but exposes the old atom mapping and score. A fresh failed search throws on `getScore()`. A partial bond-array search alone can leave a stale score. | Reset both cached results in `init`, save the selected candidate on the mapping path, and return zero for no overlap as already done by `MCSFunctions.getScore`. |
| mcs-002 | Copying by atoms in `getSubFrag` closes an opened ring. Butane versus cyclopropane gives one common bond instead of two. Independently, `getBondArrayMolecule` marks every edge between matched atoms, so a propane match in cyclopropane removes all bonds in `MCSFunctions.getRemainingStructure`. | Copy and map only the selected bonds. Both changes are needed as opening cyclopropene against cyclopropane otherwise exposes a new false target closure. `MCSFast` also copies selected edges. `DockingEngine` uses these masks for constraints. |
| mcs-003 | The discarded output of `stripSmallFragments` leaves the fragment mask and atom map indexed to the reduced copy. For NN.CCO the N–N bond may be marked and the terminal C–O bond omitted. | Keep the original index translation and apply it to both outputs, retaining the documented largest-component policy. |

## Verification and limits

Maven `-Dtest=CommonSubstructureTest` passed all nine tests, with no skips. JUnit passed on two pin runs, 2026.12.2 and snapshot 4a80692d. The three corrected expectations failed exactly in `searchReuse`, `ringEdges` and `disconnected` on all unchanged builds. Each isolated snapshot correction resolved only its own test. The combined corrections passed all nine on the pin and snapshot. All three Java 8 examples ran on the three unchanged builds, their isolated snapshot corrections and both combined builds. Docking, reaction search, substructure and stereo editing checks passed 34 tests on both pin and combined pin.

An additional local extension to 3–6 atom cycles gave 21,760 comparisons. The 1,938 incorrect maxima and 646 inconsistent target masks fell to zero with mcs-002. An independent local stress test of 2,000 seeded C/N graph pairs enumerated connected injective assignments of 3–6 atoms. Size discrepancies fell from 313 to two and mask discrepancies from 362 to zero. Both residuals predated the patch. A separate investigation concerns premature removal of pending search candidates in branched graphs. No general guarantee is made for fused rings, metal coordination, custom matchers, disconnected component ties or large searches.
