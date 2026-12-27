# Exhaustive atom and bond fragment generators

`FragmentGeneratorTest` covers the public API of `chem.mcs.ExhaustiveFragmentGeneratorAtoms` and `ExhaustiveFragmentGeneratorBonds`. The generators enumerate index sets. Symmetry-equivalent sets remain distinct. Inputs have neighbor helpers or higher, as required for OCL counts. `ExhaustiveFragmentsStatistics.create` uses ring helpers, starts at one bond and reads each generated size. The parallel generator also requests bond index sets.

## Independent enumeration

All 64 simple graphs on four carbon vertices are supplied in forward and reversed bond order with endpoints reversed. These are topology cases only. Some are disconnected or strained. A subset is counted if flooding inside it reaches every member and it includes the requested root, if present. Bond connectivity is computed from shared endpoints in the input edge list. The expected sets are independent of OCL neighbor lists, canonicalization and traversal order.

* For 384 graph, ordering and maximum-size combinations, the test checks each atom size from two to the requested limit and each root at that limit.
* For 488 whole and rooted bond searches, every size through six is compared. Single-edge graphs are covered separately along with a larger graph limited to one edge. Masks are read by scanning 128 bit positions because a separate `BitArray128` copy issue can truncate the reported size. This distinction also checks for bits outside the expected domain.
* Paths at 256 atoms and 128 bonds exercise the accepted limits and adjacent invalid inputs. Propane with explicit ordinary H is checked at neighbor, ring, CIP and symmetry levels. D, T and Br positive controls include parsing the generated IDCode and checking element and isotope independently.
* Only the initial atom object pool is reduced in routine JUnit runs. The constructor normally allocates eight million records eagerly (about 2.25 GB in a local run). The mutable `CAPACITY_FRAGMENTS` is restored in a synchronized `finally` immediately after constructing a 1,024-entry pool. No scientific limit or final constant is changed. This pool can expand. Standalone examples were checked in separate JVMs with the default pool and a 4 GB heap.

## Findings awaiting review

The committed `PIN` branch records Java observations. A temporary copy checks the proposed behavior.

| ID | Observation | Proposed correction |
| --- | --- | --- |
| fraggen-001 | Ethane yields zero one-atom results even though rooted generation supports that size. Reading the one-bond results throws a generation-required exception. | Retain atom seeds in the size-one table. Allow the ordinary completion path after bond seeding. |
| fraggen-002 | Ordinary H on propane creates a third pair outside the atom domain and an extra two-bit mask classified as one bond. Converting the pair to an IDCode throws. At 32 heavy atoms the neighbor bit vector can already overflow during generation. | Use `getConnAtoms` for expansion in both generators, consistent with the seed and conversion ranges. D and T remain indexed. |
| fraggen-003 | A second rooted call changes the first list by reference. A prior full generation leaves the completion flag set although only the most recent root remains in the table. | Return a shallow list snapshot and invalidate full results during rooted generation. Records remain pooled across molecule changes. |
| fraggen-004 | A successful rooted generation followed by a capacity failure exposes 58 of the 61 two-bond paths on a 62-bond chain. The capacity flag remains false. | Clear completion before each attempt. Flag the capacity exception and rethrow it. Both initialization and expansion exhaustion plus a successful retry are tested. Internal early breaks are flagged too, but those paths were not independently reached. |

## Verification

Maven `-Dtest=FragmentGeneratorTest` passed eight tests without skips. JUnit passed twice on 8b796f0e and once each on 2026.12.2 and 4a80692d. On each unchanged build the corrected expectations failed exactly in `singleton`, `hydrogenDomain`, `rootedLifetime` and `interruptedGeneration`. Each isolated snapshot patch removed just its own failure. Both combined pin and snapshot builds passed all eight. The four Java 8 examples were exercised on the three unchanged builds, the corresponding isolated snapshot corrections and both combined builds. Graph overload, graph state, MMP and MCS checks passed 36 tests on the pin and on the combined pin build.
