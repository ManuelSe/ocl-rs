# Substructure tree traversal

TreeWalkTest covers SubStructSearchExhaustiveTreeWalker through its public
interface, including the internal PossibleMappingsFrag2Mol stack. No other
production callers were found on the pin. Both operands are prepared with
helper arrays through CIP. The class reads ring membership and delocalization
directly, so cold helper arrays are outside this panel.

## Independent reference

An injection is enumerated in fragment index order. Each assigned point must
be distinct, have the requested element or a query attachment point (atomic
number zero), and preserve the order of every required edge. Extra target
edges are allowed. The expected set comes from handwritten adjacency matrices
and labels. No search package supplies the oracle.

On the small graphs below, every returned row must belong to the set and
every admissible embedding must intersect a returned row. This last condition
checks greedy maximality. It does not prescribe a maximum packing or one
particular choice between equivalent atoms. The pin's overlap discrepancy is
separately exposed by linear, ring, branched and nitrogen examples.

- 1,008 path searches combine every C/O word of length one through six with
  eight single-bond patterns.
- All simple labelled carbon graphs of degree at most three give 75 query
  graphs of size one through four and 843 target graphs of size one through
  five. Of 63,225 pairs, 9,300 fail the size checks. Another 25,231 have a
  disconnected query after these checks. The remaining 28,694 are exercised
  by the committed enumeration. This is graph coverage without a claim that
  each topology is a stable chemical species.
- Handwritten cases include permutations on both sides, extra host edges,
  branching, absent and wrong-order closure bonds, a two-cycle system, nitrile
  versus imine, alternate benzene bond orders, disconnected targets, explicit
  hydrogen and deuterium. Repeated searches exercise backtracking, reset,
  saved results and capacity at 63, 64, 65 and 256 target atoms.

## Limits of the comparison

The walker checks degree and atomic number, then compares bond types or
accepts two delocalized bonds. Charge and isotope mass are not compared as
separate predicates. Ordinary hydrogen can be implicit while deuterium
remains a vertex. On these fixtures, a directional single bond distinguishes
the parsed tetrahedral pair but opposite alkene parities with identical bond
types match. The generic any-atom feature, a positive element list and an
exclusion feature do not reproduce general SSSearcher semantics. These are
observations only. No claim of full stereo, SMARTS or SSSearcher equivalence
is intended. The fixed workspace is 256 atoms with eight slots for each
non-root candidate stack and ring-closure list. Larger inputs have not been
approved as a supported contract.

## Findings under review

- **treewalk-001** An atom or bond count rejection returns zero with old matches
  and possibly the old overflow flag, or a null list on the first call. Reset
  the two current-result fields before the size checks and retain previous
  list objects for callers already holding them.
- **treewalk-002** Despite the hardwired non-overlap mode, a previously used
  atom may be polled as the next root. Ethane in propane returns both [2, 1]
  and [1, 0]. Check availability when polling a root. Of 28,694 connected
  traversals, 4,857 returned overlaps on the pin and none did after the fix.
  All 23,837 previously disjoint result lists kept their order and contents.
- **treewalk-003** A prepared empty fragment leaves the starting index at −1
  and throws. Return zero with a fresh empty result, consistent with the
  general searcher's zero count for this input.
- **treewalk-004** The single tree cannot visit disconnected fragment atoms.
  Unassigned indices reach ring-closure processing. An IllegalArgumentException
  is proposed in place of the array index error after traversal. This is an
  API decision for review. Returning zero can silently lose matches, since
  SSSearcher finds C.O in CCO. Disconnected query support is a separate
  algorithmic change. The 25,231 disconnected traversal attempts all threw
  on the unchanged builds. Existing size rejections and connected queries in
  disconnected targets are retained.

## Reproduction and evidence

Select TreeWalkTest in the JUnit console. The 16 tests pass against the pin
8b796f0e9e24, release fca222ead6ce and snapshot 4a80692d978b. Each isolated
patch changes only its challenge. All four corrected expectations pass
together. All 24 application orders produced identical sources on each build.
The four standalone examples were checked on unchanged, isolated and combined
builds (36 runs). Rings, parities, CIP and both symmetry levels were also
tested on the unchanged and combined implementations.

Focused JaCoCo 0.8.13 reports 18/18 methods, 220/220 lines and 99/102 branches
in the walker. PossibleMappingsFrag2Mol has 18/19 methods and 43/55 lines
entered through the walker. Only its diagnostic string method was missed.
A supplemental package-local probe checked parent and child strings, stack
order, reset and fixed processing indices separately, without counting it
as tracked coverage. The supplemental graph scan also exercised the 9,300
early exits and 25,231 disconnected traversals on each build.

Worktree integration with `python3 scripts/project.py verify` passed 934 tests
and reproduced the 119 previously registered corrected differences, before
registration of this panel's four candidates. Rust remains blocked.
