# 3D exit geometry and connected fragments

ExitGeometryTest exercises FragmentGeometry3D, Fragment3D and Fragmenter3D.
All fixtures are synthetic. Angles are in degrees for exit comparisons and
radians for torsion descriptors. Coordinate perturbations used in the
fragment enumeration exercise encoding and bookkeeping only. No expectation
of a physically minimized structure is implied.

## Reference checks

- Both selected-atom and star-label modes are checked with known root and
  exit indices. The center is the arithmetic mean of both endpoints of each
  exit, with repetitions when several exits share a root. Distinct element
  labels and mixed multiplicities check footprint matching.
- An independent backtracking enumeration lists every element-preserving
  assignment. Swapping unequal axial lengths requires a nonidentity order
  for both the fit and the angle check. A translated quarter turn, a cyclic
  axis rotation and a reflected tetrahedron check rotation direction,
  preservation of input coordinates and rejection of a mirror fit. The
  coordinate and angular tolerance for the synthetic rigid examples is
  1e-10. Orthogonal and opposite vectors supply 90° and 180° controls.
- Each C4–C9 alkane path has two terminal ethyl units and one singleton per
  remaining carbon. Every contiguous interval of these units is a connected
  fragment. Its exposed ends give the number of exits. For a central carbon
  with k ethyl arms there are k isolated arms and 2^k combinations containing
  the center. The fragment counts preserve multiplicity across chemically
  equivalent positions.
- The panel decodes each tested fragment and checks the exit indices against
  the canonical star labels. It exercises size, exit and flexibility limits,
  ring exclusion from rotors, source IDs, list reuse, salt removal and
  explicit hydrogen toggling. Butane contributes ten hydrogens to the full
  structure and five on each ethyl part when enabled. Fragmenter3D mutates
  its input and reuses the returned list.
- Fragment3D's typed equality checks ID and torsion tolerance, including a
  wraparound pair. Object equality still uses reference identity. Opaque
  record values are used only for the getter and typed-equality checks.

## Candidate differences

| ID | Observation | Candidate and scope |
| --- | --- | --- |
| frag3d-001 | Three equal exits give three copies of identity. Direct index, alignment or angle calls before counting permutations can throw. | Resolve a requested order by successively choosing among remaining same-element exits. Retain identity at index zero and cache up to 64 rows. |
| frag3d-002 | Explicitly refreshing a changed atom selection leaves the old footprint, ordering, permutation table and center. | Recalculate the same derived fields as a fresh geometry and invalidate the cache. |
| frag3d-003 | With carbon at zero and a selected hydrogen at one, the virtual root is placed at 0.7 and the center at 0.35. | The upstream comment calls for lengthening the bond. Reverse the displacement to give 1.3 and 0.65, preserving the existing 30% heuristic. |
| frag3d-004 | Pentane can produce five or six pieces depending on atom order. For three ethyl arms the two tested orderings yield seven and nine instead of eleven. | Grow a connected set at every member before relying on deduplication. Additional valid fragments and changed output order are possible. |

The permutation interface uses an integer count. Products beyond that range
raise ArithmeticException in the candidate. A supplemental bounded-heap run
exhausted 1–8 equal exits, sampled identity and the last 500 indices at 9–12
and checked overflow at 13. The connected-set check shuffled atom indices 60
times for each of two, three and four ethyl arms with Java Random seed 691215.
The original omitted pieces in 15, 60 and 60 trials respectively. The isolated
and combined candidates recovered the expected count in all 180 trials per
build. Large branched molecules can have exponentially many valid sets. No
performance claim or threshold change is intended.

## Limitations and verification

A geometry with zero exit vectors can still have a nonfinite alignment
center. An empty fit has no defined geometric reference here. Mixed missing
and populated torsion descriptors, live coordinate edits without explicit
refresh, and near-threshold floating-point sums under atom permutations are
outside the established contract. No scientific exception is approved here.

Use the JUnit console with -c ExitGeometryTest. All 14 tests passed on the pin
8b796f0e9e24, release fca222ead6ce and snapshot 4a80692d978b. Each isolated
candidate changed only its dedicated challenge, and the combined corrections
passed their separate expectations. All 24 patch orders gave identical
sources. Four Java examples were checked on each unchanged, isolated and
combined build (36 runs). Adding HydrogenAssemblyTest and the prior hydrogen
assembly candidates gave 22 passes per build with either set of applicable
geometry expectations.

Focused JaCoCo 0.8.13 entered 22/22 FragmentGeometry3D methods, 4/4
Fragmenter3D methods and 7/7 Fragment3D methods. Including BaseFragmentInfo
and ExitVector, the panel entered 37/37 methods, 282/282 executable lines and
149/151 branches.

Worktree integration with `python3 scripts/project.py verify` passed 948 tests
with 119 previously registered corrected differences before registration of
these four candidates. Rust implementation stays blocked.
