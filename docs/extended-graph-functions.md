# ExtendedMoleculeFunctions graph and selection helpers

`ExtendedGraphFunctionsTest` uses all 75 labelled simple graphs on one
through four sites. Testing all carbon and nitrogen assignments gives
1,098 inputs. The graphs are combinatorial controls with valence-compatible
degrees. No stability of strained ring systems is assumed.

## Independent expectations

- An edge bit set gives a single bond, an unset bit a missing bond. All-pairs
  distances use Floyd–Warshall on the input bits. The matrix helper accepts
  paths of exactly the limit despite the phrase “less than” in its comment.
  The full matrix uses the bond count as the limit. Reused matrices are
  checked with decreasing limits, including zero.
- A site lies on a cycle if two of its neighbors remain connected after it
  is removed. A cut vertex separates two remaining sites. The linking test
  rejects inputs already split into components.
- All subsets of each assigned graph exercise selection, adjacent hetero
  atoms and isolated carbon. Atomic-number inclusion, counts and minimum
  degree use the assigned elements and original edges alone. For
  `containsSolelyAtomicNumbersFromHashSet` the name and actual behavior
  agree on universal membership. Its return comment describes the opposite.
- Sphere depth one contains the root. Distance below depth determines
  membership in 1,390 rooted selections. Atom maps locate retained sites
  after copying, including ring constraints on fragments. Each retained
  atom adjacent to any omitted atom gets one dummy in the dummy variant.

## Provisional upstream findings

| Finding | Failing expectation | Correction and independent check |
| --- | --- | --- |
| extfunc-001 · dummyBoundary | The dummy on the oxygen-centered depth-two sphere of CCON is bonded to N instead of C. | Use the original-to-fragment map. An additional 21,300 corrected sphere checks passed on C/N inputs. |
| extfunc-002 · markedQuery | Mapping a colored endpoint of CC to ethane misses one valid end. | Apply the position constraint in SSSearcher before equivalent mappings are collapsed. Of 17,224 endpoint checks with two-atom C/N queries, 1,114 were missed before and zero after. |
| extfunc-003 · carbonPairs | A ring carbon between two oxygens can hide a C–C bond elsewhere in 1,3-dioxolane. | Remove the early positive exit. Of 28,217 five-site C/N graphs with degree at most four for C and three for N, 180 wrong results dropped to zero. |
| extfunc-004 · valenceFilter | The nitrogen filter in ace452ea checks boron. | Change atomic number 5 to 7. The supplied neutral nitro drawing is deliberately malformed. The charge-separated nitro control and positive-charge exception are preserved. |

The marked-query contract specifies one colored atom. Tests use ordinary
searchable atoms. A query with no eligible marked site returns false in
the proposal. Multiple markers, excluded query centers and plain explicit
hydrogen centers are outside these expectations. The method keeps the
existing aromatic match mode. No production call sites were found for the
four affected helpers in upstream Java. External usage is unknown.

## Checks

Offline Maven `-Dtest=ExtendedGraphFunctionsTest test` passed eight tests.
JUnit Console repeated the pin 8b796f0e twice and reproduced the observations
on 2026.12.2 and 4a80692d. Setting `PIN = false` in an isolated copy gives
four expected failures per parent. On pin and snapshot, each isolated patch
changes only its own test. All four together pass 8/8 corrected tests.
Reverse patch application produced the same sources. Each Java 8 example
was checked on all three parents, both isolated builds and the combined
snapshot. The proposals await independent review. No accepted outputs changed.
