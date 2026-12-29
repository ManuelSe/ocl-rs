# Flexophore matching across reused operands

[FlexMatchPaths.java](../validation/differential/FlexMatchPaths.java) exercises
the [matching](flex-matching.md) and [assignment](graph-assignments.md)
candidates together. All 64 subsets of the six changes were compared on
`4a80692d978b`. Applying each subset in forward and reverse order produced
identical Java sources. The full set passed 478 checks and all 27 focused
JUnit tests. The broader review build `491c236b2f48` gave the same results.
This is local candidate evidence. The pin and its accepted expectations stay
unchanged.

## What changes together

- A single objective sees sizes 2, 63, 64, 3 and 2. Both operands are
  replaced in turn. With smoothing disabled, identical one-bin histograms
  overlap completely and disjoint spikes have zero overlap. Accepting 64
  points alone exposes four additional stale lookups and three additional
  nonfinite scores on this path. The two fixes for lookup state and full
  coverage remove all seven. A size of 65 still fails on either side.
  Size 64 uses a supplied identity assignment. Exhaustive search is confined
  to small graphs.
- Switching optimistic matching off restores each configured threshold.
  With the default seven-bin windows, shifts of four and six bins retain
  fractions 3/7 and 1/7. Thresholds of 0.15 and 0.65 distinguish these cases.
  After an invalid interaction type, valid operands are supplied again
  before comparison. No rollback on a throwing setter is assumed.
- An injected creation failure is followed by a real descriptor built from
  supplied coordinates on the same handler. The original exception must be
  available after failure and cleared on success. Phenol with zero, one or
  two preceding water fragments is tested with and without explicit
  hydroxyl hydrogen. The expected oxygen index is the number of preceding
  waters and the two node maps cover the seven phenol heavy atoms.
- `DescriptorHandlerFlexophore.getSimilarity(query, base)` reuses a matcher.
  Query mode is toggled around partial and singleton matches. The opposite
  argument order is used by `getBestMatch(base, query)`, including its
  caller `FlexophoreAtomContributionColors`. Permuted atom indices separate
  query point, heap position and original atom. Unmatched atoms stay
  uncolored and singletons still have no pair-based radii.
- For identical oxygen points, all permutations of up to four points must
  tie. Mapping two points into three or four gives six or twelve ordered
  choices. The expected partial score is `2 / (n * (n-1)^2)` from one
  covered edge out of n−1 on the base and two covered nodes out of n.
  Equality on the actual results disagreed with their ordered assignments
  in 36 of 216 comparisons. All expected alternatives were still enumerated
  on the parent. No lost search result was established for the equality
  issue.

The objective changes can be reviewed together because the 64-point path
also exercises cache invalidation and raw coverage. The handler changes can
share a creation and mapping test. Equality has a separate contract and can
be reviewed independently. No change here defines partial coverage for a
zero-length tree or establishes the prevalence of these inputs in real data.

## Results by omitted change

The following counts are failed assertions against candidate expectations.
Repeated checks of the same condition are counted separately. For every
subset, the rows for its missing changes reproduced the complete mismatch
list. Let k be 5 if bit 2 is present and 4 otherwise, since the original
guard stops the 64-point case early.

| Bit | Candidate | Failing paths when omitted | JUnit failures |
| --- | --- | --- | ---: |
| 1 | flexmatch-group-001 | direct 4k, directNode 2, threshold 4 | 2 |
| 2 | flexmatch-group-003 | capacity 1, diagnostic 1 | 2 |
| 4 | flexmatch-group-008 | atomMap 2, color 1, singleMap 6, singleton 4, singletonBest 4 | 3 |
| 8 | flexmatch-007 | cause 6 | 1 |
| 16 | flexmatch-009 | disjointScore 2k, origin k, rawMatch 3, rawTop 3 | 1 |
| 32 | flexmatch-010 | identity 36 | 1 |

The pin `8b796f0e9e24`, release `fca222ead6ce` and unmodified parent each had
101 mismatches in 427 checks and 10 focused test failures. The extra checks
on fixed builds come from reaching the maximum size, completing the atom
maps and examining additional returned assignments. The two fully patched
runs had no mismatches. Across 67 runs there were 30,292 checks and 1,809
JUnit executions, with 3,546 expected mismatches and 340 expected JUnit
failures. No focused tests were skipped or aborted.

## Replay

Use JDK 21. Set `OCL_JAR` to a single reference or candidate jar. Each line
prints the path, number of checks and number of mismatches. Use `observe`
to record historical differences. Omit that argument to require zero
mismatches.

```bash
work=$(mktemp -d)
javac -proc:none -cp "$OCL_JAR" -d "$work" validation/differential/FlexMatchPaths.java
java -ea -Xmx384m -cp "$work:$OCL_JAR" FlexMatchPaths observe
```

For a subset, use the unmodified parent jar and set `PATCH_REPO` to a
local Git repository that contains the six candidate commits. The hashes
are listed below in bit order. The example builds mask 63. Mask zero uses
the unmodified jar directly.

```bash
base=4a80692d978b4b6fa38967e702209d8f57c986aa
heads=(
  32130fc5f4c95c6c40bdf7750d6f54be9d9a2cd7
  f5998d4620351d822b4bd15c597eefb9ed5a931f
  f376b4da5a7c1080806b9cd3e99fafc5e3077f53
  2a969604655814f391a52b0cd789f962374b436b
  59a39a7a4d5b93e86d17d127e64bfb85915faa68
  da1dd5209579653fa2ca676aec763498337c8241
)
mask=63
overlay=$(mktemp -d)
mapfile -t files < <(
  for head in "${heads[@]}"; do
    git -C "$PATCH_REPO" diff --name-only "$base" "$head" -- src/main/java
  done | sort -u
)
git -C "$PATCH_REPO" archive "$base" "${files[@]}" | tar xf - -C "$overlay"
for i in 0 1 2 3 4 5; do
  if ((mask & (1 << i))); then
    git -C "$PATCH_REPO" diff "$base" "${heads[i]}" -- src/main/java |
      patch -s -p1 -d "$overlay"
  fi
done
mkdir "$overlay/classes"
(cd "$overlay" && javac -proc:none --release 8 -cp "$OCL_JAR" -d classes "${files[@]}")
java -ea -Xmx384m -cp "$work:$overlay/classes:$OCL_JAR" FlexMatchPaths
```

Use an absolute path for `OCL_JAR` in the subshell. For the focused JUnit
comparison, set `CONSOLE` to the standalone JUnit Platform console jar.
Compile temporary copies with candidate assertions enabled. Leave repository
tests unchanged.

```bash
for test in FlexMatchTest AssignmentTest; do
  sed 's/PIN = true/PIN = false/' "validation/java/src/test/java/$test.java" >"$work/$test.java"
done
javac -proc:none -cp "$OCL_JAR:$CONSOLE" -d "$work" "$work"/*Test.java
java -ea -Xmx512m -jar "$CONSOLE" execute -cp "$work:$overlay/classes:$OCL_JAR" \
  -c FlexMatchTest -c AssignmentTest --details summary
```

The separate repository-wide `python3 scripts/project.py test-java` run in
the analysis worktree reached the 120-second fork timeout during concurrent
runs. Full repository verification is tracked separately in the
[handoff](handoff.md).
