# Reaction search interaction review

## Merge order and grouping

The four local proposals apply cleanly in all 24 orders on 4a80692d. Both edited Java files were identical across those orders. The review of actual selection exposed a sequencing risk.

**Correct the match decisions before enforcing the cap.** With a limit of one and the invalid candidate finishing first, the original search returns both rows. Applying only the cap and wait change makes the invalid candidate the entire result. The correct match is excluded. With both relevant changes, only the valid row is returned and the search is successful. Reversing the finish order with the cap alone keeps the valid row but falsely reports a limit hit.

| Symbol | Draft and revision | Review scope |
| --- | --- | --- |
| E | rxsearch-group-004, 9de5fdbe | Exact participants, bare codes and stereo-free lookups |
| R | rxsearch-003, 7c84cd61 | Retron counts when row fingerprints are absent |
| L | search-group-005, 5edc6327 | Match reservations and worker waits |
| P | search-group-006, 69118b79 | Progress range, values and active status |

Apply E and R before L where possible. The risk comes from existing false positives consuming a newly enforced slot. There is no source dependency between the two kinds of matching. E requires [regeneration of stereo-free keys](reaction-rows.md). R can be reviewed without migrating keys. Keep them separate. L and P can be combined as **Report search status and limits consistently across workers** if fewer requests are preferred. Both concern the same two search engines. Keep the progress-only evidence distinct from the result loss below. There is no reason to include a key migration in that worker change. The sequence recommendation assumes exact source codes are available. Key-only multi-component lookups remain ambiguous.

## Exercise

[ReviewReactionSearch.java](../validation/differential/ReviewReactionSearch.java) is a standalone JDK 21 probe. Provide the tested classpath in `CP`. For an isolated subset, apply its listed revisions as diffs against 4a80692d in a disposable source tree. Compile the two changed classes with `javac --release 8 -proc:none` against the parent JAR and put the output directory ahead of that JAR.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/ReviewReactionSearch.java
timeout 35 java -ea -Xmx192m -Djava.awt.headless=true -XX:ActiveProcessorCount=2 \
  -cp "$out:$CP" ReviewReactionSearch
```

All 60 rows are printed before the summary assertion. The separate listener check is reported on standard error. Uncorrected or partly corrected builds should exit nonzero. This probe is outside the default suite because it fixes the JVM processor count and deliberately observes worker termination.

Each search scans 2,048 records in descending assignment order. A filter admits rows 2, 1 and 0. Row 2 has no reaction, code or descriptors. The last two rows are synchronized inside their descriptor or key callbacks, after any initial count check. One worker waits for the designated leader thread to terminate. The search is repeated with each row leading. The timeouts guard against deadlock, without using elapsed time to decide a match. The runner checks all filter visits and verifies both workers have terminated. The progress samples are sorted because callback delivery may be reordered.

Ten cases run with each order and limits 0, 1 and 2. Zero is unlimited. A surplus hit must trigger the limit status, while filling the final slot exactly is successful. The inactive search channel is capped at one throughout.

* Ethanol oxidation introduces one carbonyl. Both rows should match with either, both or neither side fingerprint present. Missing product fingerprints also challenge reduction followed by formation. Reduction removes a carbonyl, so only the formation row qualifies.
* In STABLE_ZERO, propanal becomes acetone, leaving the carbonyl count at one. Neither row has a reactant fingerprint. Only ethanol oxidation in row 1 increases the count. R prevents row 0 from being admitted.
* In SWAPPED_ZERO, allyl alcohol and propanal trade sides while propylene oxide and acetone stay on their respective sides. The two reactions differ in participant identity despite the shared legacy key. Only row 1 has the requested sides. E excludes row 0. This reuses the [participant control](reaction-search-boundaries.md) under a constrained completion order.
* Both identical oxidations match strict searches with and without metadata and the stereo-free search with whole-reaction keys. The fixtures contain no stereo. These cases check the interaction with worker limits, leaving the broader normalization and migration panel to [reaction rows](reaction-rows.md).

## Observations

The table counts cases where **rows or terminal status** differed from the chemical and limit expectations. Each line was run both with and without P. That change left these columns invariant when the status exception was caught inside the callback.

| Match and worker changes | Different rows | Different terminal status | Either out of 60 |
| --- | ---: | ---: | ---: |
| Parent | 48 | 14 | 48 |
| E | 34 | 14 | 34 |
| R | 28 | 14 | 28 |
| L | 40 | 12 | 42 |
| E + R | 14 | 14 | 14 |
| E + L | 23 | 6 | 24 |
| R + L | 17 | 6 | 18 |
| E + R + L | 0 | 0 | 0 |

All 60 cases without P additionally showed an absent range, sample values −2046 and −1022, and an out-of-range status lookup in each worker. With P the range was 0 to 2048, samples were 1 and 1025 and both statuses were `running`. A listener following JProgressDialog's relative convention would interpret the negatives as increments totaling 3068. The corrected samples indicate rows assigned, without promising completed rows or a final update at 2048.

**A public status read can also truncate a search.** A separate progress listener calls `getCompletionStatus()` at each update on a fully indexed, unlimited oxidation search. A private thread group records uncaught worker exceptions, leaving JVM-wide handlers untouched. Without the status correction, each worker stops at a progress callback with ArrayIndexOutOfBoundsException. The controller reports `successful` with no hits. With the correction both labels are `running` and both matching rows survive. The original isolated range change a23a2c4b alone still loses the hits. The isolated status change a92d20bc alone restores them despite the bad progress values. No internal consumer of this getter was identified on the parent. This demonstrates a possible public listener impact, without attributing missing rows to negative progress values alone.

The pin 8b796f0e and parent produced identical tables. All 16 parent subsets, the pin and the combined tree 6aa99d18 were run twice. E + R + L + P and the combined tree passed all 60 cases and the listener check each time. Their ReactionSearch sources matched. StructureSearch also contains separate similarity work in the combined tree. This review exercises the reaction engine, leaving structure searches, interruption, cancellation, elapsed-time limits, earlier cutoffs and external row stores outside this matrix. See [worker checks](search-execution.md) and [interrupted waits](reaction-search-boundaries.md) for the existing complementary tests. No rating, approval or submission is changed by this evidence.
