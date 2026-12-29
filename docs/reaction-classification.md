# Reaction classification

ReactionClassifierTest checks both classify overloads and
getClassificationResult. It runs classification in a new JVM in a JUnit
temporary directory. The child runs against the same library as the parent.
During coverage it appends to the same execution file. No user file is used
as a sentinel. The early database-type error in the fresh-instance control
precedes any output.

## Independent expectations

- Replacing bromine with hydroxyl on a mapped methyl carbon changes the
  substituent. Oxidation of methanol to formaldehyde and reduction of ethene
  to ethane change bond order in opposite directions. Each has one reaction
  unit. S, X and RA are observed Java names for these three examples.
  Unchanged methane supplies the no-change case.
- A classification must leave unrelated files intact. Compare a sentinel
  and a directory named errout.txt. The debug writer truncates the first
  and the unconditional close fails for the second (reaction-006).
- Reusing a classifier after success must agree with a new instance when
  the next call fails. A requested database index for an ordinary Reaction
  returns 28 and a threefold reactant map returns 2. In both cases the pin
  returns the last success from getClassificationResult (reaction-007).
- The fragment count occupies slot zero. Linear unmapped chains of 1, 63
  and 64 atoms must fit. With 65 and 66 atoms the declared limit should
  produce 11. Check each side against methane. On the pin every chain from
  64 through 66 reaches an invalid index (reaction-008).
- Mapping numbers identify pairs. Renaming the only pair does not change
  the substitution or permit changing the input labels. Test 1, 127, 255,
  256, 511, 512, 513, 999 and 32767. The pin throws from 512 onward
  (reaction-009). Use a fresh classifier for each label so that an early
  error is distinguishable from reaction-007.

The proposed upper bound is a policy choice. Canonizer writes the bit width
of a map number in four bits. Fifteen bits cover values through 32767.
Returning a new code 29 for 32768 and Integer.MAX_VALUE bounds allocation.
The error code requires upstream review. Classification of database indices,
exhaustive duplicate remapping and all reaction families remain open.

## Retrying a failed remap

[ClassifierRemapTest](../validation/java/src/test/java/ClassifierRemapTest.java)
uses a separate JVM for each synthetic reaction. If a reactant is used twice,
two matching copies of its mapped fragment may be needed. A failed search
for that second copy gives no basis for adding another reactant. This is
a narrow expectation about insertion. Mapping cleanup can still edit atoms.

Use ethyl bromide and ammonia as the two reactants. Label the terminal
methyl 4 and the ammonia nitrogen 2. The table shows the result code
and reactant count after two calls on the same reaction and classifier.

| Carbon bonded to Br | Product mapping | Pin, release and parent | Proposed pool |
| --- | --- | --- | --- |
| 5 | Two complete ethyl groups in diethylamine | 0/3 then 0/3 | 0/3 then 0/3 |
| 5 | Both methyls in dimethylamine labelled 5, methane labelled 4 | 9/3 then 9/4 | 9/2 then 9/2 |
| 511 | Two complete ethyl groups | 9/3 then 9/4 | 0/3 then 0/3 |
| 32766 | Two complete ethyl groups | Array bounds exception twice | 9/2 then 9/2 |

The split product cannot supply a complete mapped ethyl group. The same
failure is reached with a complete group if only one fresh label remains
and two are required. This independently exercises the existing remap error
without a decision on the new upper limit. Retrying should leave the count
at two in either failure case.

In `ensureCleanMapping`, the copy is inserted at the original reactant's
position before `tryRemapFragment` is called. Both educt arguments therefore
refer to the copy. In the proposal, the copy is passed once and inserted
only on success. The successful path still assigns fresh labels to the copy
and product. S2-B is proposed for the retry issue. The input is mutated on
a reported failure and the failure contract is implicit.

## Interactions between drafts

[ClassifierSequences](../validation/differential/ClassifierSequences.java)
runs 265 calls per build. It varies manual and automatic maps, fresh,
neighbour and CIP helper states, both fragment sides, all three index modes
for database reactions, and retries. It compares unit names, indices, main
class, stereo and highlighted atoms across successful retries. Those are
stability checks. They do not independently establish the scientific
correctness of the indices or classes.

- With reaction-group-008 alone, a duplicate methyl label of 512 now
  succeeds. The product registration number changes from 703 to −1.
  The same shift was already possible at label 5. Include
  [dbreaction-001](review-reactions.md) when extending this path.
- The new error 29 can expose the stale result of a successful previous
  call, just like errors 2 and 28. The proposed reaction-007 behavior
  agrees with late errors that already clear the result. Whether a caller
  expects access to the last success still needs upstream review.
- Neither the registration fix nor a larger table prevents insertion on
  error 9. Without deferred insertion, 18 failed attempts in nine retry
  sequences grew the reaction. The second attempts also changed existing
  labels. This occurred in all three index modes.
- The three Reaction state checks for reaction-group-010 fail independently
  when that draft is omitted. The classifier reads atom labels directly.
  The file sentinel and directory checks isolate reaction-006. All runs
  used new test-owned directories.

### Reproduction

Set `JAR` to an absolute path. This observation command counts mismatches
against the proposed behavior on historical builds. Omit `observe` to
require every check to pass. Run each probe in a fresh directory.

```sh
classes=$(mktemp -d)
work=$(mktemp -d)
javac -proc:none -cp "$JAR" -d "$classes" validation/differential/ClassifierSequences.java
(cd "$work" && java -ea -Xmx192m -cp "$classes:$JAR" ClassifierSequences "$work" observe)
```

The pin 8b796f0e, release 2026.12.2 and parent 4a80692d gave identical
summaries. All 64 subsets of the following edits were exercised on the
parent. The 63 nonempty subsets were applied in table order and reverse
order with identical resulting source. The three reaction classes were
compiled with `javac --release 8 -proc:none` and placed before the parent
jar on the class path.

| Source | Change |
| --- | --- |
| 6e7ca8bf | Disable default file logging |
| 998b2298 | Reset the previous result |
| 8fddabad | Size fragment and mapping tables |
| 40559364 | Read live Reaction state |
| 6b70a0b6 | Preserve participant IDs on insertion |
| Deferred insertion described above | Insert only after a successful remap |

All six edits together passed 1,512 checks. Adding deferred insertion
to the broader draft tree 78811c5e also passed 1,512. Unchanged builds
complete fewer checks when the classifier throws. The four JUnit cases
and eight existing classifier tests passed with pinned expectations on
each unchanged build and with candidate expectations on both combinations
and on the classifier and registry pool alone. The ordinary and split
controls also passed with deferred insertion alone. No concurrency,
transactional rollback of other edits or exhaustive remapping is claimed.
