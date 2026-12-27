# Interpreting the December 27 review queue

## What was counted

At the time of the question, 591 proposals were awaiting review. All
591 patch commits and all 591 matching draft files were dated December
27 in Zurich. The earliest commit was at 11:00:11 and the latest at
20:12:19. The earlier 103 submissions are a different set. PRs
[188](https://github.com/Actelion/openchemlib/pull/188) and
[189](https://github.com/Actelion/openchemlib/pull/189) were both
merged. No acceptance rate for the pending set follows from those merges.

| Checkpoint | Pin characterizations | Java tests |
| --- | ---: | ---: |
| Previous evening, 16f7c1f | 106 | 525 |
| Before the latest work session, cb02985 | 601 | 2,012 |
| Question snapshot, d62d5b5 | 694 | 2,365 |

There were 588 additions to the pin registry and no removals between
the first and last rows. Of these additions, 587 relate to 585 local
drafts because three tautomer cases share a proposal. One addition,
carbon dioxide, refers to an earlier upstream PR. The remaining six
pending drafts cover four documentation changes and two regressions
only seen after the pin. That gives 591 drafts. The subsequent
attached-hydrogen proposal is outside this snapshot.

The observed behaviors were counted at method and input boundaries.
A family of related symptoms can share a cause and a fix. Parallel
work, reusable test harnesses and systematic variation of atom order,
state, file conventions and numerical limits increased throughput.
The 591 proposals had 215 distinct primary file paths and referenced
180 evidence documents. Of them, 494 shared their primary path with
another proposal. There were 19 in the bundled Smile Math.java and
17 in IntVec.java. Neither a source file nor a test is a reliable
unit for counting independent causes. The same pinned revision was
used throughout. The tests were selected for likely weaknesses, so
a defect rate for OCL or for typical user operations cannot be inferred.

## A reproducibility check across the day

The 591 pending entries were sorted by patch commit timestamp, breaking
ties by draft ID. Beginning at position 25, every fiftieth example was
selected through position 575. The Java examples were compiled for
Java 8, then executed with assertions enabled on 8b796f0e, fca222ea,
4a80692d, the isolated proposal and combined build 210. All 60 runs
matched the respective before and after examples. This replays the
examples used to develop the fixes. It does not independently establish
the intended contract or the absence of side effects.

| Example | Observed behavior | Review question |
| --- | --- | --- |
| [bondlength-001](bond-length-set.md) | Exact lookup misses the first table row | Which callers use the fallback geometry? |
| [pdb-006](pdb-assembly.md) | A second candidate hydrogen site is skipped | How often does the constructed metal geometry occur? |
| [dwar-003](dwar-entry.md) | The end tag is another opening tag | Which readers recover from the malformed template? |
| [docking-006](rf-density.md) | A supplied factor keeps its earlier value | Is the output defined for missing maps? |
| [bitarray-002](fragment-bit-array.md) | A serialized length of 49 reads as 1 | How should older affected records be handled? |
| [extfunc-005](extended-group-functions.md) | The counter misses methyl isocyanide and counts nitrogen gas | Which charged representations are in scope? |
| [arraycalc-011](array-text.md) | A shorter row acquires a null | Is rectangular input required by callers? |
| [structurecalc-004](structure-calculator.md) | A chain immediately traverses the same bond backwards | What policy is appropriate for cycles? |
| [treewalk-003](tree-walk.md) | An empty query causes an index exception | Should it be rejected or return zero matches? |
| [synthon-001](synthon-assembly.md) | Input order can change alkene configuration | Prioritize silent stereochemical changes on valid examples |
| [cdx-006](cdxml-import.md) | The coordinate cleanup option is lost | Confirm which importer paths are affected |
| [inventor-002](ring-templates.md) | A requested E configuration is drawn as Z | Review the proposed templates across ring sizes |

## Review priorities

Investigate silent chemical changes and invalid persisted data first.
Check a real caller, valid input, an independent expected result,
affected revisions and compatibility before recommending publication.
Group related cases for review. Distinguish evidence for the symptom
from evidence for a particular remedy. For instance, the [SMARTS list
change](smarts-guess.md) corrects amine matching but exposes a separate
attached-hydrogen issue when applied alone. A passing example is
insufficient to establish that a patch is safe to combine or submit.

The draft count is a review workload. The number of distinct,
maintainer-confirmed defects in this pending set is unknown.

## Internal severity

One later proposal, smiles-011, brought the queue to 592. The initial
manual triage used proposal titles and recorded examples, with an
additional pass over high-impact candidates. A score estimates the
impact of the observed behavior when triggered. It makes no claim
about prevalence, independent confirmation or safety of the fix.

| Level | Drafts | Typical consequence |
| --- | ---: | --- |
| S3 High | 80 | Silent loss or alteration of molecular identity, structure, mapping or stored records. An example is synthon-001 reversing E/Z. |
| S2 Medium | 340 | Incorrect calculation or search, or a failed supported operation. For example, smiles-011 admits an ether for an oxygen bearing H. |
| S1 Low | 153 | Limited compatibility, resource, display or boundary failure. An example is treewalk-003 on empty input. |
| S0 Minor | 19 | Documentation, diagnostics or cosmetic details such as svg-004 stroke rounding. |

The local app shows the level beside each draft. Highest first is
the default. The sort preference is saved per browser and the original
queue order breaks ties. The four counts jump to each group's first
draft. Submitted PRs keep their previous ordering. A new or changed
patch without a matching rating appears last as unrated. Assign a
level before adding future drafts. Never include the score in the PR.

### Replay of the initial S3 group

All 80 examples were recompiled with Java 8 as the target. Each
was run on the pin, release 2026.12.2, snapshot 4a80692d, the
isolated patch and the combined build 210. Across 400 executions,
each example had the same exit code, stripped standard output and
first diagnostic line on the three unchanged builds. The same
comparison gave a different outcome shared by both patched builds.
All 80 patched examples exited normally. The malformed RXN example
still logs the deliberate number format error while reporting the
invalid connection table. This replay measures consistency of the
examples. It gives no estimate of how often these inputs occur or
whether all callers will accept the proposed behavior.
