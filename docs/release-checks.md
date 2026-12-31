# Java release evidence checks

The [live gate](../validation/gate.json) is closed. The project status
and port commands do not accept a release packet. No reviewer identity,
approval key or trust anchor is configured. Passing a regression check,
merging a patch or approving a PR does not authorize a Rust implementation.

## Checks available today

Run `python3 scripts/project.py verify` on a prepared checkout. The
[review index](../validation/review-inputs.json) binds the pin, resources
and hashes of the validation, benchmark, inventory, contract, comparator
and reference inputs. The [review checks](../scripts/review.py) compare
test classes and method names, JAR identity, the attributed method map
and the unresolved registry. They reject seventeen damaged variants.
Java observations and scientific judgments remain separate.

Run `python3 scripts/test_release.py` to rehearse the
[consistency check](../scripts/release.py) with synthetic data. This also
runs during verify. The exercise checks the following responsibilities.

| Source | Required contents |
|---|---|
| Independent scope | Input digests, authors, required tests, operations and behavior witnesses, component classifications, domains, discrepancies and expected measurement inputs |
| Executed runs | Identical bindings, complete named results, calls per test, successful replay, release corpus, stochastic, benchmark and CI measurements and per-domain line, branch and mutation evidence |
| Independent comparison | Current pin, jar, resources, corpus, test, comparator and inventory digests, component classifications, behavior requirements, per-test calls, per-mutant witnesses, input digests per role and class-level coverage |
| Candidate packet | Scope and run digests, classification reasons, a tested target per behavior, rationales for grouping, independent and boundary evidence, negative controls, bounded dispositions |
| External review | Exact packet and scope digests, independent reviewer, review date, findings and decision. Its digest must be authenticated outside the packet. |

The [fixtures](../scripts/test_release.py) exercise both direct and grouped
operations. Some negative tests preserve a prior review and alter evidence.
Others recompute every digest after the change. The second group tests the
claims themselves, including contradictory or missing observations, invalid
call maps, mislabeled witnesses and open discrepancies. The dummy digest
produced by the fixture is used only in the rehearsal.

## Grouped behaviors and measurement inputs

For a grouped operation the selected test must be eligible for the same
behavior on both the operation and its representative. It must call the
representative. The representative must have direct evidence for that
behavior and may cite a different eligible test.

For example, the fixture credits `T.edge` for failure of `C.h`. Listing
`T.edge` as the normal witness for an alias of `C.h` used to pass because
the test calls `C.h` and another test covers its normal behavior. The
checker now rejects that combination. Controls also reject chains, cycles
and moving a required call to another test while preserving suite coverage.

Separate controls exchange whole reports for lines and branches, release
and replay, or scientific discrepancy evidence and a benchmark. Even when
all digests are recomputed, each recorded input must match the scope for
its role.

A second check supplies the actual report objects separately. Each
report states its role, execution binding digest, role-specific input
digest, success flag and nonempty evidence map. The checker recomputes
the report digest and matches it to the recorded output. Lines and
branches can share measurement inputs without becoming interchangeable.

An earlier rehearsal accepted a swap of just the replay and release
output digests when the enclosing records were rebound. With the new
check, all 36 pairs of synthetic roles were rejected both when swapping
only the output digests and when swapping their reports too. A modified,
missing, extra or failed report also fails the rehearsal.

The attribution check alone leaves the evidence map opaque. The
checks below examine its contents. Authenticating the supplied
reports remains a production requirement.

## Recomputing coverage and mutation outcomes

For each synthetic domain the reviewed scope lists line and branch
counts by class, the eligible tests for each mutation, and a minimum
count and rationale for each measure. No project target is set by the
fixture. The checker recomputes the denominator and the covered count.
A class with no branches must still appear with zero observed branches.
A surviving mutant must have an explicit empty witness list. Two tests
detecting the same mutation count as one kill. Missing tests, duplicate
witnesses and counts supplied as Boolean or floating point values fail.

Controls include inflated totals, compensating changes that move hits
to a class with zero branches, and a missing surviving mutant. The
report, run and review digests are all recomputed in these checks.
All 72 output substitutions were also rejected in a separate rerun.

This is a consistency check of the supplied measurements. Authentic
raw JaCoCo and mutation logs, bindings to reviewed class identities
and verification of how each mutant failed remain necessary. The
remaining fixture checks are described below.

## Reproduction, replay and CI

A discrepancy has distinct test names and case hashes for the reproduction
and control. The reviewed scope records the scientific basis, pinned outcome
and independent expectation for each. The observed characterization must
match the pin, and the corrected outcome must match the expectation.
For a bounded exception only the reproduction may differ from its scientific
expectation and it must do so. For resolution both must agree on the reviewed
pin. A fix on another branch does not resolve a difference on this pin.

Two discrepancies may cite the same control or observation. Within
one execution, reports with the same measurement input, scientific
basis, test and case must agree on both normalized outcomes. This also
applies when a reproduction in one report is a control in another.
Previously the fixture could report the same pinned result as 3 in a
bounded exception and 4 in a resolution. Each report matched its own
plan, yet the plans contradicted each other.

The synthetic checks repeat the observation under another issue name,
recompute all affected report and packet bindings and require consistent
reuse to pass. They then change the characterization, correction or
control, or mark the same input resolved with a conflicting outcome.
All five contradictions are rejected. Distinct tests or distinct cases
may still yield different outcomes. This check cannot tell whether two
different measurement inputs or scientific bases refer to the same
quantity.

CI must report every required test exactly once with no skips or failures.
At least two named captures must reproduce the reviewed deterministic
projection for each selected replay test. Raw hashes may agree or differ.
The checker cannot establish that two labels actually represent different
runs. Independent execution records and reviewed comparator rules remain
necessary.

A separate attack replaced just the inner evidence with each of the other
eight payloads while preserving the outer role and recalculating all digests.
The six checked roles rejected 48 substitutions. The remaining 24 passed
because benchmark, release corpus and stochastic payloads still accepted
generic evidence. This test goes beyond swapping sealed reports.

## Checking the remaining report contents

The [regression test](../scripts/test_release.py) now exercises all 72
ordered substitutions of the nine fixture payloads. All are rejected,
including the 24 that initially passed. Additional controls exercise
damage within each report.

- Release records retain order, raw and transformed input digests, status
  and result digest. Missing expected parse rejections, a different input
  or reuse of a development ID in the reserved set fail the check. Corpus
  deduplication by structure and independent provenance remain separate.
- Each benchmark must report the planned forks, operation count,
  minimum warmup time, positive elapsed time and checked output digest.
  Timing alone earns no credit. No speed threshold is inferred.
- The paired binary fixture checks the ordered seed schedule and both
  vectors. Under independence across seeds, differences lie in [-1,1].
  With n seeds and k endpoints, use a two-sided Hoeffding bound with
  family error 0.01. The conservative count radius is at least
  `ceil(sqrt(2 n log(200 k)))`. The absolute difference of success
  counts plus the reviewed radius must be strictly inside the margin.
  This interval condition is checked separately from design power.

## Design power at zero difference

The synthetic protocol now asks for a reviewed `powerBps` between 1
and 9,999, in basis points. A test of equivalence can be inconclusive
even when the two methods have identical expectations. Let M be the
margin in counts and R the reviewed radius. At zero mean difference,
failure requires an absolute sum of at least M − R. For independent
pairs with each difference in [−1, 1], Hoeffding bounds that probability
by 2 exp(−(M − R)² / (2n)). For k endpoints and requested power p,
require M − R ≥ ceil(√(2n log(2k/(1−p)))). This allocates an equal
share of the failure budget to each endpoint. With different requested
powers the family lower bound is at least the smallest requested power.
Dependence between endpoints is allowed. This calculation does not
verify independence across seeds or assess power at a nonzero effect.

The previous 128-pair rehearsal used R = 37 and M = 40. At zero observed
difference the interval fits but the slack of three is insufficient
for a 95% power guarantee by this bound. Keep that case as a negative
control. With 384 pairs, R = 64 and the same proportional margin
M = 120, the slack of 56 exceeds the required 54. A count difference
of 55 passes and 56 fails. At two endpoints the required radius rises
to 68 and the required slack to 59. Tests check both boundaries and
invalid power fields. These are synthetic examples. No project-wide
power threshold or scientific margin is implied.

## Field-level rehearsal

A second pass on the synthetic fixture traverses the scope, run,
packet, review and [current comparison](release-inputs.md) objects
plus each report's evidence. Rebuild all
binding digests after each change. Skip four regenerated fields that
would simply be overwritten. Of 1,873 individual positions, 1,224 are in
report payloads, 587 in the surrounding objects and 62 in the
independent comparison.

All 5,619 omissions, null substitutions and incorrect containers were
rejected. The earlier check accepted three omissions. Removing either
test from a two-test mutant kill preserved the kill count. Removing
the sole recorded call from T.control preserved its role as a negative
control. Neither change disturbed any required operation witness.

The rehearsal now requires a separate `current` argument. Its seven
input hashes must agree with the reviewed inputs even if an entire
older packet, its reports and its authenticated review still agree with
one another. Per-test targets and per-mutant witnesses must match the
independent lists as sets. Duplicates fail. A known indirect test may
have an empty list. A surviving mutant must have an explicit empty list.
In each case the independent comparison must confirm the empty list.
Also compare every expected input role and its digest with the original
execution. Match line and branch totals and hits per class, including
classes without branches. The [input study](release-inputs.md) describes
14 consistent changes that escaped the previous comparison.

This fixture supplies synthetic comparison data. In production these
values must come from independently checked current inputs, attributed
calls and the original mutation run. Copying these fields from a packet
would defeat the comparison. A fresh stochastic rerun may exercise
different paths and cannot replace the original execution record.

Run from the checkout root with Python 3.12 and assertions enabled.

```sh
PYTHONPATH=scripts python3 - <<'PYTEST'
from test_release import ReleaseEvidence
from collections import Counter

def paths(obj, prefix=()):
    if isinstance(obj, (dict,list)):
        for k in (obj.keys() if isinstance(obj,dict) else range(len(obj))):
            yield prefix+(k,)
            yield from paths(obj[k], prefix+(k,))

t = ReleaseEvidence()
t.build()
assert t.evaluate()
regenerated = {("packet","scope"), ("packet","observations"),
               ("review","scope"), ("review","packet")}
def payload(role):
    if role in t.reports:
        return t.reports[role]["evidence"]
    return getattr(t,role)

accepted = set()
total = Counter()
for role in [*t.reports, "scope", "runs", "packet", "review", "current"]:
    t.build()
    for path in paths(payload(role)):
        if (role,path[0]) in regenerated:
            continue
        for op in ("omit","null","container"):
            t.build()
            obj = payload(role)
            for k in path[:-1]:
                obj = obj[k]
            key = path[-1]
            if op == "omit":
                del obj[key]
            elif op == "null":
                obj[key] = None
            else:
                obj[key] = [] if type(obj[key]) != list else {}
            total[op] += 1
            if role in t.reports:
                ok = t.remeasure(role)
            else:
                t.bind()
                ok = t.evaluate()
            if ok:
                accepted.add((role,path,op))
assert total == {"omit":1857, "null":1857, "container":1857}
assert not accepted
t.build()
t.reports["graph/mutation"]["evidence"]["observed"]["edge"] = []
assert not t.remeasure("graph/mutation")
print(sum(total.values()), len(accepted))
PYTEST
```

## Before production use

1. Reconcile unresolved inventory entries, compiled-only declarations,
   resource lookups and deliberate scope exclusions. Derive the complete
   behavior and witness requirements from reviewed source and case labels.
2. Obtain immutable reports from actual runs, verify their contents and
   recompute input and output digests. A well-formed hash alone says nothing
   about the underlying scientific evidence or adequacy of a measurement.
3. Have maintainers and independent reviewers evaluate the scope, generated
   mappings, equivalence reasons, thresholds and bounded exceptions.
   Establish how reviewer identities and the trusted review digest are
   authenticated. Normalize identities at that boundary.
4. Independently test the complete production path against missing, stale
   and substituted evidence before connecting it to the port command.
   Never derive trust from a value supplied by a candidate.

## Split integrity

The earlier rehearsal checked development IDs. A renamed record could
therefore evade that check. The reviewed scope now also specifies the
grouping convention and provides the family and both byte digests for
each development and reserved ID. One side may contain several IDs from
one family. No family or input digest may occur on both sides. Check the
raw input against the transformed bytes in both directions, including
records expected to be rejected. This requires a common byte digest
convention across both sets.

The synthetic test repeats each of five overlap scenarios for both
an accepted and a rejected record. Every test recomputes the review
bindings. Missing grouping information, malformed development entries
and duplicate IDs are also rejected. No reserved data were used.
This check cannot authenticate a grouping claim or establish that two
different serializations of the same structure have the same family.
The [cross-source composition overlap](ccd.md) still needs disposition
before release evaluation.

## Replaying a downloaded Java run

Use a prepared checkout at the artifact's commit with the pinned Java
build and a matching review index. Download and extract the java-evidence
artifact separately. From the project root run

```sh
.cache/venv/bin/python scripts/run_evidence.py path/to/extracted-artifact
```

The bundle must contain `jacoco.exec` and `jacoco.xml` from the
same run. Archive the execution probes alongside the recorded XML.
Use the pinned JaCoCo 0.8.13 CLI and the verified JAR to regenerate
the report in a temporary directory. Only the newly rendered file
is parsed for the coverage summaries. The XML must match byte for
byte, including each source line and session record. Earlier bundles
can be replayed at their own commit using that revision's checks.

A one-unit increase in a source line's covered instruction count
left class, branch and method totals unchanged and passed the older
coverage reader. Two fresh renders of the intact report were
byte-identical. Negative controls now include a changed line with
renewed receipts, invalid execution data and missing or linked
probes. A bounded subprocess renders the probes. Replacing both raw
and derived artifacts together still requires an independent check
of the execution's origin.

This reads the three completion records and recomputes their output
digests. It compares the upstream commit, jar, inputs and build metadata
with the checkout. The JVM banner may differ by vendor, but the version
must match the recorded compiler, and the original banner stays bound
to the build digest. Test names, skips, corrected outcomes, mutant sources
and assertion sites are checked. Coverage is regenerated from the supplied
XML into temporary storage and compared with the supplied summaries.
The final record must match the rebuilt result. No local run receipt is
created or replaced. Extra files such as optional corpus reports and
dispatch logs are outside these receipts.

After evidence-java, run `.cache/venv/bin/python scripts/test_run_evidence.py`.
The twelve tests include missing and linked receipts, a changed gate claim,
an invalid JVM banner, and fresh receipts over five damaged outputs.
They also check that the local summary remains unchanged. CI runs these
tests before upload.

The replay prototype accepted both hosted archives for [089ff0c](https://github.com/ManuelSe/ocl-rs/actions/runs/52482060247)
and [c25d505](https://github.com/ManuelSe/ocl-rs/actions/runs/52485776886)
using archived source inputs at those revisions. It reproduced the
reports from those runs. This does not authenticate the submitter,
prove a clean environment or verify the origin of a supplied XML file.
Evidence of independent review and release completeness is still required.
