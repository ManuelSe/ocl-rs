# Checking the original measurements in a release review

The [release rehearsal](release-checks.md) checks a synthetic packet.
The [live gate](../validation/gate.json) remains closed. No review
identity, trust anchor or exception has been approved by this exercise.

## What the earlier check missed

At 6f9be39 the checker compared seven execution hashes, per-test calls
and per-mutant witnesses with a separate record. Each role also had an
input digest shared by the scope, the run and its report. If all three
used the same stale input, the checker had no independent record to
compare it with.

The [tests](../scripts/test_release.py) rebuild the fixture's packet,
review and dummy trust digest after a change. This models a consistent
archive whose claims do not match the original execution. Fourteen
such variants passed the earlier check and fail the revised one.

| Change | Variants |
| --- | ---: |
| Replace the input of one report across the scope, run and report | 9 |
| Remove a discrepancy, its disposition, measurement and report everywhere in the archive | 1 |
| Move one covered line between two classes without changing the total | 1 |
| Increase the covered count within a class and adjust the total | 1 |
| Move one line of the denominator between classes without changing the hits | 1 |
| Omit a class with zero branches from both plan and observations | 1 |

## Independent comparison

The [checker](../scripts/release.py) now requires two further fields
in the separate `current` argument.

- `inputs` maps every expected report role to its input digest, including
  each discrepancy's scientific evidence. Roles can share an input.
  A complete independent inventory of required roles is essential for
  detecting an omitted discrepancy.
- `coverage` maps each domain's line and branch roles to per-class
  `total` and `covered` integer counters. Extract these from the
  original execution. Keep classes with no branches. Timing-sensitive
  paths can give different hits on a later run.

For example, observed line counts of three and one against class sizes
three and two give four of five covered. Counts of two and two also
give four of five. Only the first pair agrees with the fixture's
independent record. Separate controls allow a genuinely changed input
or count when the independent comparison and a new review agree. An
old review digest fails against each of the nine revised inputs.

Run `python3 scripts/test_release.py`. The 51 tests include omission,
null and wrong-container checks at 1,874 positions, including 63 in
the independent comparison, for 5,622 damaged fixtures. The comparison
uses synthetic data throughout. Authenticating the external review,
establishing the completeness of the inventory and retrieving original
reports remain production requirements. Copying the independent fields
from a submitted packet would defeat these checks.

## Original report outputs

The independent comparison now requires an output digest for each
role in an additional outputs map. Retain the digest of the original
role report at execution time independently of the submitted archive.
Match its exact role, input, binding, status and evidence. Digest
matching alone does not authenticate any of these records.

The previous rehearsal at 9756829 accepted each of these substitutions
when the enclosing report, archive and dummy review were rebuilt.

* Replace a passing CI run identifier with a different identifier.
* Change a benchmark fork time by one nanosecond.
* Substitute the first raw replay hash while keeping all projections.
* Exchange two different binary outcomes on the same side of a
  stochastic comparison. The mean remains unchanged.

The new rehearsal rejects all four, accepts a new independent output
and corresponding new review in each case, and then rejects the
previous review. Omitted and extra output roles are also rejected.
For the semantic controls the fixture updates the independent output
digest to agree with the altered report. This keeps malformed content
tests sensitive to the role checks themselves.

## Classification and behavior inventory

An execution call map cannot establish which aliases should have
been classified. A grouped overload can have a valid representative
without any direct test calls. Likewise, a successful method call
does not establish which failure cases should have been required.

The rehearsal takes two more fields in the independently supplied
comparison. Supply them from the original inventory review. Preserve
the earlier revision even if a new archive arrives.

* `components` maps each component ID to its reviewed classification
  of `compute` or `noncomputational`.
* `behaviors` maps each required signature to its complete nonempty
  list of behavior names. Ordering has no significance. Duplicates,
  unknown signatures and missing requirements fail the check.

The former checker accepted a synthetic archive after a component
was reclassified, a component was removed, a grouped signature was
dropped or a failure case was omitted. In each trial the scope,
packet and dummy review agreed. The checker now rejects all four
against the unchanged comparison. Updating the independent record
and supplying a corresponding new review passes. Reusing the earlier
review still fails. This tests consistency. Determining that the
original review covers the entire inventory remains independent work.

## Preserve the original acceptance rules

The evidence provider records `protocol_digest(plan)` before collection.
Supply that value as `current["protocol"]` separately from the reviewed
archive. It fingerprints the complete `measurements`, `benchmark` and
`stochastic` sections, including the seed schedule, units and thresholds.
A genuine change of plan needs a new record and a new review. Do not
derive the comparison from the incoming archive. The rehearsal checks
agreement and cannot establish the recording date or provenance.

In the earlier checker the dummy review could be rebuilt after lowering
the minimum for lines, branches or mutants, shortening the benchmark
warmup, increasing the sampling margin or reducing requested power.
Two other fixtures reproduced changes that rescued failed results
without changing any observation.

* A warmup of 1,199,999,999 ns missed the original minimum by one
  nanosecond. Lowering the minimum by that amount gave a pass.
* The absolute difference of 56 plus the radius of 64 landed exactly
  on the strict count margin of 120. A margin of 121 gave a pass.

All eight changes are now rejected against the retained protocol.
The content tests separately simulate agreement on the protocol to
exercise the statistical and measurement checks directly.
