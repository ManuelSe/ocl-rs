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

Run `python3 scripts/test_release.py`. The 45 tests include omission,
null and wrong-container checks at 1,857 positions, including 46 in
the independent comparison, for 5,571 damaged fixtures. The comparison
uses synthetic data throughout. Authenticating the external review,
establishing the completeness of the inventory and retrieving original
reports remain production requirements. Copying the independent fields
from a submitted packet would defeat these checks.
