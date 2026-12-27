# Structure and reaction searches

The two engines share row filtering and status conventions. The four
public classes are exercised by `SearchSpecTest` and `SearchExecutionTest`.
The query arrays and row outcomes are constructed separately. Synthetic
sources supply only the row count and support flag for external filters.
A callback is used to sample active state without a sleep. Returned rows
and progress samples are sorted before comparison because workers can
finish out of order. No deterministic winner is required at a match cap.

## Specifications

* search-002 covers three distinct NaN representations at all three
  thresholds. Ordered comparisons cannot reject NaN using only upper
  and lower bounds. The similarity comparison in each worker also fails
  for NaN. Controls cover infinities, signed zeros and both adjacent
  values at the inclusive endpoints 0.5 and 1. The periphery starts at 0.
* search-003 checks the explicit external-only modes against actual row
  selection. A missing query is rejected by validation even though
  `start()` skips chemical matching in these modes. All other defined
  modes are challenged without a query. Supplied entries retain the
  original validation rules.
* search-004 uses distinguishable eight-word arrays and a missing slot.
  The retron getter reads the full reaction descriptor field. A supplied
  ethane FragFp was also lost in a separate probe. The worker computes
  a replacement when null is returned. This demonstrates lost reuse,
  without establishing any change to the hits for a valid fingerprint.
  The controls check each descriptor role and removal.

## Workers

* search-005 tests the documented maximum. With two hits and a limit of
  one the pin reports both as successful. An additional exact-match check
  used four workers synchronized with a barrier inside `getIDCode` or
  `getExactHash`. All four crossed the count check before any reservation.
  The proposal uses an atomic increment before enqueue. A surplus match
  triggers the limit status. Exactly filling the last slot is successful
  when no other hit exists. Zero still disables the limit.
* search-006 compares 0, 1, 1023, 1024, 2048 and 2100 rows. The worker
  visits indices in descending order. A sample at row r corresponds to
  the work item numbered N − r. The pin uses the query count in place
  of N. For 2048 rows and no query the range is omitted and the samples
  are −2047 and −1023. Listeners using relative increments would advance
  by 3070. The proposal keeps the sampling interval and worker scheduling.
* search-007 records the status inside `rowQualifies`. Indexing the text
  array with the running code −1 throws on the pin. The proposed lookup
  reads the volatile status once, preserving pending and terminal text.

The alternative assertions in the challenge patch are separate from the
observations. These probes do not establish cancellation ordering or
simultaneous reuse of the same search object.
