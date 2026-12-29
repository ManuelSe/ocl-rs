# Reaction search boundaries

[ReactionSearchBoundaryTest](../validation/java/src/test/java/ReactionSearchBoundaryTest.java)
extends the [reaction row](reaction-rows.md) and [worker](search-execution.md)
panels. Run `python3 scripts/project.py test-java` after registration.
The fixtures are synthetic. The interface is exercised through a typed
`ReactionSearchDataSource` reference and through the worker callbacks.

## Row and limit controls

Mapped ethanol oxidation turns the single bond between carbon 7
and oxygen 5 into a double bond. Reversal gives acetaldehyde reduction.
Check these orders and atom maps in the split fields. Reversing the
reaction exchanges the two structural fingerprints and changes the
reaction fingerprint. The test source declines no-stereo search and
returns the documented unavailable-key value for that column.

The six rows are oxidation, reduction, oxidation, oxidation, reduction,
oxidation. Row 3 is excluded by a separate filter. Strict identity,
similarity at both upper bounds, a mapped alcohol oxidation query and
a new carbonyl retron should all return 0, 2 and 5. The active limit
is 3, 4 or 0 (unlimited), while the other channel is set to 1.
All twelve runs visit each row once, complete successfully and return
exactly those three rows after sorting. This separates channel selection
from [search-005](search-execution.md), where there are surplus hits.
The time limit is explicitly disabled.

## rxsearch-004 · Reactant and product membership

Use four constitutional isomers of C₃H₆O. Allyl alcohol and propanal
exchange sides, while propylene oxide remains a reactant and acetone
remains a product. Each direction is supplied twice with the input
participants reordered. For each individual strict query, two of four
rows contain the requested participants on both sides. Supplying both
queries should return all four rows once.

The specification describes strict matching as comparison of ID codes
with full stereo. The data source interface requires a key for the
exact reaction but prescribes no formula. The test source reproduces
the existing key convention to isolate the final selection. The
canonical code has three space-separated terms. The middle term
contains the reaction boundary and stays fixed. Exchanging the outer
terms leaves their sum unchanged. Both individual queries therefore
accept all four rows even with the reaction codes available.

The proposed check compares the participant multisets separately on
each side after a multi-component key hit. Stored keys and single-pair
lookups are unchanged. A control supplies the original order and a
metadata separator alongside canonical keys. When the source returns
null for the code, the existing candidates remain indistinguishable.
The test verifies this fallback, explicit rejection by an unsupported
source and successful reuse. No internal implementation of this row
interface was identified. An external implementation may incur an
additional code fetch for each multi-component key hit. A candidate
missed by the key stage cannot be recovered here.

## search-008 · Interrupted waits

The controller is required by the source comment to finish waiting
before the result is used. A filter holds the only matching row while
`ThreadMXBean` identifies the caller waiting on that exact worker's
monitor. The worker interrupts the caller once. The filter is released
when either the call has returned or the caller has begun a second
wait on that worker. A ten-second watchdog fails the test if the
expected monitor event cannot be observed. No elapsed-time cutoff
determines the expected search result.

Both the strict reaction query and the external-only structure query
report success and return an empty result while the row is still being
checked. The interrupt flag is lost. The proposed change retries the
interrupted join and restores the flag after all workers are finished.
Both queries then return row 0 with the flag set. With no interruption,
row 0 is returned and the flag remains clear. A separate caller thread
keeps interruption local to the probe. Worker termination is awaited
before the test exits.

The same wait policy covers all six worker and query descriptor join
sites in the two classes. The controlled interruption targets row
workers. It does not force an interruption inside every descriptor
handler. The test uses HotSpot JDK 21 platform threads. A permanently
blocked callback still prevents completion. Progress-controller
cancellation remains a separate path.

## Verification

* All six pin tests passed on 8b796f0e and 4a80692d. With corrected
  expectations, precisely `strictSides` and `interruptedWait` failed on
  those builds and the prior combined tree f0508a6e.
* At 1, 2, 8 and 16 active processors, both isolated proposals passed
  their respective regression and control on 4a80692d. Both changes
  applied together to all three source trees gave six passing methods
  at every processor count. Tests used freshly compiled changed classes
  ahead of the corresponding JAR. The 19 earlier corrected reaction row
  and worker methods passed on the updated combined classes.
* Each example was compiled for Java 8 and run on all three unmodified
  builds, its individual correction and the joint combined result.
  The interruption example uses one processor to select its worker.
  Full inventory and gate verification remain central integration work.

### December 29 monitor check

The original probe intermittently counted the initial wait as a retry.
The failure recurred at iteration 993, then at 707 with instrumentation.
The caller was already WAITING when its reported wait count changed
from zero to one. The result was still empty and the flag was cleared.
The probe now takes the initial count while holding the worker monitor
after the caller releases it. A later cleanup join is excluded. All
result, flag and retry assertions remain in place. With four processors,
5,000 repetitions each on the reference and the combined correction
passed for both reaction and structure search.
