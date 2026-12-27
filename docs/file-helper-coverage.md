# File lookup and interface coverage

On 41eb805, the hosted interface report showed 249 lines and 79 branches.
One local scope report showed the same 249 lines and 81 branches. Its raw XML
was overwritten, so the historical run cannot be attributed directly.

`RigidFragmentCache.createCache` checks input paths through
`FileHelper.fileExists(File, long)`. That method starts a worker, sleeps for
one millisecond per poll and tests completion before the deadline. If the
worker has already finished at the first poll, the deadline comparison is
skipped. A later successful completion can therefore add two branches on
the same source line without changing the result.

## Controlled reproduction

On the pinned 8b796f0e jar, run JaCoCo 0.8.13 with the project's headless and
fixed DPI settings. The focused classes were RigidFragmentStateTest,
DrawingObjectTest, DrawPanelTest, DepictorViewTest and DepictionTest.
All 40 tests passed. The GUI line and branch counters matched the hosted
XML on every executed line. Combining those probes with a separate successful
lookup whose File.exists() was delayed by 30 ms changed only FileHelper.java
line 209, from one to three covered branches. This reproduces the local
totals. The artificial delay is used only for the diagnostic comparison.

| Run on 41eb805 | Lines | Branches | Methods |
| --- | ---: | ---: | ---: |
| Hosted GUI counters | 249 | 79 | 60 |
| Focused five classes | 249 | 79 | 60 |
| Same probes with delayed success | 249 | 81 | 60 |
| Focused classes plus FileHelperTest | 250 | 82 | 61 |

## Persistent controls

`FileHelperTest.completedLookup` checks the same local path before and after
creation and covers the default timeout overload. `pendingLookupTimesOut`
uses a latch to withhold a positive response until the caller has returned
false. The worker is released in a finally block. Its eventual positive
result is checked separately. No network access or elapsed-time assertion
is required. Five independent instrumented JVMs covered all four branches
at line 209. In the focused run all 42 tests passed, as they did with Maven.

The 250 ms timeout leaves room for multiple polls. A process suspended for
the entire interval before its first poll can still miss the loop-back branch.
No production timers, coverage thresholds or accepted output data changed.
