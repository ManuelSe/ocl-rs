# Pipeline delivery and interruption

[PipeDeliveryTest](../validation/java/src/test/java/PipeDeliveryTest.java)
uses controlled interleavings. The first empty poll completes the producer
side. A second poll is trapped so a regression cannot hang JUnit. On the
pin, get checks completion only before its loop. A competing consumer
taking the final 23 also leaves a list containing null even though no
null was submitted.

A supplemental thread experiment used the unmodified Pipeline. A daemon
thread called get on an empty queue. After the reader reached TIMED_WAITING,
the queue was closed. All 20 pinned trials were still blocked after 150 ms.
Reopening the queue and adding one item released every reader. All 20
corrected trials returned null before the timeout. These timings support
the bounded test and do not define a performance contract.

BlockingPipe with items 7 and 11 is interrupted before the first poll.
A batch of size two returns null and 7, clears the interrupt flag and
leaves 11 behind. Draining all returns null followed by both items.
The change preserves the interrupt flag and returns only successful
deliveries. Consumers resuming after interruption must handle that flag.
No specific production caller of the affected paths has been established.

Controls check FIFO order, both capacities, empty polls, producer closure,
and the distinction between clearing a queue and resetting its counters.
The final check exercises both [comparison](similarity-coverage.md)
directions for all 36 ordered pairs of six signed IDs, including both
limits of long. All six tests passed before and after applying the
respective expectations. Three changed behaviors were rejected by the
unmodified implementation when the corrected expectations were used.
