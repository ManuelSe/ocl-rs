# Immediate backtracking in RingCollection

The Java reference pin, 2026.12.2 and review parent 4a80692d all reproduce
ring-005. This is a traversal cost defect, rated S1-A for review. It is separate
from shortcut recognition and the collection threshold in [the CCD study](ring-shortcuts.md).

## Why the branch cannot help

In addSmallRingsToSet the first two vertices are on the stack. Only the
second one is marked. At depth one a direct return along the starting bond
cannot form a cycle. It instead pushes and marks the first vertex. Any later
return to that vertex is then rejected by the used check before closure is
tested. Backtracking restores every mark. Skipping that first reverse step
therefore preserves the order of every possible closure and early exit.
The proposed change leaves the size and count limits in place.

## Work and output controls

RingWalkCostTest counts public neighbour reads after neighbour preparation
on a trivalent 16-sided carbon prism with maximum size 100. This matches
the extended search used by RingHelper. There were 13,823,795 reads on all
three originals and 70,655 on the proposed change alone and in combination.
All returned 1,025 rings. This count is an observation. The independent cube
control counts six faces, sixteen six-cycles and six Hamiltonian cycles,
truncated at each length from four to eight.

Compile validation/differential/RingWalkPaths.java against each jar and run
RingWalkPaths on its class path. For all 1,024 labelled five-vertex simple
graphs, both bond directions and five cutoffs, the 10,240 lines of ordered
atom and bond lists were identical across all five builds. Output SHA-256
was 468d85ed6ceb539236282e8a01315d12cbd98e3d90c9fb6c25f2632c78eb864d.

## CCD development projection

Repeat scripts/ccd_shortcuts.py with the pin and with only the reverse-step
guard compiled into a copy of its jar. Pass the same reference.jsonl followed
by the two observed.jsonl files to scripts/ring_walk.py. With the existing
ten-second deadline the guarded run finished 41,856 of 41,857 inputs. All
41,840 paired successes matched byte for byte. Sixteen timeouts were recovered.
JGH still timed out, including at 90 seconds on retry. Deadlines depend on
load. Neither a speed guarantee nor a change to accepted chemistry follows.

The Python control computes graph distances by breadth-first search and
enumerates cycles on which every pair retains its graph distance. Each
path span either fixes a lower bound on circumference or, when a shortcut
is shorter than the span, fixes the only possible circumference. Minimum
start vertex and one orientation avoid duplicates. Results are checked
against all chordless cycles on five vertices, a cutoff and a six-cycle with
an external shortcut. These controls are independent of the Java ring set.

On C8L the graph has 34 such cycles and the longest has 34 vertices. The
two Java orders retained five and eight shortcut-free cycles respectively,
both with maximum five. JGH has 98 with maximum eight by independent count.
The capped Java set need not contain every cycle. These observations limit
what can be inferred from reported maxima. No new completeness contract or
second defect is assumed. This remains an unreviewed local proposal.
