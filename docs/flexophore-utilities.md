# Flexophore utilities

WindowHistogramTest isolates histogram addressing and scratch reuse. A rigid
peak of 100 at bin 25 for pair (0,2) also writes 50 into pair (1,2) on the
reference. The right edge can throw. The window-001 check enumerates 80 peak
positions across six pairs and four kernel widths (1, 3, 5 and 7) for 1,920
corrected combinations. Unrelated pairs must remain zero. Separate controls
exercise the 98, 99 and 100 cutoffs, centering and mixed rigid and flexible
inputs. No production use of the rigid-only path was established.

FlexophoreQueueTest checks both copies of the integer queue. The documented
peek advances the cursor on the pin. Two reads consume 7 and 11 before the
first pop returns 17. The joint intqueue-001 correction keeps all three reads
at 7. Growth, lookup, draining and reset provide controls. No internal peek
caller was found.

ClusterMembershipTest checks equal membership under permutation, including
the center. The pin inherits Object hashing and throws on null and unrelated
types. The clusterkey-001 candidate checks all six orders in a hash set.
The test of the reference uses method ownership to avoid relying on distinct
identity hashes. The internal list use does not establish a production hash
lookup failure. Scores retain the observed squared-distance sum of 25.
Separate overlap checks distinguish integral, bin and percentage definitions.
