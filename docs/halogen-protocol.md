# Four-slot mirror comparisons on two halobutanes

Development protocol fixed before collection. The [chlorobutane study](handed-results.md)
showed a difference in empirical support. Fluorine and bromine were its
lookup controls. Here the outcomes are entire four-slot sequences as
well as individual returns. No resource files are replaced. The previous
screen retains its original failure.

Use C[C@H](X)CC and CC[C@@H](X)C with X = F or Br and the two mirrors
obtained by exchanging @ and @@. Check the two traversals in the heavy
atom order methyl, centre, halogen, methylene, terminal methyl, using
indices 01234 or 42310. Require elements, the four single bonds, every
non-edge, finite coordinates and normalized signed volume above 1e−8
after accounting for hand as in the [earlier protocol](handed-conformers.md).

For each input, start fresh pure random and adaptive random generators
with 400 torsion sets, no fragment cache or minimization. Read up to
four successive conformers. Count the first null and all remaining slots
as exhaustion. Require a first return. Do not condition on survival.
For each return classify the X–centre–methylene–terminal torsion into
the [three sectors](two-rotors.md). Reject exact boundary ties. Exchange
the two signed gauche labels on the mirrored forms. Preserve anti and
exhaustion. Check each sector independently by plane normals.

Use 12,288 independent pseudorandom seed blocks. The seed is the first
six bytes of SHA-256 of ASCII ocl-halogen-paths-v1/i, unsigned big-endian
for i from 0 through 12287. Require unique nonzero seeds and no overlaps
with the earlier handed or one-, two- and three-rotor schedules. Use the
same seed for every condition in a block. Repeat the whole capture with
a different worker count and require byte equality. Only one capture
contributes observations to the analysis.

Within each halogen and strategy compare both traversal pairs at fixed
configuration and both mirror pairs at fixed traversal. No equality
between strategies or between halogens is assumed. Each pair contributes
16 slot and state comparisons and all 256 four-state sequence probabilities,
including zeros. The fixed family contains 4,352 paired differences.
Each per-block difference is in [−1,1]. Require the largest absolute
difference plus sqrt(2 ln(2 × 4352 / 0.01) / 12288) below 0.10, a coarse
ten-percentage-point margin. Check joint power above 0.99 at zero effect
using the same two-sided Hoeffding and union bounds. Preserve every
failed comparison. This screen does not test equilibrium populations
or validate the underlying empirical torsion data.
