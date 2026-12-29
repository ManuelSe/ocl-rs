# Three-rotor development study

## Prespecified protocol

Compare 1-chloropentane entered as CCCCCCl and ClCCCCC. Map each
six-atom path from the methyl end. Use STRATEGY_PURE_RANDOM and
STRATEGY_ADAPTIVE_RANDOM, each with 400 torsion sets, no cache and
no minimization of rigid fragments. Run fresh generators within
12,288 paired blocks. Seeds are the first six SHA-256 bytes of ASCII
`ocl-three-rotors-v1/i`, unsigned big-endian, i from 0 through 12287.
Require distinct nonzero seeds separate from the earlier two-rotor
studies. Repeat collection with a different worker count.

Read slots 1 through 28. Keep every slot after the first null as
exhausted. Require a first pose, three rotors, 27 possible combinations
and exhaustion by slot 28. Validate all heavy atom numbers and bond
orders. Bin successive signed dihedrals by the
[two-rotor convention](two-rotors.md). Count boundary ties. Combine
the three digits in base three with the methyl end most significant.
Exhaustion is state 27. Do not condition on a pose being returned.

Within each strategy compare the two orders on each state's probability
in each slot. All 1,568 contrasts belong to one family. Use paired
indicator differences in [−1,1] and simultaneous 99% Hoeffding intervals.
Apply the [earlier power calculation](powered.md) with width 2, n=12288
and 1568 comparisons. Require joint power above 99% at zero effect
and every interval strictly within ±0.10. This development screen can
flag a shift on the order of one in ten draws. It cannot establish
equivalence of rare events, individual trajectories, physical populations
or other molecules. Report discordant trajectories separately.
