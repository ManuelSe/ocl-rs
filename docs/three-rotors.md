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

## December 29 development result

The two captures were byte-identical across four and six workers.
Each had 1,376,256 records including 1,027,408 poses, 348,848 exhausted
slots and zero boundary ties. The [report](../reports/three-rotors.json)
contains all cell counts and the build and capture digests.

| Strategy | Largest absolute difference | Slot | State | Forward / reverse counts |
| --- | ---: | ---: | --- | ---: |
| Pure random | 0.007894 | 10 | 5 | 637 / 540 |
| Adaptive random | 0.011475 | 21 | exhausted | 1,310 / 1,169 |

The simultaneous radius was 0.045386. All 1,568 intervals lay strictly
inside the prespecified margin. The lower bound on joint power at zero
was 0.9999655. In both strategies all 12,288 pairs differed somewhere
in their ordered state sequences. Seed-for-seed order invariance would
therefore fail even though these individual slot frequencies pass the
development screen.

## Reproduction

After building the pin, run the following from the repository root.

```sh
python3 scripts/three_rotors.py
python3 scripts/audit_three_rotors.py
python3 scripts/test_three_rotors.py
python3 scripts/test_audit_three_rotors.py
```

The [second calculation](../validation/ensembles/ThreeRotorAudit.java)
reads the raw coordinates, derives signed angles by atan2 on oriented
plane normals and recounts states and discordant trajectories. It stops
for angles within 1e−10 degrees of a sector boundary to flag ambiguity
for inspection. No such angles occurred. The [audit](../scripts/audit_three_rotors.py)
checks both file hashes, every pair of counts, the effect direction,
interval decisions, power and totals against the local report. The
recount agreed on every cell. Synthetic checks reject altered totals,
frequencies, interval widths, missing cells and a wrong overall result.
The two raw files are local development data, 441,691,545 bytes each.
This is a second implementation of the calculation by the same project,
with no independent scientific sign-off.
