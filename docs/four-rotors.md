# Four rotors in 1-chlorohexane

The [sampling plan](four-rotor-protocol.md) extends the
[three-rotor study](three-rotors.md) by one carbon. The extra rotor
raises the joint state count from 27 to 81. Each frame also records
whether the end-to-end distance is below 4, 5, 6 and 7 Å. This gives
a measure of chain folding without aligning two structures. The same
16,384 seeds were used across three traversals within each strategy.

## Primary comparison

Both captures contained 8,060,928 slots. All 4,929,221 returned
conformers and 3,131,707 exhaustion markers agreed across four and
six workers. The Python projections and Java plane normals agreed
on every state and distance mask. No torsion bin ties occurred.

| Strategy | Methyl first | Chlorine first | Carbon three first | Largest absolute gap |
| --- | ---: | ---: | ---: | ---: |
| Pure random | 823,182 | 823,180 | 823,184 | 182 / 16,384 |
| Adaptive random | 819,240 | 820,317 | 820,118 | 464 / 16,384 |

The three middle columns count returned conformers. The final column
uses seed blocks as its denominator. The largest gap was observed at
return 49 with adaptive sampling. A pose shorter than 6 Å was returned
in 5,541 methyl-first blocks and 5,077 chlorine-first blocks.
The difference is 0.02832. Adding the simultaneous radius of 0.04413
gives an upper bound of 0.07245, below the prespecified margin of 0.09.
All 42,312 intervals met the criterion. The [full counts](../reports/four-rotors.json)
include every slot, exhausted streams and overlapping distance events.
The result depends on independence across seed blocks. It gives no
estimate of equilibrium populations or accuracy on other compounds.

## Exploratory paired paths

After the primary run, [same-seed comparisons](../scripts/four_paths.py)
were added to describe return order. A path matches when every slot
has the same sector and distance mask, including exhaustion. Coordinates
can still differ. The [prefix counts](../reports/four-paths.json) use
all 16,384 blocks for each row.

| Strategy | Starts | Same first sector | Same length | Entire path matched | Largest length gap |
| --- | --- | ---: | ---: | ---: | ---: |
| Pure | Methyl / chlorine | 6,692 | 16,332 | 0 | 2 |
| Pure | Methyl / carbon three | 6,693 | 16,345 | 0 | 2 |
| Pure | Chlorine / carbon three | 16,375 | 16,353 | 13,759 | 2 |
| Adaptive | Methyl / chlorine | 16,384 | 5,156 | 0 | 9 |
| Adaptive | Methyl / carbon three | 16,384 | 5,230 | 0 | 10 |
| Adaptive | Chlorine / carbon three | 16,384 | 9,256 | 5,060 | 10 |

For example, the first adaptive sector was identical under every
traversal, yet no complete methyl-first path matched either other
traversal at the same seed. A shared random seed couples the draws
only while the operations consuming them remain aligned. Reordering
the molecule is allowed to change those operations. Exact equality
is required here for a repeat of a given ordering and seed. No
statistical equivalence threshold was set for whole paths.

## Reproduction

Use the pinned JDK and JAR after build-java. The ordinary checks
use synthetic chains in all 81 states. The NumPy tests use the
comparison environment with NumPy 2.5.5. The two captures take
several hours and about 10 GB including resumable shards. Keep
the raw data and the binary recount local.

```sh
python3 scripts/test_four_rotor_audit.py
py=.cache/comparison/bin/python
"$py" scripts/test_four_rotors.py
"$py" scripts/test_four_paths.py
python3 scripts/four_rotor_capture.py
r=reports/local
cmp "$r/four-rotors-1.txt" "$r/four-rotors-2.txt"
out=$(mktemp -d)
javac -proc:none -d "$out" validation/ensembles/FourRotorAudit.java
java -da -Xmx512m -cp "$out" FourRotorAudit <"$r/four-rotors-1.txt" >"$r/four-rotors-first.bin"
java -ea -Xmx512m -cp "$out" FourRotorAudit <"$r/four-rotors-2.txt" >"$r/four-rotors-audit.bin"
cmp "$r/four-rotors-first.bin" "$r/four-rotors-audit.bin"
"$py" scripts/four_rotors.py
"$py" scripts/four_paths.py
cmp "$r/four-rotors.json" reports/four-rotors.json
cmp "$r/four-paths.json" reports/four-paths.json
```

The collector resumes from verified shards bound to its inputs.
To generate fresh shards use a clean local output directory. The
[Java audit](../validation/ensembles/FourRotorAudit.java) independently
reconstructs the seed schedule and graph order. The
[Python check](../scripts/four_rotors.py) also requires a matching
second capture digest. The checks reject corrupt labels, implausible
geometry, resumed streams after exhaustion, missing frames and
changed repeats. Synthetic points exactly at each distance cutoff
are excluded from that event. The analysis returns 2 for any missed
margin. The primary report was recounted twice before and twice after
adding the independent repeat digest. Only the checker digest changed.
