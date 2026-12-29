# Checking docking proposals and acceptance separately

## Requested rotations

The [consecutive move screen](pose-paths.md) checks positions against
the reported state. The [follow-up](../scripts/pose_composition.py)
instead predicts the increment requested by the random stream from
the first 2,048 seed blocks. This subset was chosen after inspecting
the issue. No new inference about prevalence is drawn.

Replay Java Random with the specified 48-bit recurrence in Python.
The shift and spin use rejection sampling in the unit ball. Scale
shifts by 2 Å and spins by 2 Å divided by the gyration radius of the
previous five carbons. Compute that radius independently using squared
pair distances. Apply the previous rotation and then the new rotation
to three Cartesian unit vectors using Rodrigues' formula. Compare
the results against the new state acting on the same basis within
10⁻⁹ in Euclidean distance. This avoids copying quaternion code and
remains well defined across angular wrapping. Use the previous observed
state to avoid counting an earlier error again. Require translation and
torsion errors below 10⁻¹² Å and radians respectively.

| Build | First rotations passed | Later rotations passed | Largest basis error |
| --- | ---: | ---: | ---: |
| 8b796f0e | 1,943 | 0 of 3,457 | 1.55341 |
| Pin with multiplication hunk from #220 | 1,943 | 3,457 of 3,457 | 2.47 × 10⁻¹⁵ |
| Combined tree d84ca23b | 1,943 | 3,457 of 3,457 | 1.87 × 10⁻¹⁵ |

On the pin 1,635 trajectories diverged. For seed 13081780197239 the
rotation at step three agrees. The basis error at step five is 0.01534.
All 16,384 frames per build passed the shift, branch, torsion, position
and PLP checks. The [report](../reports/pose-composition.json) identifies
all three builds. The affected code is the already recorded
[alignment-002](alignment-audit.md).

Run `python3 scripts/pose_composition.py` after setup. The pin writes
the report under reports/local and exits with a rotation composition
failure. For the isolated comparison, copy the pinned Quaternion.java
into a temporary directory. Apply the single multiplication hunk from
[the #220 merge](https://github.com/Actelion/openchemlib/commit/e0ee51011ffecb553024d79ac09cb80d639c3e1a)
with binary line endings preserved. Pass the copied file to
`--override`. The expected source digest starts with c5c2fa47d508.
Use `--jar` for the combined build.

## Search control flow

The [Java fixture](../validation/ensembles/PoseAcceptance.java) runs
the private mcSearch loop of a real engine, using a LigandPose subclass
with prescribed proposals. The x coordinate labels the step and the y
coordinate controls the energy. A proposal is independent of the
current step, so its entry state can be checked even after rejection.
No docking quality claim follows from these synthetic energies.

The [independent comparator](../scripts/pose_acceptance.py) starts at
energy 100. Use all five-step words over each alphabet and a separate
zero-step control. Seeds come from the first six SHA-256 bytes of
`ocl-wells-v1/m/i` for mode m in 0, 1 and zero-based case number i.

- Stationary wells use energies 98.5, 99.999, 100, 100.5 and 104.
  Check the number of objective evaluations, including the optimizer's
  two evaluations at a stationary point, and every explicit restoration.
- Quadratic wells use E + y²/2 for E in 96, 97.999, 98, 98.5 and 104.
  Start with y = 2. The initial well is always minimized. A proposal
  is minimized only below 100, so E = 98 stays at y = 2 but E = 97.999
  reaches y = 0 within 10⁻⁹. Append a high barrier to nonempty traces
  to observe the state retained after the fifth proposal. These extra
  3,125 steps are included in rejection and skip counts.

Accept a downhill move unconditionally. Otherwise compare the energy
increase to −1.2 log U and consume a draw even for equal energies.
Keep the earliest strictly lowest state. Require the best pose to be
restored before constraints are removed and the separate score to be
returned. Compare the next unused draw exactly.

| Mode | Downhill | Ties | Uphill accepted | Rejected | Earlier best restored |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stationary | 4,369 | 3,129 | 2,562 | 5,565 | 2,126 |
| Quadratic | 3,912 | 3,160 | 1,278 | 10,400 | 1,679 |

Each mode had 3,126 traces. The [pinned observations](../reports/pose-acceptance.json)
reproduced with assertions enabled and disabled and matched the combined
tree. Run the following from the project root.

```sh
python3 scripts/test_pose_search.py
python3 scripts/pose_acceptance.py
cmp reports/pose-acceptance.json reports/local/pose-acceptance.json
python3 scripts/well_mutants.py
```

Four control tests passed. The [mutation check](../scripts/well_mutants.py)
compiled a clean control and ten separate altered copies in temporary
directories. The clean control passed. All ten changes were detected
by the quadratic traces, including use of the wrong temperature, lost
rollback and return of energy instead of score. These mutants are
separate from the integrated mutation count.
