# Benzamidine redocking in 3PTB

All 192 first-ranked poses were within 2 Å of the nine native heavy
atoms, including under the stricter assignment that keeps the two
nitrogens distinct. In 102 searches a lower-ranked pose was closer.
The worst first pose was 1.5446 Å away under the resonance-aware
assignment. This is a development check on **one complex**. The
native ligand defines the site and the starts are related. These
counts cannot establish prospective performance.

## What was compared

The [protocol](redocking-protocol.md) preceded collection. Both
[archive files](crystal-pose.md) contain the same coordinates. The
PDB reader changes the signs of y and z. The mmCIF reader does not.
Each search received a newly constructed BEN site reference and a
separately parsed SMILES query, neutral or protonated. Its parser seed
was 19. The engine uses LigandPose.SEED. No MCS restraint was applied.
Even at zero Monte Carlo steps, the initial local optimization runs.

Six builds were crossed with two extraction modes, both file formats,
two charges, ChemPLP and IdoScore, and zero or twelve perturbations.
The [probe](../validation/ensembles/Redock.java) requests four starts
and four results. Each condition ran twice with assertions and twice
without them in fresh Java 21 processes. All four traces matched in
every condition. All 768 searches returned four poses. Only one run
of each condition enters the [summary](../reports/redock.json).

Three implementation details matter for interpreting the protocol.

* The first 192 development runs used default extraction. That retains
  nearby waters. Those traces matched the corresponding default cases
  in the complete capture. Detached extraction was included explicitly
  for the intended water-free comparison. Calcium remains in the
  protein graph in both modes. An ion-free receptor was not tested.
* IdoScore returns null for the contribution map. The initial recorder
  assumed a map was available. The recorder was corrected to preserve
  null. For ChemPLP the four finite terms are checked separately. The
  final score also contains a strain adjustment and may include a bump
  term, so no equality to their sum is assumed.
* The pin already has nine extra oxygen copies and one missing oxygen
  on this entry. Neither the later builds nor the independent source
  coordinate inventory have those differences. No protein coordinates
  were repaired before scoring.

## Geometry and preparation

The [first comparator](../scripts/redock_compare.py) checks charge,
implicit and explicit hydrogen counts, bond orders, the amidine and
alternating phenyl ring, score order, finite coordinates and retention
of the receptor, reference and query. RMSD is measured in the receptor
frame without fitting. Both phenyl directions are allowed. For the
cation, interchanging the two nitrogen positions lowers the first
distance in 51 of the 192 conditions counted across both charges.

The [second calculation](../scripts/redock_audit.py) reads the native
ligand anew, rotates the target into the parser frame and enumerates
7! × 2! element-preserving maps. Edge checks leave two strict and, for
the cation, four resonance-aware maps. The largest difference from
the first calculation over all 3,072 returned poses was 4.45 × 10⁻¹⁶ Å
rounded up. The absolute 10⁻¹² Å check allows for binary64 summation
order. Six synthetic tests include damaged graphs, rotated frames,
translations and rank changes.

| Build | Waters by default | Receptor charge | Median first Å | Worst first Å | Median best Å |
|---|---:|---:|---:|---:|---:|
| Pin | 9 | +21 | 0.732 | 1.545 | 0.692 |
| Parent 4a80692d | 9 | +18 | 0.672 | 1.200 | 0.533 |
| Master 46b34fc3 | 9 | +18 | 0.672 | 1.200 | 0.533 |
| Ordered e5c20099a | 9 | +9 | 0.662 | 1.200 | 0.537 |
| Combined ee6733c6 | 5 | +18 | 0.684 | 1.159 | 0.550 |
| Combined with ordering b00f31fb | 5 | +9 | 0.672 | 1.159 | 0.534 |

Each row summarizes 32 conditions. Detached extraction retained zero
waters in all builds. After the [peptide ordering correction](peptide-order.md)
the prepared receptor had 27 fewer hydrogens and nine fewer net
positive charges under either extraction mode. Of 32 parent versus
isolated pairs, 10 first distances decreased, six increased and
16 agreed within 10⁻¹² Å. The largest absolute change was 0.4902 Å
rounded up. The chemical connectivity argument stands independently
of pose quality. Across all builds, twelve steps improved the first
distance in 64 pairs, worsened it in 29 and left three within the
comparison tolerance.

## Reproduction

Use the two files and toolchain from [the earlier study](crystal-pose.md).
Supply a fresh output directory. Jar hashes are checked in the
collector. The final two combined build identifiers in the table
are tree prefixes. The captures, logs and raw archive stay local.

```sh
python3 scripts/test_redock.py
python3 scripts/redock_capture.py "$ARCHIVE" "$OUT" "$GSON" "$PIN" "$MASTER" "$COMBINED" "$PARENT" "$ORDERED" "$UNION"
python3 scripts/redock_compare.py "$ARCHIVE" "$OUT" > "$OUT/report.json"
python3 scripts/redock_audit.py "$ARCHIVE" "$OUT" "$OUT/report.json"
```

The two analysis runs gave byte-identical reports and [audits](../reports/redock-audit.json).
