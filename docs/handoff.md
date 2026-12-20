# Java Reference Validation 1.0 · 2026-12-20

**Rust CLOSED.** The [dashboard](dashboard.md) records partial evidence across
the domain matrix. Review the [28 pinned findings](upstream-review.md),
[decision history](decisions.md), [gate](../validation/gate.json) and
[Bootstrap handoff](bootstrap-handoff.md). No upstream pin or accepted
reference has changed.

## Reproduce

Linux x86_64, Python 3.12.3, Git 2.43.0, Maven 3.9.9, JDK 21.0.10,
OpenChemLib 2026.12.1 at 8b796f0e9e24d0e216baf42419806ed62f863ccf.
Use full submodule history for the historical comparison. First setup and
coverage require network access for development dependencies.

```sh
python3 scripts/project.py setup
python3 scripts/project.py verify
python3 scripts/project.py history-java
python3 scripts/project.py ensemble-java
python3 scripts/project.py coverage-java
python3 scripts/project.py mutation-java
python3 scripts/project.py benchmark-java
python3 scripts/project.py status
```

Run the separate [corpus comparison commands](chains.md) for RDKit and NCI.
The local reports directory contains JUnit results, JaCoCo XML, unentered
signature IDs, historical samples, raw corpus captures and warmed benchmark
samples. Preserve the [replay protocol](state-traces.md) before proposing
any observation changes. The pilot SHA-256 remains
52a924a3e4d9628efab55d9dd83c32e00698761c281a58527cc24d34a9bf3ec8.
The state trace SHA-256 remains
f088eb2d8faf7f28143c64daf645c82d44b239b19ab765da0a7d4e7920d81c7a.

## Results and boundaries

- 150 JUnit methods passed, zero skipped. Two fresh captures reproduced
  36 pilot cases, 52 state sequences and 78 frames. The independent checks
  include 110 field assertions and 29 identity relations. Thirteen targeted
  mutants were caught.
- [Ensemble replay](ensembles.md) produced 400 frames twice across 104
  streams. A separate screen checked 4,096 first torsion proposals.
  [Charge checks](parameters.md) covered 9,900 MMFF94 keys in both directions.
  [RDKit comparison](../reports/charges.json) agreed on types, formal and
  partial charges at 72 atom indices across eight inputs.
- [Axial OR loss](axial.md) and [incomplete RXN acceptance](reaction-files.md)
  reproduced on the pin and 9cb9923f. PRs 188–196 are now merged upstream.
- Eleven further findings have paired controls in [MOL I/O](io-audit.md),
  [reaction processing](reaction-audit.md), [MMFF and PheSA](model-audit.md)
  and [matrix calculations](matrix-audit.md). All 22 audit tests reproduced
  on both 8b796f0e and 9cb9923f. PRs 197–207 are open upstream.
  The daily local watcher covers PRs 188–207. All 28 discrepancies remain
  pending disposition on the unchanged pin.
- A further 28 tests exercise [SMARTS](smiles-audit.md),
  [descriptor behavior](descriptor-audit.md) and [docking derivatives](interaction-audit.md).
  Eight findings were reproduced on 2d39ecf3. Seven local PR drafts cover
  them. On a combined Maven build, all 149 portable tests passed with
  corrected expectations for the nine merged fixes and eight new findings.
  The pin location check was excluded. All 52 traces and 36 pilot cases matched.
- Inventory and coverage initially overlapped in the same Maven target.
  Regenerate inventory before coverage and run project commands sequentially.
- [Issue 183](numerical.md) reproduced before minimization with the historical
  parent and merge, two JVM runs each. Numerical screens remain provisional.
- Two Java passes and RDKit agreed on 265,719 synthetic chains. Of 4,999 NCI
  records, all replayed in Java. RDKit rejected eight on valence checks.
  Preserve those records for review. These are development corpora.
- 423 explicit public targets, 1,261 measured method or constructor entries,
  58 partial components of 748 and zero complete. The [review index](../validation/review-inputs.json)
  binds 104 inputs and the resource digest. Verify rejects nine damaged
  evidence variants. An independent positive gate evaluator remains open.
- [Clean hosted validation](https://github.com/ManuelSe/ocl-rs/actions/runs/50544003742)
  passed at ec8bc9b. The [subsequent workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50544335838)
  passed both the clean validation and differential jobs. No signed scientific exceptions,
  held-out release suite, comprehensive benchmark or Rust implementation.

## Next eligible work

1. Obtain independent dispositions for the [review queue](upstream-review.md).
   Track PRs 197–207, replay merges 188–196 against the pin and reconcile
   the eight NCI valence differences. Keep provisional evidence separate.
2. Classify unmapped signatures, group equivalent overloads with justification
   and extend high-risk cases for pseudoasymmetry, reaction catalysts, stochastic
   docking, force-field parameters and depiction with reviewed fonts.
3. Validate release and held-out corpora, define powered stochastic comparisons,
   run domain benchmarks, and challenge the complete positive gate against
   missing or stale signed evidence. Keep Rust blocked until every criterion passes.

OCL-RS changes are pushed to ManuelSe/ocl-rs. The original user brief stays
outside the index. Its contents are tracked in docs/project-brief.md.
