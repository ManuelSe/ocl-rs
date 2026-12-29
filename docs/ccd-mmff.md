# MMFF atom types and charges on neutral acyclic CCD molecules

## Development plan

Use only the pinned CCD development reference rows. Select all connected
trees containing carbon and at least one explicit hydrogen. Limit the
elements to H, C, N, O, F, Cl and Br. Require no isotope labels, neutral
atoms, integral bond orders one through three and exact valences
1, 4, 3, 2, 1, 1 and 1 respectively. Exclude charge separation, cycles
and salts so that the charge-sum and indexing tests can be evaluated
separately from aromaticity and ionization conventions. Coordinates are
irrelevant to this test. Do not filter on either toolkit's predictions.

For each record keep source indices, process heavy atoms before hydrogen
and require all H to remain explicit. Reverse the indices within each
partition and independently reverse edge order and direction. All four
variants should give the same MMFF types and charges after mapping back.
Require agreement of formal charges exactly, atom types exactly and
partial charges within 1e-12 elementary charge per atom. Require the
sum of each charge vector to be zero within 1e-10. These bounds allow
summation roundoff on the selected small organic structures. Reject
nonfinite values.

Use the same input graph to calculate an independent comparison with
RDKit 2025.09.3, MMFF94. Report every typing failure and residual. A
cross-tool difference requires investigation. Agreement is supporting
evidence and cannot establish physical accuracy. The comparison does
not change the accepted reference or authorize access to reserved rows.

## Acyclic results

All 1,802 records with 58,704 atoms matched on atom type and formal
charge exactly. All partial charges and both charge totals passed the
bounds above. All four index and bond presentations agreed. No record
was untyped. The two Java captures matched byte for byte on the pin,
2026.12.2, 4a80692d and the combined tree 903d66ac. They also matched
between builds. RDKit was supplied with the same explicit atoms and
edges directly, with implicit hydrogens disabled.

- Development input SHA-256 as in [ccd.json](../reports/ccd.json).
- Selected graph stream SHA-256
  `66ffd88d67df2c1cc9be9742c187ad9cad22ff3aaf3a43871573852c095ca6f1`.
- Each Java capture SHA-256
  `ed4949cc9a55a20d4fd2361d37e6deb01ebd11ed960c92e39c5f9dfdb900b724`.

The eleven controls include wrong record and mode keys, missing and
nonfinite values, changed types, charge errors with and without a change
in the total and a disconnected graph with the right number of edges.
The comparison uses direct graph construction, so this result cannot
validate import, stereochemical perception or coordinates.

## Reproduction

In a Python environment with the RDKit version above and the Java
toolchain, use the reference rows from the [CCD workflow](ccd.md).
Use an unused output directory for each capture. The graph stream,
both Java captures and per-record report stay local.

```sh
python3 scripts/ccd_mmff.py reports/local/ccd-merged461/reference.jsonl \
  .cache/source/target/openchemlib-2026.12.1.jar reports/local/ccd-mmff-pin
```

## Ring extension plan

Keep the elements, neutrality, explicit valence rules, four graph
presentations, comparisons and bounds fixed. Select connected graphs
with at least one cycle, allowing any number of rings, with only single
bonds throughout. This excludes multiple bonds outside rings too.
Preserve any unexplained differences. Do not use agreement between the
libraries to tune structure selection.

## Saturated ring results

Pass `--rings` with a fresh output directory. The first driver assumed
a tree had been supplied and rejected the extra bond in 026. Read the
full endpoint and order triples instead and reject any trailing tokens.
Added cyclopropane and cyclopropene controls for the two selections.
All 631 eligible records and 24,083 atoms passed the same four
presentations and repeat checks on all four builds. There were no
typing or charge differences under the predeclared criteria.

- Selected graph stream SHA-256
  `d90cc302bb7a16a5fd05b5a6bf075a25089e2574cf017bee8829f493ff7ab9d1`.
- Each Java capture SHA-256
  `d74c65966f42076827f6cd40b563d401cc96d1c254f510de7dec360319683322`.

## Unsaturated ring development sample

Keep the same selection rules and bounds but require a cycle and at
least one multiple bond anywhere in the molecule. A ring with an
exocyclic carbonyl can enter this panel, as can an aromatic system.
Rank eligible component IDs by SHA-256 of ASCII `ccd-mmff-1/` followed
by the ID. Break ties by ID. Compare the first 512. This deterministic
sample limits the number of possible aromaticity and charge conventions
to investigate. Do not substitute another component for any failure.
Treat the source Kekulé form and the graph as read in each toolkit as
distinct evidence when interpreting a discrepancy. For this phase do
not supply aromatic flags to either library.

## Unsaturated sample results

Pass `--unsaturated` instead of `--rings`. All 512 records and 24,082
atoms matched under the same type, formal charge and partial charge
criteria. Each of the four Java builds gave identical capture bytes
in both runs. No component had to be set aside for review.

- Selected graph stream SHA-256
  `e2b7c760e2024effe90072a83ef99924c85f90098f5dafdc20dd1f8677d197c3`.
- Each Java capture SHA-256
  `51fbd21687c8d33d6f6e5d905b3b4372eac76714afde5e77ca22a0dcbd266ad3`.

Across the three disjoint panels, 2,945 development components and
106,869 atoms were evaluated. These include no input formal charges.
Agreement does not settle competing choices of protonation, resonance
form or redistribution of a nonzero net charge.

## Charged panel plan

Use the same development reference bytes and elements, now requiring
exactly one atom with nonzero input charge. Permit one N⁺ with total
bond order four or one O⁻ with total bond order one. Keep all other
valence requirements, connectivity, explicit H and isotope checks.
Include trees and rings, with or without multiple bonds. Rank eligible
records within each charge sign by SHA-256 of ASCII `ccd-ions-1/`
followed by the component ID, then by ID. Compare the first 512 per
sign or the entire stratum if smaller.

Retain all four presentations. Require the formal and partial charge
sums to equal the input net charge within 1e-10. Per-site formal charge
can be redistributed between equivalent atoms. As a result, check it
against the external MMFF assignment, without requiring a localized
input charge to remain localized. Keep the same atom-level bounds and
check presentation invariance. Investigate all exceptions, typing and
numerical differences without removing components from the panel.

## Charged results and retained failures

Run with `--ions` and inspect `report.json`. This run deliberately
returns a nonzero status after writing the report if any record is
untyped or disagrees. Keep these failures outside the green neutral
sample. Both strata were below the cap. All 37 O⁻ and 505 N⁺ records
were included, totaling 24,496 atoms. The four presentations agreed
within each build, including the failure to assign types. No change in
atom order accounted for a charge difference. A net charge error present
in all presentations is reported as a sum failure per toolkit.

The pin, 2026.12.2 and 4a80692d agreed on every observation. Of 542
records, 520 passed all checks. The remaining 22 are accounted for below.
The numbering of source atoms is zero based.

| Input | Observations |
| --- | --- |
| OKG | Neither toolkit assigned MMFF types to this terminal peroxide anion. Java threw BadAtomTypeException. |
| 562, 56C, FUY, 5YY, 5Z4, 4I4, AZH, A1H5W, OEL, 8P5, 04U, 48O, 66V, 4LZ, RBH, 0NP | Both assign type 53 to the formally positive middle N of N=N=N. |
| A1L9J, CG3 | Both assign type 67 to the N in the input N⁺(=O)OH group. |
| ENC | The triply bonded N is type 61 without the type 42 neighbor needed for the special diazonium assignment. |
| ZZR | Both assign the positive N at position 7 type 79. At carbon 2, Java assigns type 78 and RDKit assigns type 2. Partial charges differ. |
| A1H2Z | N at position 15 and H at 45 have types 8 and 23 in Java, versus 10 and 28 in RDKit. The total charge is preserved. |

The 20 inputs from the type 53 row through ZZR have input charge +1.
Both implementations produce zero for the formal and partial totals.
In particular, the supplied terminal N in the type 53 cases carries H.
Do not silently remove H to obtain an uncharged group. The charge
assignments depend on the supported chemical environments of the
parameter types. Agreement on the wrong total cannot justify a correction
to a particular site. See the [earlier scope examples](mmff-charge-assignment.md#other-applicability-limits).
The fused nitrogen-rich rings in ZZR also need independent assessment
of the aromaticity and carbon type conventions. These observations
are unresolved, with no new proposed parameter change.

The [hydrazone proposal](mmff-empirical-torsions.md#mmffparam-002)
alone changes A1H2Z to match the external assignment. Every other
record is byte-identical to the parent. The isolated fix and combined
tree a722e0b8 agree on all records, leaving 21 flagged. Both captures
matched per build. The three neutral panels also reproduced their
original results with the charge-aware reader.

| Stream | SHA-256 |
| --- | --- |
| Selected ions | `79390ccc212655485d1f39460169a4f4447f2ea53d3801e640f5a59588190708` |
| Pin, release and parent | `896c6633addf1dd068d2b7f7677e491e51188eb242b6e2f18e922a63a7869e79` |
| Isolated and combined | `97b9b078b6f17f2ded1db829dd426a2b1bef031e425b56b3edfa3783f7da857c` |

## Charge-separated pairs

Run the CCD command with `--pairs` for every connected development
graph with a single N⁺, a single O⁻ and no other charged atoms.
Keep the same element, explicit valence and isotope checks as for ions.
Repeat with `--pairs --keep-bonds` to check input representation as
described in [the fused-ring tests](mmff-five-ring.md). A nitromethane
control is accepted only by the pair selector. Missing charge and
excess bond order are rejected.

All 586 inputs with 24,502 atoms were processed. The pin, release
and parent agreed on every observation. No ordering differences
were seen. Two records were flagged with either comparison.

- 4HL has a hydrazone. The N and its H change from types 8 and 23
  to 10 and 28 with mmffparam-002 alone. Charge is conserved.
- Neutral 2BZ receives total charge −1. The two adjacent nitrogens
  at indices 18 and 19 receive type 76 and −0.5 each. The joint
  ring proposal mmffparam-004 alone restores zero and matches the
  localized comparison. Across these and the 3,487 earlier graphs,
  the isolated ring changes affected only 2BZ.

The merged corrections matched every type, formal charge and partial
charge with localized input. **2BZ still differs after default RDKit
preparation** in atom types and partial charges. That comparison
returns failure. The ring change alone also retains the 4HL residual.
The following digests cover the input and the two identical captures
per build.

| Stream | SHA-256 |
| --- | --- |
| Selected pairs | `a04fdf9e6e2f84cfdcbb43ff8d4fc2d6d18bfaa5b68ccb13d78b95e77e055dda` |
| Pin, release and parent | `7dcb2786bacc48872d6031c1352fc99a24fc18a8d91012e1dc79cb55c7a74d61` |
| Hydrazone change alone | `524d4fdb880207481abd77b2a38a16f38324e9489d19aebdea0960d785d5b747` |
| Ring changes alone | `a6e8001ca69c4bf8a8d324cb6c9da55e0dfa62d002e6b9f4a954c3b765ffd6f1` |
| Combined tree bd96e6da | `67d6b9507f9ee1f4087088554395fe55ea0959e2b10a3508f8d43ad2f335c1ba` |
