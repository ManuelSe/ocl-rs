# Chemical Component Dictionary development comparison

The [wwPDB Chemical Component Dictionary](https://www.wwpdb.org/data/ccd)
provides a paired SDF and mmCIF collection. The [archive terms](https://www.wwpdb.org/about/usage-policies)
specify CC0 1.0. Both downloads were retrieved on 2026-12-21. The server
reported 2026-12-13 13:39:36 UTC as the last modification time for both.
The [pin report](../reports/ccd.json) includes both SHA-256 values.
Keep the original compressed archives. The URLs rotate and a newer
snapshot requires a fresh review. Raw records, partition manifest,
transformed input, reference data and Java captures stay local.

## Reproduce

Run setup and test-java first. The optional Python environment needs Gemmi
0.7.3 for reading mmCIF. The two compressed files total about 154 MB.
Reserve several GB for the expanded dictionary and independent runs.
Use a new output directory each time.

```sh
mkdir -p .cache/ccd
base=https://files.wwpdb.org/pub/pdb/data/monomers
for name in components.cif.gz components-pub.sdf.gz
do
    test -e ".cache/ccd/$name" || curl -fSL "$base/$name" -o ".cache/ccd/$name"
done
python3 -m venv .cache/ccd/env
.cache/ccd/env/bin/python -m pip install gemmi==0.7.3
.cache/ccd/env/bin/python scripts/ccd.py .cache/ccd reports/local/ccd-pin
```

To check a locally built repair, add `--candidate /path/to/openchemlib.jar`
and use another output directory. The [candidate report](../reports/ccd-molfile-001.json)
uses the isolated molfile-001 fix on 8172df5a. The candidate mode requires
successful parsing of WUX as well.

## Partition before OCL evaluation

Pair records by the component ID. All 52,426 dictionary and SDF keys must
agree one to one. Retain duplicate structures and every input in source
order. Hash the string `ocl-rs-ccd-v1/` followed by the alphabetically
sorted heavy element counts in uppercase with commas, e.g. `C2,O3`.
Exclude H, D and T only from this grouping step. Use the SHA-256 integer
modulo five. Remainder zero reserves the entire family for a later holdout.
This keeps the same heavy atom composition together even across charge
states and isomers. It cannot prevent shared scaffolds or overlap with
other development corpora.

| Partition | Composition groups | Records |
|---|---:|---:|
| Development | 15,345 | 41,857 |
| Reserved | 3,842 | 10,569 |

Only membership and composition were needed from the reserved set. No
reserved molecule was sent to OCL. The split is internal to this source
and does not constitute independent release authorization.

## Independent checks and results

[The comparator](../scripts/ccd.py) reconstructs the graph from mmCIF
atom names, element symbols, D or T masses, charge, ordered atom rows and
bond endpoints. It checks SDF fixed columns and M CHG entries before
comparison. The [Java reader](../validation/differential/CcdReader.java)
restores original indices using the hydrogen map. The graph comparison
requires all atoms including explicit H, numeric bond orders and the
undirected endpoints. The comparison covers the following counts.

| Check | Pinned | With molfile-001 |
|---|---:|---:|
| Input records in each of two JVMs | 41,857 | 41,857 |
| Parsed, including one empty record | 41,856 | 41,857 |
| Atoms compared | 2,000,101 | 2,000,194 |
| Bonds compared | 2,082,017 | 2,082,114 |
| Complete ideal coordinates | 41,538 | 41,539 |
| Other supplied coordinates | 114 | 114 |
| Missing ideal coordinates and all-zero SDF | 204 | 204 |

For 666 records a missing mmCIF charge was distinguished from a numeric
zero. Require the SDF charge in every case, including defaults. Every
specified mmCIF charge agreed. The 114 records with partial or absent ideal
coordinates and nonzero SDF positions use the SDF values. Positions are
checked in Å exactly after binary32 conversion and OCL's Y and Z sign
changes. These are format checks, not measurements of geometry quality.

For the 204 all-zero records without complete ideal coordinates, OCL
may invent a planar layout. The first exploratory run found 103 records
with different coordinates across two JVMs. The repeated pin run found
108. All changes were confined to this stratum. Preserve both raw outputs
and the changed flags in audit.jsonl. Check finite coordinates and zero Z,
omit only these generated positions from the stable digest and continue
to require the full atom and bond checks. The two pin runs agreed on
the digest of compared fields. Other coordinate variation fails the run.

The single pin exception was [WUX](molfile-parity.md). Its four excessive
carbon valences are independent of the tied-ligand bug. No source record
was silently removed. The reader has six synthetic cases. Nine comparator
controls challenge ID, parsing status, atom loss, element, isotope, charge,
coordinate sign, endpoint and order. This panel does not validate chemical
feasibility or assign reference stereochemistry.

## December 26 cross-build comparison

The [2026.12.2 release](../reports/ccd-release26.json) and the
[combined proposal build](../reports/ccd-combined29.json) each parsed
41,857 records twice. Their reports matched the molfile-001 comparison
apart from JAR hashes. Both input manifests and the digest of compared
fields matched. The two runs within each build differed in 105 and 103
invented layouts respectively.

For each pairing, compare response JSON lines in input order. Require
identical bytes except for records marked `layout` in the audit. On each
difference, check the record ID against the audit and remove only the
X and Y fields (atom indices 3 and 4 in each row). Require the entire
remaining JSON objects to agree, preserving even bond sequence and
endpoint orientation. Check for duplicate IDs and truncated files.

| Different layouts | Combined run 1 | Combined run 2 |
|---|---:|---:|
| Release run 1 | 109 | 109 |
| Release run 2 | 103 | 103 |

No other differences were observed. These counts describe the saved
runs. The layouts are stochastic and the counts are not acceptance
thresholds. The 10,569 reserved records remained outside the comparison.

The [fourteen-fix replay](../reports/ccd-combined31.json) matched the
same report fields apart from its JAR hash. Both runs parsed 41,857
records. The runs differed in 106 generated layouts. Against the two
release runs, the four counts in row-major order were 108, 105, 107
and 104. All differences again reduced to generated X and Y values.

The [combined build with the cluster and storage fixes](../reports/ccd-combined34.json)
also matched all report fields except the JAR hash. The two candidate
passes differed in 104 generated layouts. The four release-to-candidate
counts were 110, 109, 104 and 107. No difference outside generated
planar positions was detected.

## Four stored captures

[Combined build 152](../reports/ccd-combined152.json) includes the proposals
through mmp-009 on 4a80692d, before the dative stereo changes. The number
identifies a local integration build. Each pass parsed 41,857 development
records with 2,000,194 atoms and 2,082,114 bonds. Reserved records stayed
out of scope.

[Replay](../reports/ccd-replay.json) binds the four captures and compares
the ordered atom and bond data across all six pairings. Only generated
planar positions differed, within the 204 eligible records. There were
105 changed layouts between release passes and 106 between candidate
passes. The cross-build counts in row-major order were 109, 111, 110 and
109. All 13 deliberate corruptions were rejected. Repeating the comparison
on the same captures reproduced the report byte for byte. Fresh layout
generation can change both counts and hashes.

Run with the CCD Python environment and both retained capture directories
in release, candidate order.

```sh
python scripts/ccd_replay.py reports/local/ccd-release26 reports/local/ccd-merged152
```

[Combined build 165](../reports/ccd-combined165.json) through phesamath-003
on 4a80692d gave the same development counts and no parser exceptions.
[All four captures](../reports/ccd-replay165.json) agreed on ordered atoms
and bonds. Generated layouts changed for 105 records between release
passes and 108 between new passes. The four cross-build counts were 110,
107, 109 and 108. All 13 corruption controls were rejected. A second comparison
reproduced the report byte for byte. Use the same
replay command with `reports/local/ccd-merged165` as the second directory.
The reserved partition was excluded.

## Composition overlap with other development data

The [overlap audit](../reports/corpus-overlap.json) uses only the split
manifest and development reference from CCD. The seven damaged examples
include repeated IDs, wrong partition, malformed family keys, missing and
extra rows, changed IDs and altered composition. All were rejected. The
reference and release capture directories gave identical reports. Use
the [RDKit environment and NCI, chain](chains.md) and [alkane](alkanes.md)
inputs after all three development panels have been prepared.

```sh
.cache/comparison/bin/python scripts/corpus_overlap.py reports/local/ccd-merged152
```

Partition membership was recomputed for every manifest key. Composition
was independently reconstructed from all 41,857 development atom tables.
The four placeholder sites in ASX and GLX have atomic number zero, written
X in the source dictionary and * in RDKit. Use the original X spelling.
All 4,999 NCI rows enter the calculation with sanitization disabled
because this comparison needs only element counts. That includes the
eight validation rejections. Every CNO chain and every carbon skeleton
through 18 atoms receives its original weight.

| External development data | Rows | Families in common with reserved CCD | Reserved CCD rows in those families |
| --- | ---: | ---: | ---: |
| NCI | 4,999 | 275 | 3,081 |
| CNO chains | 265,719 | 36 | 715 |
| Carbon skeletons | 103,447 | 4 | 13 |
| Combined | 374,165 | 282 | 3,104 |

Family counts overlap across panels. Of the 10,569 reserved rows, 7,465
are outside the combined family overlap with these three sources.
This does not establish exact duplicates, scaffold independence or global
novelty. No membership changed. Preserve all reserved cases and report
the overlap strata separately in a future reviewed evaluation. No reserved
structures were loaded or submitted to either toolkit by this audit.

## December 27 replay through build 208

The [combined build](../reports/ccd-combined208.json) through
phesamath-006 passed both captures on all 41,857 development inputs.
The [four-way replay](../reports/ccd-replay208.json) preserved ordered
atoms and bonds. Only generated planar coordinates changed. The counts
were 105 between release passes, 106 between combined passes and 106,
109, 107 and 109 across the two builds in row-major order. All 13
corruption checks were rejected. Replaying the same captures twice
gave identical report bytes. Use the command above with
`reports/local/ccd-merged208` as the second directory. All 10,569
reserved entries stayed outside Java evaluation.

See also the [independent ring distance checks](ring-shortcuts.md#ccd-development-records) on the same development partition.

## December 29 replay through build 461

The [combined build](../reports/ccd-combined461.json) through modelxy-001
was run twice on 41,857 development entries. All ordered atoms and bonds
matched the release in the [four-way replay](../reports/ccd-replay461.json).
The only changes were generated planar coordinates. Repeat passes differed
on 105 layouts for the release and 109 for the combined build. The four
cross-build counts were 108, 102, 110 and 102 in row-major order.
All 13 corruption checks were rejected. Running the replay twice gave
identical report bytes. Use the earlier command with
`reports/local/ccd-merged461` as the second directory. The 10,569
reserved entries were excluded.

## December 31 combined proposal replay

The [combined tree 18becf9a](../reports/ccd-proposals70.json) parsed all
41,857 development records, including WUX. The [four-way comparison](../reports/ccd-replay70.json)
with the 2026.12.2 release retained every atom and ordered bond.
Generated layouts differed on 105 records between release passes and
105 between combined passes. Cross-build layout changes numbered
107, 105, 108 and 111 in row-major order. All thirteen corruption
controls were rejected. Both comparator runs produced identical reports.

Use the earlier commands with the combined JAR and a fresh output
directory. Run the comparator in the same Gemmi environment as the
collector. The first attempt in the system interpreter failed at import.
Both successful replays reused the complete captures. The 10,569 reserved
records were kept out of Java evaluation.
