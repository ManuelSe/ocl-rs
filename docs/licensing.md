# Redistribution review ledger

Preserve [upstream copyright, conditions and disclaimer](../upstream/openchemlib/LICENSE)
with the read-only source. Retain the complete BSD-3-Clause text in source
and binary documentation where applicable. Never imply endorsement. No
redistribution clearance or original contribution license has been granted.

| Material | Findings and action before redistribution |
|---|---|
| Java source | Per-file digest and notice markers in inventory/generated.json. Review individual headers including unmarked files. Smiles and names alone give no license evidence. |
| Embedded third-party code | Retain smile/LICENSE and README (Apache 2.0) and libsvm/COPYRIGHT. Review Jmol LGPL 2.1-or-later headers in CDXMLParser and XmlReader and Eclipse Public License 1.0 in AnimatedGIFWriter separately. |
| Desktop assets | HTML, icons and cursors are compiled resources. Trace artwork rights, including indirect HTML loads. |
| Parameters and models | Review MMFF tables, COD torsions, rigid fragments, interaction statistics and binary DB separately. Preserve hashes, units and source attributions. |
| Datasets | Hold DrugBank-derived types, druglikeness and toxicity data, contributed test structures and example files for provenance, database rights and license review. |
| Tooling | Local only. Review OpenJFX and platform binaries including WebKit notices, JDK, Maven/plugins, Gson, ASM, JUnit, Python and transitive dependencies per artifact before bundling. See both POMs, scripts/requirements.txt and local build digests. |
| Pilot | Original manual development data, no external corpus. Owner to choose terms and clear names before distribution. |

Notice markers and static associations are triage. No file inherits automatic
clearance from a package-level license.
