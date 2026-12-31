# PubChem Compound development comparison

Use the [PubChem bulk download](https://pubchem.ncbi.nlm.nih.gov/assay/assaydownload.cgi)
and the first [Compound SDF shard](https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF/).
The file dated 2026-12-20 was retrieved on 2026-12-31. Verify the published
MD5 b284780ffcd26d375dc9ad21c7b50f80 and the [pinned SHA-256](../scripts/pubchem_split.py).
The URL rotates. If the digest changes, obtain the archived local copy or
review a new snapshot separately. PubChem makes bulk data available for
download and indicates possible contributor-specific terms. Keep all
records, transformed inputs, manifests and Java captures local. Track only
aggregate evidence and IDs needed for diagnosis.

## Scope and partition

Take all 444,829 records present in the CID range 1 through 500,000.
Require increasing numeric CID and agreement between title and CID field.
Gaps in this range are absent from the source. Retain distinct IDs even
for identical structures. This historical slice does not represent current
PubChem as a whole. There was no random sampling or OCL-based filtering.
Group by the [same heavy composition hash](ccd.md#partition-before-ocl-evaluation)
used for the CCD. Check the manifest and the development inputs on a
second pass before any OCL evaluation. These partitions can still share
scaffolds and overlap other development corpora.

| Partition | Composition keys | Records |
| --- | ---: | ---: |
| Development | 55,887 | 359,715 |
| Reserved | 13,893 | 85,114 |

Only identity, table boundaries, composition, archive checks and manifest
hashing use the reserved records. Keep them out of the chemistry probes.
The development strata by explicit atom count are 4,766 through ten,
58,722 from 11 to 25, 198,850 from 26 to 50, 85,843 from 51 to 100,
11,074 from 101 to 200 and 460 larger. The reserved partition is internal
to this source. No independent release sample is claimed.

## Graphs

The [V2000 comparator](../scripts/pubchem_graph.py) uses atom and bond
columns, M CHG and M ISO. Every nonzero atom mass offset has an explicit
M ISO value. Gemmi supplies atomic numbers. Convert the written x, y and z
fields through binary32 and use (x, −y, −z) in drawing units. Compare all
explicit atoms in source order after [reversing the reader's hydrogen
map](../validation/differential/CcdReader.java). Keep a sorted multiset
of undirected endpoints with order. Count parser failures and field
mismatches by CID. Eleven controls include wrong isotope, wrong axes,
charge, lost atoms, endpoint substitution, changed order and ID drift.

All 359,715 inputs parsed. All 15,709,041 explicit atoms agreed on
element, isotope, charge and coordinates. All 16,141,225 edges agreed on
endpoints. There were 25 order differences across eight records. The
[graph results](../reports/pubchem.json) preserve the eight differences
in all three builds. This comparison leaves implicit valence, aromaticity,
queries and display properties outside scope.

### Double bonds marked with wedges

The [V2000 bond table](https://mdli.com/downloads/literature/ctfile.pdf#page=15)
defines stereo codes 1 and 6 for single bonds. For double bonds it lists
0 and 3. All 13 occurrences of 2/1 and 12 of 2/6 in the development
inputs are metal–oxygen bonds. The [reader](../upstream/openchemlib/src/main/java/com/actelion/research/chem/MolfileParser.java)
selects an up or down single bond before considering order in buildBond.
This accounts for every order difference.

| CID | Metal | Changed bonds |
| ---: | --- | ---: |
| 24401 | Mn | 3 |
| 24959 | Mn | 6 |
| 30318 | Os | 4 |
| 61604 | Mn | 3 |
| 88415 | Os | 2 |
| 123106 | Re | 3 |
| 160932 | Mn | 2 |
| 169258 | Ru | 2 |

The [diagnostic](../scripts/pubchem_wedges.py) clears the stereo field,
changes order to one or reverses wedge direction in separate copies.
Clearing restores every double bond. Explicit singles and reversed
wedges give the same bond table as the original in OCL. RDKit 2025.09.3
with sanitization disabled reads the order field on all 32 inputs.
Retain the source conflict. No intended stereochemistry can be inferred
from this comparison alone.

### Radical controls

The [separate comparison](../scripts/pubchem_radicals.py) reads both
charge code 4 and M RAD. They identify the same 1,013 doublets across
390 records. The first prediction overlooked four additional singlets
on CID 498830. The carbon atoms at positions 13–16 in one-based order
have valence two. The [abnormal valence setter](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java)
explicitly assumes singlet carbene in that case. Clearing both sources
of doublet labels restores zero flags at the doublets while preserving
the four singlets. Removing the four valence specifications separately
clears the remaining flags. All 781 paths agreed. This tests OCL's
interpretation of the recorded fields without assigning physical spin
states to the source compounds.

See the [stereo comparison](pubchem-stereo.md) for the wedge geometry
and atom parity observations.

## Reproduction

The optional panel uses Java 21, Gson 2.11.0, Python 3.12, Gemmi 0.7.3
and RDKit 2025.09.3. Supply the reference jar from the standard build,
upstream 46b34fc3 and combined tree 45124585. Their digests are recorded
in the report. Use a fresh output directory and allow 15 GB for local
intermediates. A working copy of the original archive is required if the
current download no longer matches. Run from the checkout root in Bash.

```sh
set -eu
file=Compound_000000001_000500000.sdf.gz
url=https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/CURRENT-Full/SDF
test -e "$file" || curl -fsSL "$url/$file" -o "$file"
echo "b284780ffcd26d375dc9ad21c7b50f80  $file" | md5sum -c -
out=reports/local/pubchem
mkdir "$out"
for partition in data repeat
do
    python3 scripts/pubchem_split.py "$file" "$out/$partition"
done
cmp "$out"/{data,repeat}/split.json
for build in pin master combined
do
    case "$build" in
        pin) jar=$PIN ;;
        master) jar=$MASTER ;;
        combined) jar=$COMBINED ;;
    esac
    python3 scripts/pubchem_capture.py "$out/data" "$out/$build" "$jar" "$GSON"
    python3 scripts/pubchem_graph.py "$out/data" "$out/$build"
done
libs=("$GSON" "$PIN" "$MASTER" "$COMBINED")
python3 scripts/pubchem_wedges.py "$out/data" "$out/wedges" "${libs[@]}"
python3 scripts/pubchem_radicals.py "$out/data" "$out/radicals" "${libs[@]}"
python3 scripts/pubchem_centres.py "$out/data" "$out/sites"
python3 scripts/pubchem_stereo.py "$out/sites" "$out/stereo" "${libs[@]}"
python3 scripts/pubchem_parity.py "$out/sites" "$out/stereo"
```

Compare split.json, the three graph.json files, the wedge and radical
summary.json files, and stereo results.json, java.json and parity.json
with the corresponding report sections. Graph and angular comparisons
report differences. A successful exit alone does not establish agreement.
The first and repeated full captures agreed byte for byte. Each build
also matched across assertion modes. Keep the 325 failed radial
predictions and eight order differences visible on a replay.
