# Paired Sketch reader replay on CCD development records

This supplements the [independent Sketch records](sketch-records.md)
with structures from the [wwPDB CCD development split](ccd.md).
It tests whether each reader preserves the **same pinned 2D drawing**.
It does not establish the correct configuration of a CCD component or
the interpretation of Sketch files from other vendors.

## Selection and preparation

Both development JSONL hashes must match [the pin](../reports/ccd.json).
No new download or reserved data is used. From 41,857 development rows,
keep all 16 with more than 256 explicit atom rows. Among the others,
41,417 have finite supplied reference coordinates and more than one Z
value. Rank them by SHA-256 of `ocl-rs-sketch-1/` followed by the component
ID. Select the first 2,048 and restore input order for the full 2,064.
The known WUX parser case is outside this selection.

The [Java driver](../validation/differential/CcdSketch.java) uses the pin
to parse the SDF records without overriding the chiral flag. Generate 2D
coordinates with CoordinateInventor seed 302. Use the ordinary default
for the 2,048 and mode 0 for the large records to retain explicit H. The
latter range from 264 to 440 atoms. Invalidate stereo helpers and request
CIP after layout so the comparison uses the actual wedges. Retain the
source IDCode separately. The 3D and drawing IDs differ for **7IR and
A1MDR**. Both are included, and both recover the drawing ID on the paired
reader corrections. Neither is evidence of 3D fidelity.

The pin writes every Sketch buffer once per capture. All readers take
the identical stored bytes. The [comparator](../scripts/ccd_sketch.py)
also checks the nested chiral object directly in the record stream. It
rejects order and membership changes and exercises one mutation per
compared field, plus positive and negative chiral object controls.
Two fresh JVMs per encoding and per reader produced identical JSONL
within each pairing. No encoding failures or omitted selected rows.

## Observations

Counts are records. Every row has the same denominator of 2,064.
ESR here means atom index, type and group at sites with atom parity 1 or
2. Full equality additionally checks IDCode, chirality, indexed element,
isotope, formal charge, radical, atom map, undirected endpoints and simple
bond type, atom and bond parities with pseudo flags, explicit abnormal
valence and stereo problem flags. Coordinates and wedge drawing style
are outside this comparison. Raw results preserve the reader's helper
state. The last column repeats the comparison after invalidating stereo
helpers and requesting CIP on the decoded molecule.

| Reader | Read | IDCode equal | ESR equal | All raw fields equal | All after CIP |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pin 8b796f0e | 2,048 | 947 | 953 | 903 | 946 |
| PR base 4a80692d | 2,048 | 947 | 953 | 903 | 946 |
| Base with sketch-001 | 2,048 | 2,034 | 2,048 | 1,903 | 2,034 |
| Base with sketch-003 | 2,064 | 948 | 954 | 904 | 947 |
| Base with both reader changes | 2,064 | 2,050 | 2,064 | 1,919 | 2,050 |
| Combined c67b5174 | 2,064 | 2,050 | 2,064 | 1,919 | 2,050 |

- The pin and PR base produced identical captures. The two-reader
  proposal and combined build also produced identical captures.
- Of the 2,048 readable originals, 1,111 drawings have a local chiral
  object. All 1,095 restored ESR vectors occur there. All 937 unmarked
  observations were unchanged. The grouped reader restores 1,087
  drawing IDCodes, retains the previous 947 matches and leaves 14
  mismatches. Of the restored drawing IDs, 1,085 also match the
  original 3D ID. No matching field became a mismatch on these rows.
- All 16 large inputs fail with ArrayIndexOutOfBoundsException on
  the pin, base and isolated stereo fix. With the growth change alone
  they all read, but 15 still lose their absolute assignments. All
  fields for all 16 match with both changes. Growth alone leaves the
  other 2,048 observations unchanged.
- Among the combined results, 131 raw parity and problem flag differences
  persist, 102 also with a chirality difference. The same parity and
  problem flag mismatches predate the changes. The reader requests
  `cHelperAll`, which includes nitrogen parity recognition. All 131
  differences disappear after the fresh CIP comparison. Both captures
  remain available. No general claim about nitrogen configuration follows.
- The 14 remaining IDCode differences coincide with 51 absent explicit
  abnormal-valence annotations. They predate both fixes. Seven of the
  drawings carry a chiral object. The component IDs are 5IR, 9UK,
  A1L0F, DW5, DYI, I8K, OHX, PBM, PCD, QIY, R3H, T9L, U5J and VVB.
  This comparison does not establish a vendor rule for valence encoding.

## Reproduce locally

Use Java 21, Python 3.11 or later, Gson 2.11.0 and the original
development folder from [the CCD comparison](ccd.md). Use separate
candidate JARs built against the PR base with each of the two reader
patches alone, both together and the full proposal build. The writer
always comes from the checksummed pin, including for the combined
reader. Use a new output folder for each run.

```sh
python3 scripts/ccd_sketch.py "$CCD_DEVELOPMENT" "$OUTPUT" "$PIN" "$GSON" \
  --reader base="$BASE" --reader stereo="$SKETCH_001" \
  --reader growth="$SKETCH_003" --reader grouped="$READERS" \
  --reader union="$COMBINED"
```

Keep the sample, wire bytes, raw and recomputed observations, repeated
outputs, diagnostic logs, audit and summary local. The summary contains
JAR and capture hashes. The audit records every selected ID and the
differences or exception for every reader. The sample SHA-256 was
`ecbbe17428df4877cbf99fe0027f93d948e45dbe47d7fbfbad373f70ec5b66a0`.
The pinned wire JSONL SHA-256 was
`a29c4d92c613b3db6028a45bbdb95deb6bb91817163185b7ed61186ca4f30a6f`.
The audit with the labels above was
`f782fdcccab15589847bb549142cb03160cc3829c5a6c4828eadf68b8c92a8fa`.
This standalone replay adds no fast-suite or coverage-agent counts.
