# CDX enhanced stereo interoperability

The [CDX SDK type table](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_EnhancedStereoType.htm)
assigns OR the one-byte value `3` in node property `0x0446`. OCL writes `5`.
That distinction affects real files. Indigo 1.49.0 rejected every OR molecule
in this sample and read each corrected file with the expected group membership.

## Reproduce the comparison

Use a JDK and two OCL JARs from the same source baseline. In the second
build change only the OR branch in `ChemDrawCDX.CDXAtom.setAtomESRStereo`
from `0x05` to `0x03`. For a combined proposal, build the first JAR with
all other proposals already applied. Use a fresh output directory.

The independent reader is optional and isolated from the required Java suite.
The observed environment used OpenJDK 21.0.10 and Python 3.12.3 on x86-64 Linux.

```sh
python3 -m venv .cache/cdx-reader
.cache/cdx-reader/bin/python -m pip install epam.indigo==1.49.0
.cache/cdx-reader/bin/python scripts/cdx_esr.py before.jar after.jar reports/local/cdx-esr
```

The script compiles [CdxEnhancedGroups.java](../validation/differential/CdxEnhancedGroups.java)
once, runs one JVM per JAR and retains the buffers in `before/` and `after/`.
On success `summary.json` records SHA-256 digests of the JARs, probe and
script, the Indigo version and the counts. A different reader version or
platform may change the exception text. The check requires the observed
`_Map_base::at` failure so an unrelated reader error cannot pass silently.

## Inputs and expectations

- One tetrahedral center in `F[C@](Cl)(Br)I` and two in
  `F[C@H](Cl)C[C@H](Br)I` are exercised in both orientations at each center.
  Every combination of absolute, AND and OR is used. Like relative types
  are tested in one group and in separate groups.
- Each of these 50 cases is exported with no extra helper call, with neighbors,
  CIP or stereoheterotopic symmetry requested after assignment, and with CIP
  requested before assignment. Validation is run after export to keep helper
  preparation independent of validation.
- Each molecule is also placed on both sides of a reaction. The binary check
  walks the CDX object hierarchy for both file types. It checks type and
  group width, values and absence on unrelated nodes. After replacing only
  the old OR type bytes, it compares headers, object IDs, child order, and all
  property payloads. Within an object, the writer can vary property order.
  Properties are compared by key and duplicate keys are rejected.
- Indigo independently reads the molecule buffers. Center indices, group
  types and relative group numbers are checked. The reader check covers
  group membership. It does not establish absolute configuration or test
  reaction import into Indigo or ChemDraw.

The SDK lists `0` unspecified, `1` none, `2` absolute, `3` OR and `4` AND.
The [group number](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_EnhancedStereoGroupNum.htm)
is a separate unsigned 16-bit property `0x0447` for OR and AND. OCL maps group
indices 0 and 1 to file values 1 and 2. This numbering is preserved.
[Indigo](https://github.com/epam/Indigo/blob/master/core/indigo-core/molecule/CDXCommons.h#L20-L27)
and [pycdxml](https://github.com/kienerj/pycdxml/blob/master/pycdxml/cdxml_converter/chemdraw_types.py#L2562-L2567)
also assign OR the value 3. The [ChemDraw 25 manual](https://chemistry.beloit.edu/classes/programs/ChemDraw_25_manual.pdf#page=227)
describes enhanced groups without specifying the binary values. Proprietary
extensions in newer ChemDraw versions remain untested.

## Observed counts per JAR pair

The pinned source `8b796f0e`, review parent `4a80692d`, upstream snapshot
`46b34fc3` and combined baseline `91a51bae` each produced these counts
with an isolated OR edit. The reader identified itself as
`1.49.0.0-g92d28219c-x86_64-linux-gnu-11.2.1`.

| File type | OR files | Files without OR | OR fields changed | Other changed fields |
| --- | ---: | ---: | ---: | ---: |
| Molecule | 130 | 120 | 170 | 0 |
| Reaction | 130 | 120 | 340 | 0 |

Indigo read the 120 controls before the change, rejected the 130 OR
molecules and read all 250 molecules after the change. Negative controls
on a single-center OR output caught an unchanged type, an AND substitution,
an unrelated header edit, a truncated record and a duplicate property.

## Review boundary

The isolated proposal da80a4c3 on 4a80692d and combined tree b64b5697
were checked again in two runs per pair. The latter comparison used
55c78c9b before applying this change. Both summaries repeated exactly.
No proprietary ChemDraw application was tested. The reaction comparison
inspects binary properties only.

[CdxEnhancedStereoTest](../validation/java/src/test/java/CdxEnhancedStereoTest.java)
checks both nodes and their one-based group numbers. The separate
[atom test](../validation/java/src/test/java/CdxExportTest.java)
covers charged ammonium and borate stereocentres and a neutral doublet
phosphoranyl radical. The charges are already correct. The pin writes
32 instead of 2 for the doublet, a further case of cdx-002 covered by
[PR 302](https://github.com/Actelion/openchemlib/pull/302).
The approved patch and its submitted text remain unchanged.
