# Direct delocalization resolution

[AromaticResolverTest](../validation/java/src/test/java/AromaticResolverTest.java)
exercises both constructors and both public overloads of
[AromaticityResolver](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AromaticityResolver.java).
Run `python3 scripts/project.py test-java` after setup. The two
characterizations are separated from the corrected assertions in the
[expectations patch](../validation/deviations/expectations.patch).

## Independent expectations

A single bond marked in the input mask can be promoted. Alternatively,
delocalized bonds can be supplied directly and the mask omitted. The
input mask is consumed on this pin. Construct a new mask for every
call. The short overload disallows charge changes and assumes that
hydrogens can be implicit. The tests read the bond types after rebuilding
the ring helpers and keep insertion order separate from logical edges.

| Panel | Drawings | Expected relationship |
| --- | ---: | --- |
| Paths and query fragments | 288 | An even carbon path with all bonds selected has one alternating assignment starting and ending in double bonds. An open query keeps its delocalized bond types. |
| Benzene, pyridine, furan, thiophene and naphthalene | 320 | Every participating carbon and pyridine nitrogen has one incident double bond. The oxygen and sulfur donors each have none. All ring bonds are aromatic. |
| Imidazole | 96 | Of the two nitrogens, only the one carrying H has two single bonds. The longer pair of incident bonds is used to select that nitrogen under this resolver's tie convention. |
| Acetate | 48 | One C=O and one C–O⁻, net −1. Either oxygen can carry the charge. |
| Pyridine N-oxide | 48 | The ring nitrogen is positive and the terminal singly bonded oxygen is negative. |
| Biphenyl | 320 | Both phenyl rings admit alternating bonds. The link stays single. |
| Nitromethane | 1,152 | One N=O and one N–O⁻ balance N⁺. Either oxygen can carry the negative charge. |

Counts include separate executions of both bond encodings where
applicable. Seeded shuffles can revisit equivalent drawings. The
imidazole panel checks the policy with synthetic lengths 1.40 and
1.33. It does not validate general tautomer preferences. For open query
paths the pin returns false while retaining the requested delocalized
bonds. The status could describe failure to localize rather than failure
to preserve the query. This is recorded as a convention pending
clarification.

## aromaticity-001 · Repeated resolution

Two masks each select one six-membered ring in a twelve-carbon
biphenyl skeleton. A fresh resolver returns true on each call.
A reused resolver returns true then false despite the same successful
bond assignments. This holds for both processing orders, 16 drawing
seeds and five helper preparations before each call, including no
explicit preparation, neighbours, rings, CIP and all helpers.

The previous atom count is retained while the added-electron count is
reset. The second call compares six added electrons with twelve atoms.
Resetting the counters at initialization restores both success results.
Direct callers found in the pinned Java sources instantiate a resolver
for each operation. Reuse has no documented restriction, but its
practical exposure is uncertain.

## aromaticity-002 · Charge on a double-bonded oxygen

[PR 364](https://github.com/Actelion/openchemlib/pull/364) was opened on December 31.

Specify the positions of C and N among the four heavy atoms. The
remaining positions are O. Cross the 12 possibilities with six edge
orders, two bond encodings, explicit and implicit methyl hydrogens,
and four helper preparations. The formal charge on terminal oxygen
with two lone pairs and a double bond is 6 − 4 − 2 = 0. A singly
bonded oxygen with three lone pairs has charge 6 − 6 − 1 = −1.
Nitrogen with four bond orders and no lone pair contributes +1.

The pin leaves an extra negative charge in 384 drawings. The first
oxygen by index precedes nitrogen in eight of the twelve placements.
When that oxygen is visited second at nitrogen, the other oxygen is
double bonded and encountered first by the amine oxide check. The
pin adds a negative charge there as well. Requiring a single bond
before assigning that charge restores neutrality in all 1,152 cases.
The existing positive nitrogen and single-bonded oxygen in the
pyridine N-oxide control are preserved.

## Focused verification

The pin 8b796f0e passed all eight methods on two runs. Release
2026.12.2, snapshot 4a80692d and the prior combined candidate
acaefef8 matched the same characterizations. Under the corrected
expectations only the two named regression methods failed. Each
isolated patch passed seven methods with only its unrelated regression
remaining. Both patches passed all eight when compiled together and
when applied to the combined candidate source, including its
[structural valence changes](atom-list-valence.md). Temporary changes
to expected charge or double-bond counts caused all eight methods to
fail. These checks do not cover coordinated metals, uncertain bond
lengths or arbitrary fused heterocycles.

## MOL2 import

[NitroRecords](../validation/regression/NitroRecords.java) sends a
seven-atom nitromethane record through Mol2FileParser. The 24 heavy
atom orders use consecutive serial numbers. Swap the two oxygen bond
rows and reverse the endpoint convention independently. Keep three
explicit hydrogens. These are synthetic representations, including a
pair of `ar` bonds accepted by this reader. They do not establish how
often an exporter uses that convention.

```sh
java -cp "$(cut -d: -f1 validation/java/target/cp)" validation/regression/NitroRecords.java pin
java -cp "$CANDIDATE_JAR" validation/regression/NitroRecords.java corrected
```

The input leaves the formal charges to be inferred. Nitrogen with a
double bond and two single bonds has charge +1. Of its two terminal
oxygens, only the one with a single bond needs charge −1. Check both
possible localizations. Of 96 delocalized representations, 32 had
total charge −1 on the pin, release 2026.12.2, snapshot 4a80692d and
the prior combined JAR. The isolated change and the new combined JAR
gave neutral molecules in all 96 cases. All 192 explicitly localized
controls gave neutral molecules.

## Re-encoded CCD nitro groups

Use the [development partition](ccd.md) in two fresh work directories.

```sh
ref=reports/local/ccd-merged208/reference.jsonl
python3 scripts/ccd_nitro.py "$ref" reports/local/nitro-pin
python3 scripts/ccd_nitro.py "$ref" reports/local/nitro-fixed --jar "$isolated"
```

The [selector](../scripts/ccd_nitro.py) uses only source atom types,
formal charges and adjacency. Restrict elements to H, C, N, O, F,
Cl, Br and I with no isotope labels and no unknown charges. Require
one N⁺ bound to carbon by a single bond and to two terminal oxygens
by a double and single bond respectively. Only the latter oxygen
is charged (−1) and all remaining atoms are neutral. This selects
500 structures. Preserve explicit H and track their reordering.

The [probe](../validation/differential/CcdNitro.java) reverses atom
and bond insertion separately and together. With original orders
and formal charges, changing charges is disabled. A second series
removes the two charges, replaces the two N–O bonds with delocalized
bonds and permits the resolver to infer charges. Either oxygen may
carry the single bond. Both series check every charge against the
electron-counting rules above and require successful resolution.

| Build | Original failures / 2,000 | Re-encoded failures / 2,000 |
|---|---:|---:|
| [8b796f0e](../reports/ccd-nitro-pin.json), 2026.12.2, 4a80692d | 0 | 118 |
| [aromaticity-002](../reports/ccd-nitro-aromaticity-002.json), 435-head combined tree b6fe3159 | 0 | 0 |

Each build was run twice. Captures were byte-identical within each
row. Extra negative charge appeared on the double-bonded oxygen for
47 distinct records, including 16 with errors in all four orders.
In the report mask, bit k identifies a failing re-encoding with atom
order reversed if k & 1 and bond order reversed if k & 2. This
experiment changes the representation deliberately. The 118 failures
do not indicate errors in the source dictionary.
