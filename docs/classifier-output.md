# Reaction classification output

[PR 356](https://github.com/Actelion/openchemlib/pull/356) was opened on December 31 for all three findings.

These examples describe changes to mapped graphs. Feasibility and
stereochemical mechanism are outside the scope of these tests. The
original classifier can write a log in the working directory. Run
standalone examples in a disposable directory.

## Three results of successful classification

| Draft | Independent check | Pin | Proposal |
| --- | --- | --- | --- |
| reaction-017, S3-A | The registry ID in a substitution must survive packing | IDs 2 and 3 both give 3 | 2 and 3 |
| reaction-018, S1-A | The new carbon bond connects reactants 0 and 1 | −1 and −1 | 0 and 1 |
| reaction-019, S1-A | Two methyl halide halves each supply RC | null | RC RC |

All three changes are pooled as reaction-group-017. The registry
collision silently changes record identity in the returned index.
Persisted words alone cannot restore missing bits. The other issues
affect display fields. Successful classification alone cannot validate
these results. The [earlier retry tests](reaction-classification.md)
check stability across calls.

The registry writer starts with a mask at bit 31. Arithmetic right
shift copies the sign bit, so each successive mask retains all higher
positions. Once a set bit is encountered, all following bits become
ones. With the top byte zero the only possible results are zero and
the 24 low-bit masks of lengths one through 24. A logical right shift
keeps one bit set. In bndSpcDat the molecule identifier is overwritten
by the atom index in the same field. In clssfyHR a locally assembled
string is discarded. In each case the other two outputs were unchanged
by the isolated correction.

## Independent chemistry and implementation conventions

ClassifierCarbonTest generates 64 reactions, each in three modes.
Butadiene and hexatriene are interconverted with cyclobutene and
cyclohexadiene respectively. Each path alternates single and double
bonds. Closing the ring adds a single sigma bond at the termini and
shifts the double bonds inward. Independently vary ring size, direction,
a terminal methyl group, two mapping schemes and atom row order on
each side. Check class, name, both terminal atom maps and the two
permuted index words. An open end has one carbon neighbor and one
pi bond. A closed end has two carbon neighbors and is allylic.
Methyl adds one carbon neighbor. The intramolecular bit is 16 and the
remaining four bond bits encode the size of the resulting ring.
The C table in ClassificationData gives zero-based rows 7 and 6
for changes 0x1001000 and 0x1000010, from the terminal pi losses
at positions 1 and 4 or 1 and 6. These give AC' and AC'' on closure,
EF' and EF'' on opening. The names and bit layout are OCL conventions.

ClassifierHalfNameTest uses methyl and ethyl halides in two directions
and checks a two-bond control. Each terminal halide contributes a loss
of one heteroatom bond. The H table row at 0x4000000 gives RC or
the inverse XF. A two-carbon alkene provides two pi losses in the
D table at 0x11, hence ACC or the inverse EFF. The only explicit
clears of mUnitName (2622 and 2822) discard duplicate units with
`continue`. No accepted unit is counted there. Other methods append
directly to mUnitName for double constructions and rearrangements.

ClassifierFlashTest distinguishes the bond endpoints and the strands.
For butadiene + ethene, maps 1–6 and 4–5 are paired at the new bonds.
Slots used by the two strands instead pair 1–4 and 6–5. The retro
direction has just one reactant. A single coupling with methyl and
ethyl bromide checks different local indices on two molecules.
Unused pairs are initialized to −1 for both molecule and atom.
The affected slots contain valid atoms, with only the molecule
number missing. In the no-index refunctionalisation case there are
legitimately unused paired slots. No change is made to those.

ClassifierWordTest uses ten IDs and yields of 0, 91 and −1 (unknown)
on substitution, closure and opening. Only nonnegative 24-bit IDs
are used, so no registry overflow or sign convention is needed.
The full permutation path for substitution sends the registry alone
to the 32-bit writer. For these electrocyclic examples the first
word includes yield in the top byte and the second permutation carries
only the ID. The fix preserves this caller-defined distinction.
DatabaseReaction has separate reaction and molecule identifiers.
This problem concerns the word emitted from getReactionRegNo and
does not involve the participant list affected by dbreaction-group-001.
The mask for a field shorter than 32 bits is initially positive, so
both shift operations agree for those fields.

## Cope rearrangement

The matched carbons in a Cope rearrangement follow paths 1,2,3,4,5,6
and 3,2,1,6,5,4. Both chains have terminal double bonds. The two
allyl groups 1,2,3 and 6,5,4 each lose a pi bond at one end and gain
one at the other. The former 3–4 sigma bond disappears as the 1–6
bond forms, so all six atom maps must be marked as reaction centers.
An optional methyl on carbon 1 distinguishes the two skeletons and
must remain unmarked. For each direction and both methyl states,
independently reverse atom rows in each participant and exercise three
modes. There are 48 rearrangements plus 48 no-change controls. The
change on each three-carbon strand is 0x1000000 − 0x10000 = 0xFF0000,
row FC' of the E table. Each pair of endpoint maps is checked in the
direction from bond formation toward cleavage. The order between strands
is ignored. Each strand contains three atoms. A mutant that counted the
two bonds instead was detected by the corresponding assertion.

## Reproduction

After setup, run `python3 scripts/project.py test-java`. The tests
use child JVMs with assertions enabled. The three regressions, three
paired controls and electrocyclic test were also run on ten builds
with both sets of expectations and both parent assertion settings.
These include the pin, 2026.12.2, 4a80692d, 46b34fc3, three isolated
patches, their combination and the combined queue before and after.
The Cope check adds 48 rearrangement cases and 48 unchanged controls.

For the supplemental runs set PIN and FIX to absolute paths to the
original and pooled JARs. Run from the repository root.

```sh
python3 scripts/classifier_outputs.py "$PIN" "$FIX"
probe="$PWD/validation/differential/RegistryWords.java"
scratch=$(mktemp -d)
(cd "$scratch" && java -Xmx512m -cp "$PIN" "$probe" pin)
(cd "$scratch" && java -Xmx512m -cp "$FIX" "$probe" corrected)
```

[RegistryWords](../validation/differential/RegistryWords.java) checks
168 public classifications, followed by all 16,777,216 possible IDs
with a zero high byte in the private writer. The public calls are
the observable contract. The writer sweep isolates the bit operation.
All 155 split-field comparisons matched. The chemical tail words
were unchanged in each family. The pin and proposal gave 25 and
16,777,216 distinct values respectively.

[ClassifierOutputs](../validation/differential/ClassifierOutputs.java)
records every Classification field plus participant elements, maps,
markers, atom and bond counts, endpoints and bond types. The
[comparator](../scripts/classifier_outputs.py) checks the complete
record against a list of specific expected changes. The 64 electrocyclic
records are supplemented with ten pairs in both directions, each in
three classifier modes and repeated on the same object. The panel
includes mixed asymmetric double construction and fragmentation, a
Cope rearrangement, substitution, alcohol oxidation, ethene hydrogenation
and unchanged methane. Across 504 calls per build, only 1,008 molecule
slots, 348 header words and 36 unit names changed. The mixed example
appends RC RC to ACC, and XF XF to EFF in reverse. Unchanged methane
returns status 18 except in full permutation mode, where it gives 1.
These comparisons establish isolation on this panel only.
