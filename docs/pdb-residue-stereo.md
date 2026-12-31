# Stereo groups inherited by 3D residues

[PR 355](https://github.com/Actelion/openchemlib/pull/355) was opened on December 31.

[The residue test](../validation/java/src/test/java/PdbResidueStereoTest.java)
covers pdb-020. The public createResidue contract takes coordinates
and annotations from atom records and connectivity from a template.
The atom records have no relative stereo annotation. A single centre
in an AND group describes a mixture, which changes the identity
represented by the molecule.

## Independent configuration check

Use the five records CA, N, C, O and CB of an alanine-shaped residue.
The side chains of other residues are cropped after CB. Around the
origin the vectors for N, C and CB are positive multiples of (1,1,1),
(−1,−1,1) and (−1,1,−1). Their determinant is negative. Priority is N,
carbonyl C, methyl C then implicit H, so R is expected. Reflection in
the yz plane changes the sign and gives S. Both CIP labels are correct
even on the pin. An inherited relative flag still gives both inputs
one IDCode on ALA, ARG, ASP, GLN, SER and TRP. With absolute stereo the
two configurations must be distinguishable.

Both public overloads, both input orders and both signs give 48
affected cases and 96 controls. Glycine lacks CB. The [pinned CYS
lookup](pdb-audit.md) has its own failure. An extra check on upstream
46b34fc3 and combined tree 45124585 included CYS as a thirteenth
control. Its two identities remained distinct. The Java 8 example in
the draft printed false on the pin, release, parent and upstream.
It printed true with the isolated change and in the combined build.
The proposed change clears the relative atom flags on the copy. The
shared templates remain unchanged.

## Assembly and PR 327

[PR 327](https://github.com/Actelion/openchemlib/pull/327) checks the
number of independent stereo groups before combining molecules. On
[3PTB](https://www.rcsb.org/structure/3PTB), 70 of 223 protein residues
bring a template group into assembly. The single-residue discrepancy
also occurs without the proposed limit. Apply the residue correction
before the limit. No change to the general overflow policy is needed
to repair the residue problem.

Count residues by author chain, sequence number, insertion code and
name. An initial grouping by sequence number missed the insertions
184A, 188A and 221A. The last is an alanine. The corrected set has
34 SER, 14 ALA, 10 GLN, 6 ASP, 4 TRP and 2 ARG. Independently take the
PDB coordinates in integer thousandths of an Å. Subtract CA from N,
C and CB in priority order and divide the determinant by a billion.
The values span 2.214199729 to 2.973246992 Å³. The positive sign gives
S in all 70 cases. With CIP helpers requested the assembly probe
confirmed S for both input formats in all nine builds, including
those that later rejected the assembly.

The [assembly probe](../validation/differential/ProteinAssembly.java)
reads both pinned [3PTB inputs](crystal-pose.md) in five modes, the
four combinations of detachCovalentLigands and assignHappyWaterToProtein
and the no-argument default. Reparse before every extraction. A
successful row requires a protein and a nine-heavy-atom ligand.
Compare the ordered non-ESR fields in the separate output files.
This includes coordinates, element, charge, isotope, radical, H counts,
residue identifiers, atom names, bond endpoints, orders and types.
The optional B factor is unavailable on these molecules. Preserve
the [known unset-field exception](molecule3d.md) as a missing marker.

| Build or comparison | Completed calls | Relative sites in isolated residues |
| --- | ---: | ---: |
| Parent 4a80692d and upstream 46b34fc3 | 10 each | 70 |
| Each with the residue correction alone | 10 each | 0 |
| Upstream with #327 alone | 0 | 70 |
| Upstream with #327 and the residue correction | 10 | 0 |
| Combined tree 18becf9a | 0 | 70 |
| Same tree with #327 reverted | 10 | 70 |
| Combined tree 45124585 including both | 10 | 0 |

All failures were the specific group overflow exception. Both
assertion modes agreed on each build. The non-ESR files were
byte-identical for the upstream and isolated changes, and separately
for the combined proposals with #327 reverted versus the final
combination. Other proposals affect water assignment so these two
families are compared separately. No raw structure is committed.

To reproduce, use the pinned files in a local directory. Build each
variant from its stated base, applying the PR 327 change from
5e650e2b and the four-line edit in the local pdb-020 draft as indicated.
Use Java 21 and a distinct output prefix per build.

```sh
javac -proc:none -cp "$LIB" -d "$OUT" validation/differential/ProteinAssembly.java
for mode in ea da
do
    java "-$mode" -Xmx1g -cp "$OUT:$LIB" ProteinAssembly "$PREFIX-$mode.tsv" \
      "$ARCHIVE/3PTB.pdb" "$ARCHIVE/3PTB.cif" > "$PREFIX-$mode.log"
done
cmp "$PREFIX-ea.log" "$PREFIX-da.log"
cmp "$PREFIX-ea.tsv" "$PREFIX-da.tsv"
```
