# Review of inferred oxygen charges and nested stereochemistry

Keep **S3-A** for aromaticity-002 and chirality-005. One changes formal
charge silently and the other can change molecular identity and stereo
groups. The examples below test different public paths and have distinct
failure modes. No patch interaction was observed. Keep separate proposals.
These are synthetic challenges, with no estimate of prevalence or change
to reference approval.

## aromaticity-002

[ReviewNitro](../validation/differential/ReviewNitro.java) builds individual
V2000 records in memory. SDFileParser reads the molecule. The marker
`From CSD data.` in a synthetic comment selects MolfileParser's
deduceMissingCharges path, which enables charge inference in
AromaticityResolver. No CSD records were used. Type 4 on terminal N–O
bonds deliberately exercises a representation accepted by this reader.
No claim is made that an exporter produces these records or that this
is a general convention for non-ring bonds. Coordinates are placeholders.

Seed 0 retains the supplied order. Seeds 1–63 shuffle atom and bond
rows and independently reverse bond endpoints. Check connectivity and
elements by the original logical indices after reading and preparing
CIP helpers. In mode 0, omit formal charges and use the two delocalized
N–O bonds. In modes 1 and 2, localize the double bond on opposite oxygens
and supply the charges explicitly. Accept either resonance form. The
bond orders must sum to three on each terminal pair. A four-valent
nitrogen is positive, a terminal oxygen with a double bond is neutral,
and a terminal oxygen with a single bond is negative. Every other atom
is neutral, including the alkoxy oxygen of the nitrate ester.

| Mode 0 record | Bad rows on pin and parent / 64 | After correction |
| --- | ---: | ---: |
| Nitroethane | 22 | 0 |
| Methyl nitrate | 22 | 0 |
| Nitrobenzene | 27 | 0 |
| 1,2-dinitrobenzene | 32 | 0 |
| 1,3-dinitrobenzene | 32 | 0 |
| 1,4-dinitrobenzene | 32 | 0 |

All 167 failing records had a double-bonded oxygen with charge −1.
Count each record once, even if two groups could be affected. The
amine oxide check can encounter this oxygen first. The proposed bond
order check prevents that assignment. The 768 explicit controls passed
throughout. Another 64 records require actual charge inference for
pyridine N-oxide with a delocalized ring. The six ring bonds remained
aromatic and the N⁺–O⁻ bond remained single on every build. Metal
coordination, ambiguous hydrogen placement and geometry-based inference
are outside this panel.

## chirality-005

[ReviewMirrors](../validation/differential/ReviewMirrors.java) reads each
SMILES once. Public swapAtoms and swapBonds calls permute the existing
drawing without altering its coordinates or wedge directions. This
decouples numbering from SMILES branch order and coordinate invention.
Seed 0 leaves the molecule alone. For seeds 1–15, residues 1, 2 and 0
modulo three vary bonds, atoms and both respectively. Rebuild CIP
helpers, encode, decode, rebuild and re-encode.

Each nested family has eight CH(F)CH3 ends. The eight bits give the
terminal hands. Reflection inverts them and reverses each ordered pair
of branches at every level, equivalent to reversing the byte and
complementing it. Test all 16 self-reflected keys plus the enantiomer
pair 0 and 255. The fourth ligand of the root varies by family.

- Bromine and para-nitrophenyl preserve the 16 meso assignments. Each
  meso drawing represents one form. The two remaining keys are chiral.
- A fully specified CHBrF substituent breaks reflection symmetry in
  every case. All 18 configurations must remain known enantiomers.
- Use the same position for an unspecified centre or a single AND or
  OR member. Require the correct location on the bromine-bound carbon
  and no new group membership after decoding. No global chirality
  category is asserted for these three panels.

The two small controls each use all four marker pairs. With the written
neighbour order, equal markers give meso tartaric acid and opposite
markers give cis-1,2-dichlorocyclopropane. The other two configurations
in each family are mirror partners. Each family must give three IDs.

| Family | Rows | Rows failing any check on pin and parent | Changed IDs after correction |
| --- | ---: | ---: | ---: |
| Bromine | 288 | 160 | 4 |
| Nitrophenyl | 288 | 160 | 2 |
| CHBrF absolute | 288 | 6 | 6 |
| CHBrF unspecified | 288 | 6 | 6 |
| CHBrF AND | 288 | 6 | 6 |
| CHBrF OR | 288 | 6 | 6 |
| Tartaric acid | 64 | 0 | 0 |
| Dichlorocyclopropane | 64 | 0 | 0 |

The original builds fail 344 drawings and six additional family-level
cardinality checks, hence the final assertion count of 350. Each nested
family has 20 IDs instead of 18. All 30 changed rows had split IDs for
key 105 or 150 and additional relative membership after decoding. No
seed-zero ID changed. The other failures concern chirality classification.
After correction every check passes. The candidate uses local mirror
continuation to resolve disconnected ties and suppresses duplicate
normalization inside fully absolute enclosing fragments. A single ESR
member attached outside those branches does not test multiple interacting
groups inside them. The cyclopropane controls do not establish correctness
for rings crossing a nested mirror boundary. No migration of old IDs
was tested.

## Reproduction

Run from the repository root on JDK 21. Set OCL to the chosen classpath.
In isolated runs prepend the corresponding changed class directory
compiled with `javac --release 8` against parent 4a80692d. For a paired
run prepend both. The two programs print TSV rows, write summaries to
stderr and exit nonzero for failed expectations. Capture both commands
even when the first fails.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$OCL" -d "$out" validation/differential/ReviewNitro.java \
  validation/differential/ReviewMirrors.java
for task in ReviewNitro ReviewMirrors
do
  rc=0
  timeout 90 java -ea -Xmx384m -XX:ActiveProcessorCount=2 -Djava.awt.headless=true \
    -cp "$out:$OCL" "$task" > "$out/$task.tsv" || rc=$?
  echo "$task exit $rc"
done
sha256sum "$out"/*.tsv
```

- Pin 8b796f0e and parent 4a80692d produced identical tables. Nitro
  SHA-256 was `a97f4feec158ade66034fd0fcf8649f4b755bdf4c591be4f7d950278898bd29a`
  and mirrors `9381a241ad457449b17c04897c2a77255b046aebb33e22f60be1bb6ca53973c0`.
- Isolated 3f533cb7 for nitro and 03a8ca79 for mirrors matched their
  paired run and integration 80ffdd15. Nitro SHA-256 was
  `edcf3457f66d1725cd626f699975f1408057927a500bce79edfdfa90d240d313`
  and mirrors `e4cbedfee655c927b761b8c13de008b24f53c4621e4fd708b811ddf8d139c7c3`.
  Nitro TSV records the check result per row. Mirror TSV also retains
  the complete canonical code. No drawings were dropped.
