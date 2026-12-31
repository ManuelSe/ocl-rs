# Repeated chiral arms

## chirality-007

[RepeatedArmTest](../validation/java/src/test/java/RepeatedArmTest.java)
distinguishes a redundant central marker from a genuine configuration.
The [first mirror study](mirror-balance.md) uses only terminal
substituents. Here each arm is CH(F)–CH(Cl)–CH₃ with an optional
CH(Br) before the terminal methyl. All four arms have identical
constitution and two or three independently marked stereocentres.
Only whole-arm permutations can identify two configurations.

Label each arm by its marker bits in the common outward traversal.
If the labels are distinct, the central marker XOR the inversion
parity of the sorting permutation specifies one further bit. A
duplicate allows either sign of the permutation, making the centre's
marker redundant. With m possible arm labels the number of identities
is therefore C(m+3,4) + C(m,4). It is 36 for m=4 and 400 for m=8.

Reflection complements every bit. For the mirror to be identical
the multiset must be balanced under complementation. With distinct
arms the two complementary pairs are exchanged by an even permutation,
which cannot restore the inverted centre. With duplicates the only
balanced option is two copies each of an arm and its complement.
Expect two and four achiral identities respectively.

## Independent checks

The [Python checker](../scripts/arm_identity.py) constructs the graph
and both partitions before comparing IDCodes. It checks the presence
of each centre and compares parities in a common atom order by counting
neighbour transpositions in the decoding map. A three-neighbour site
has one implicit hydrogen. The drawing order of the three heavy neighbours
is already increasing. Both original and decoded centres must be
absolute, with no pseudo flag. Check the molecule's chirality class
separately. No assignment of an R or S descriptor is needed.

[Full counts](../reports/repeated-arms.json) include split identities,
collisions and the number of affected drawings in each field. The
number of rows is 512 and 8,192. RDKit 2025.09.3 independently gave
exactly the predicted partitions with zero splits and collisions.

| Build | IDs for two centres per arm | IDs for three | Interpretation |
| --- | ---: | ---: | --- |
| Pin 8b796f0e | 40 | 424 | 4 and 24 split identities |
| Parent 4a80692d and master 46b34fc3 | 38 | 412 | 2 and 12 splits |
| Earlier local draft b91ead6a | 32 | 384 | 4 and 16 collisions |
| Individual change cb5c22a3 | 36 | 400 | All fields matched |
| Revised draft 46a1935c | 36 | 400 | All fields matched |
| Integrated tree 098ae4f9 | 36 | 400 | All fields matched |

The parent and master observations matched byte for byte. The three
corrected builds also matched one another byte for byte. All seven
builds agreed across CIP and all helpers and assertion modes within
each build. In the earlier local draft 72 and 336 drawings changed
an arm configuration after decoding even though a second encoding
was stable. The earlier draft was never submitted and its approval
is blocked. The collisions measure a regression in that draft.

## Mechanism and controls

CanonizerMesoHelper can reuse the same arm in several mirror matches.
Opposite local parities alone are insufficient. The [two pairs of
arms](pseudo-stereo.md) argument also applies when only the arm
configurations differ. The candidate considers a non-ring carbon
with four constitutionally equal arms, each starting at a known
absolute centre with constitutionally distinct neighbours. Within
each of the two direct parities the arms must have the same preliminary
stereo rank. Otherwise a one-to-one pairing is impossible or the
required two exchanges would preserve the central orientation.
With interchangeable copies match each arm only once.

The proposal was pooled with [relative stereo ranking](relative-mirrors.md)
in [PR 357](https://github.com/Actelion/openchemlib/pull/357). This evidence concerns absolute configurations.
The older eight-leaf limitation remains. All 222 neighbouring tests
gave unchanged outcomes within each assertion mode for parent versus
standalone, earlier versus revised pool and previous versus revised
integration. These comparisons retain failures against pin expectations.
Five editor outcomes differ across assertion modes in the integrated
builds. The tests branch explicitly on assertion status. All six
editor cases passed against the corrected expectations in each mode
on both integrated builds.

## Reproduction

Use the project environment and a clean output folder. Run from
the repository root. Run the RDKit command with the comparison
interpreter. Use a fresh copy of each Java output per build.

    python scripts/test_arm_identity.py
    python scripts/arm_identity.py inputs > cases
    python scripts/arm_identity.py rdkit
    javac -proc:none -cp "$JAR" -d "$OUT" validation/differential/FourArms.java
    for level in cip all; do
      for flag in ea da; do
        java -"$flag" -Xmx512m -cp "$OUT:$JAR" FourArms "$level" < cases > "$build-$level-$flag"
      done
      cmp "$build-$level-ea" "$build-$level-da"
    done
    cmp "$build-cip-ea" "$build-all-ea"
    python scripts/arm_identity.py "$build-cip-ea"

The checker reports differences and exits 1 on affected builds.
The raw files remain local. The draft uses a short example which
returns false on pin, release, parent and master, true with the
individual and pooled corrections. A second test prevents collisions.
