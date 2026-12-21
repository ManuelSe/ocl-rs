# Repeated stereogenic arms

[MirrorBalanceTest](../validation/java/src/test/java/MirrorBalanceTest.java)
reproduces chirality-002 under `python3 scripts/project.py test-java`.
Use a bare carbon with three or four CH(X)CH₃ arms, X = F, Cl or OH.
For three arms the remaining ligand is hydrogen. No stereo marker is
placed on the central atom. At each arm, X outranks the central carbon,
which outranks methyl, then H. The outward traversal @ therefore gives R.

Reflection exchanges R and S. The repeated arms are interchangeable.
With unequal populations, the mirror cannot have the same identity.
A central carbon with at least two identical arms has no local parity.
With two R and two S arms an exchange of the two pairs can superimpose
the mirror because the center has no independent configuration.

## Reproduction

The 72 drawings include 42 mixed, unbalanced assignments. The pin reports
meso for 2R/1S, 3R/1S and 1R/3S. For 1R/2S the pin reports unknown
chirality. Its center has unknown parity and is counted as a fourth
stereocenter despite `isAtomStereoCenter(0)` returning false. CIP and
all helpers agree. Controls check all-equal and balanced populations.

[CanonizerMesoHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerMesoHelper.java)
can match several neighbors to the same opposite arm. The comparison
rejects the seed pair if three or more neighbors in the same pre-stereo
rank have unequal populations of the two orientations. Require absolute
configurations and constitutionally distinct substituents at each of
those neighbors. Fragment input and dependent configurations remain
outside this check.

## Balanced populations and encoding

The six permutations with two R and two S arms reproduce **chirality-003**
for each X. The input has four absolute configurations. The pin reports
two meso diastereomers and encodes one arm in an AND group. Both default
[IDCodeParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IDCodeParser.java)
decoding and decoding with the encoded coordinates report a racemate
after all helpers are prepared. The IDCode itself is stable but loses
the absolute specification. A single meso form with four ABS arms is
required. The combined comparison pairs the two lists once in parallel
for four equivalent neighbors with only terminal substituents and no
central parity. It avoids choosing partners for coupled or cyclic arms.

## Verification

The pin and 8172df5a passed the three observation methods. Both passed
the corrected expectations with the combined comparison. The ten CIP,
five pseudoasymmetry and three two-pair chirality methods passed in both
states. A separate sweep added Br, I, NH₂ and SH. The table covers all
168 drawings across the seven X choices.

| Arms | S arms | Drawings | Changed IDCodes |
|---|---|---|---|
| 3 | 0, 1 or 3 | 35 | 0 |
| 3 | 2 | 21 | 21 |
| 4 | 0, 1 or 4 | 42 | 0 |
| 4 | 2 | 42 | 42 |
| 4 | 3 | 28 | 28 |

The check compared the original code against both a decoded copy and
the same graph after swapping atoms 0 and 4. It failed on 28 original
drawings and passed on all 168 with the comparison. All corrected
classifications agreed before and after decoding. No stability claim
is made for other encodings or for data already stored with changed
stereo groups.
