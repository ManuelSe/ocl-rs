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

The pin and 8172df5a each passed the two observation methods. With the
comparison, both passed the corrected expectations. The ten CIP, five
pseudoasymmetry and three two-pair chirality methods passed in both
states. A separate sweep added Br, I, NH₂ and SH. Of 168 drawings, 49
IDCodes changed, all in unbalanced populations. The check compared
the original code against both a decoded copy and the same graph after
swapping atoms 0 and 4. It failed on 28 original drawings and passed
on all 168 with the comparison. Code stability does not certify ESR
or chirality after decoding a balanced population.
