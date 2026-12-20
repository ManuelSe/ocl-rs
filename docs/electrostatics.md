# MMFF pair selection and buffered electrostatics

[ElectrostaticTest](../validation/java/src/test/java/ElectrostaticTest.java)
checks four groups of exact and numerical cases on the pinned build.
Run `python3 scripts/project.py test-java` after setup. Coordinates are
in Å, energy in kcal/mol and gradients in kcal/(mol Å).

## Pair selection

Use 11 explicit-hydrogen graphs including disconnected water, ethanol,
rings from three through seven members, benzene, a branched alkane,
acetic acid and a bridged bicyclic structure. Read the bond endpoints.
Compute all shortest path lengths by Floyd–Warshall. Lengths zero
through three correspond to ONE_ONE through ONE_FOUR and all others
including disconnected pairs to ONE_X. Check both orders and both
lookup overloads. Compare every van der Waals pair and every charged
pair with graph distance ≥ 3. Check for duplicate terms separately.
Use a 100 Å cutoff and MMFF's existing charge values and threshold
for this membership test. [Charge checks](parameters.md) cover charge
assignment separately. The 256 ordered keys on indices 0–15 must give
136 unique unordered keys including self-pairs. Sort by larger index,
then smaller index. The zero-based rank is a(a+1)/2 + b for a ≥ b.

## Raw energy and derivative

For the [pair model](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Electrostatic.java)
use a synthetic charge product q, dielectric constant ε and separation
factor s. The energy is 332.0716 q s / (ε (r + 0.05)ⁿ). Set s to 0.75
for a three-edge pair and 1 otherwise. The constant dielectric model
uses n = 1, the distance model n = 2. The radial derivative is
−n E / (r + 0.05). Apply opposite derivatives along (0, 0.6, 0.8)
and check addition into a nonzero gradient vector. These imposed
charge products and relations test the model in isolation from typing.

Use the full product of two exponents, two relations, three charge
products, three dielectric constants and three distances. For all 108
check the energy, detailed output, the analytic derivative and two
central differences using the [mechanics protocol](numerical.md#mechanicstest).
Bounds 2e−13 for energy and 3e−13 for the gradient allow rounding
of the short arithmetic and the displacement normalization at 2–12 Å.
The distance model's extra derivative factor is a mutation witness.
The TODO in the energy implementation concerns the power of the
denominator. The current exponent agrees with the derivative in both
models on all tested pairs. No coincident sites were used.

## Cutoff and settings

Construct Na⁺ and Cl⁻ at distance 5 Å, disable van der Waals terms,
and check the default, constant, distance and unrecognized model paths.
For each supplied model select 5, its two adjacent binary64 values
and 100 as cutoffs. The comparison uses strict less-than at construction.
After the pair list is built a shorter separation changes energy only
when the pair was already present. The supplied array leaves stored
coordinates unchanged. Disabling electrostatics as well gives zero.
These checks isolate raw energy and its derivative from [optimizer
gradient scaling](scale-gradient-audit.md).

The XOR hashes of (2,1) and (3,0) are both 3 on the pin. The pairs
remain unequal. A hash map containing both retrieves the corresponding
entries separately with the endpoints reversed.
