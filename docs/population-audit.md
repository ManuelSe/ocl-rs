# Returned conformers and local relaxation

This study tests coordinates delivered by `ConformerGenerator.getNextConformer()`
at OpenChemLib `8b796f0e9e24d0e216baf42419806ed62f863ccf`. It supplements the
separate torsion proposal study in `validation/ensembles/protocol.json`.
No raw streams are accepted references. The checks concern reproducibility,
gross geometry, stereochemistry and selected force-field symmetries.

## Replay

Run from the repository root after setup on Linux with JDK 21. The ordinary
Java suite includes five tests in `PopulationAuditTest`. Three longer protocols
use the same code in separate JVMs. Each launch must exit successfully.
Compare streams byte for byte on the same runtime.

```bash
set -e
python3 scripts/project.py build-java
mkdir -p reports/local
cp="validation/java/target/test-classes:$(cat validation/java/target/cp)"
for mode in population stress holdout
do
  for run in 1 2
  do
    java -ea -Xmx512m -cp "$cp" validation/ensembles/PopulationProbe.java "$mode" \
      >"reports/local/$mode-$run.jsonl"
  done
  cmp "reports/local/$mode-1.jsonl" "reports/local/$mode-2.jsonl"
  sha256sum "reports/local/$mode-1.jsonl"
done
```

Each observation object stores the structure ID, signed 64-bit seed, zero-based
ordinal, raw and relaxed coordinate triples flattened in atom order (Å),
and initial and final MMFF94 energies (kcal/mol). Preserve seeds as integers.
Hydrogens follow the heavy atoms in the synthetic SMILES panel in the test.
The population run appends arrays of seed, basin number and flattened coordinates
for first returns, then a single histogram. Stress and holdout emit only observation objects.

## Independent checks and controls

Each stream starts from a fresh SMILES parse and generator with a nonzero seed,
no fragment cache and no rigid-fragment optimization. The main panel uses
`STRATEGY_LIKELY_RANDOM`, at most 400 torsion sets and the database torsion
option. Inspect the first six frames or stop at exhaustion. Require at least
two frames, matching generator counts, explicit atom counts from valence and
unchanged graph ID through copying and relaxation. ID codes check internal
consistency. Independent geometry checks run on both coordinate sets.

* For these neutral C/H/N/O structures, require bonded H distances in
  (0.8, 1.25) Å, other bonds in (1.1, 1.75) Å, and nonbonded distances
  above 1.05 Å with H or 1.9 Å otherwise. These broad covalent ranges
  and collapse alarms cannot detect every strain or steric contact.
  Moving a carbon toward another substituent while preserving its bond
  length must trip the nonbonded check.
* For 2-butanol the oriented volume determinant uses vectors from the
  central H to methyl C, O and ethyl C in traversal order. The SMILES
  `@` case must exceed 0.6 Å³, and `@@` must be below −0.6 Å³. This
  small floor excludes near-planar collapse. Reflection must fail the
  original label, match the opposite label and graph, and conserve
  total intramolecular energy within 1e−8 kcal/mol.
* In pent-2-ene, project both substituent directions perpendicular to
  the double bond. Require their normalized dot product above 0.9 for Z
  and below −0.9 for E (within about 26° of ideal geometry). A swapped
  label must fail.
* Apply MMFF94 `minimise(1000, 1e-5, 1e-8)` to a separate molecule. Require
  successful termination, finite energies, no increase beyond 1e−8 kcal/mol
  and an unchanged source coordinate array. This tests local descent.
* For butane, require cos(3φ) < 0 from projected carbon directions using
  the triple-angle identity. This admits a ±30° window around staggered
  torsions. Negative cos(φ) identifies anti, and a scalar triple product
  distinguishes the two gauche directions. Ideal tetrahedral coordinates
  with a central bond along +x test the labels at 180°, +60° and −60°
  and rejection at 0°. Require all three staggered states once per
  main stream and unchanged basin after relaxation. Expect less methyl
  crowding and lower energy for anti, and mirror-related gauche energies
  equal within 0.001 kcal/mol, a numerical allowance well below chemical
  energy differences. An inverted ranking must fail.
* For cyclododecane, replay the first four seed-53 frames exactly and
  require over 0.1 Å spread in the 0–6 transannular distance. This catches
  a repeated rigid pose. It cannot count symmetry-distinct minima.

## Sampling design

The population run uses seeds 7, 53 and 212 on each of eleven structures.
The short JUnit panel uses seed 7. Separately, draw 1,024 distinct nonzero
seeds from `SplittableRandom(20261220L)` and classify **only the first returned**
butane frame from a fresh `STRATEGY_PURE_RANDOM` generator for each. Check
distances and staggered geometry before counting. For an ideal uniform
selection with equal survival of all three basins the target is 1/3 each.
This is an algorithmic balance check. Collision filtering could change that
distribution, and equilibrium weights are outside its scope.

Under independent seed draws the simultaneous 99% Hoeffding radius for three
bin fractions is `sqrt(log(6/0.01)/(2*1024))` ≈ 0.05589 by a union bound.
Require each entire interval strictly within 1/3 ± 0.125. This screens for
gross distortion such as a basin receiving half of draws. A balanced
histogram passes while 512/256/256 and one missing draw fail. The bound
on the probability of rejecting ideal balance is
`6 exp(-2*1024*(0.125-radius)^2)` ≈ 0.00034.

The stress run uses 64 additional distinct seeds from
`SplittableRandom(20261222L)`, shared across both alcohols, both alkenes and
the macrocycle. The trial per structure is the entire capped stream, with
any failed check counted as a failure. With zero failing streams, a one-sided
simultaneous 95% binomial upper bound per structure is
`1-(0.05/5)^(1/64)` ≈ 6.94%. The factor five allows dependence between
structures. Frames within a stream and exact replays do not increase the
trial count. The statistical statements model pseudorandom seeds as independent
draws. They concern separate families and cannot certify unseen compounds,
rare failures, exhaustive enumeration or absolute conformer populations.

The holdout run uses the same procedure with 64 fresh seeds from
`SplittableRandom(20261223L)` on the alcohol pair only. The corresponding
simultaneous 95% upper bound for this separate two-structure family at zero
failures is `1-(0.05/2)^(1/64)` ≈ 5.60%.

## Observations on OpenJDK 21.0.10, Linux

The focused Maven runs passed all five tests. The seed-7 panel contained
46 frames. Fresh JVM replays produced identical bytes within each protocol.

| Protocol | Observations per execution | SHA-256 of local JSONL |
|---|---|---|
| population | 138 generated and relaxed frames across 33 streams, 1,024 first returns, one histogram | `3db7a7c54adc428d033deba1bc127034626d5d19a7e725190c8641e5a26398d0` |
| stress | 1,600 generated and relaxed frames across 320 streams | `103d45998ce76f8817d22faecbf75e4b773392f59106f4fc8773e6bd596dca0d` |
| holdout | 448 generated and relaxed frames across 128 streams | `0ef11d1ba3dbd1926a13d4da524a41710ae9d5689d726ad475840a624fac6f52` |

The butane histogram was 349 anti, 355 and 320 gauche. After minimization
the main butane energies rounded to −5.0760 and −4.2938 kcal/mol for anti
and either gauche. No stress or holdout stream failed. Each alkene and cyclododecane
reached the six-frame cap on all 64 seeds. The two alcohols returned
256 and 192 frames respectively.

### Why the alcohol counts differ from the number of basins

The `@` alcohol consistently returned four frames and `@@` returned three.
Both covered the three staggered arrangements after minimization. Viewed
down C1–C3, the terminal methyl can be opposite the methyl, O or H at
the stereocentre. Projected cosines below −0.8 indicate opposite and
positive values indicate gauche. Two gauche heavy substituents imply H
opposite. The suite checks coverage of these three arrangements for each
stream and rejects a missing arrangement. This extra diagnostic was added
after observing the count difference, then rerun on the same seeds.
The holdout seeds were drawn separately after fixing this check.
All 128 fresh streams covered the three arrangements.

At seed 7 two distinct `@` frames converged to the same heavy-atom
geometry and energy within numerical tolerance. The methyl-to-methyl
distance changed from 3.0630 and 3.4526 Å to 3.1225 Å in both. In all
64 stress streams at least one such pair was found for `@`. For 60 of
64 seeds each relaxed frame had a match for the other enantiomer in
both directions. Here a match requires all ten heavy-atom pair distances
within 0.001 Å and energy within 0.001 kcal/mol. This ignores multiplicity
and hydrogen placement. Different searches can land in different local
minima. Exact reflection of a given geometry is the energy symmetry
tested above. Equal search counts or equal minimum sets are stronger
assumptions with no such guarantee.

Reproduce the descriptive stress counts with the following independent
calculation on local output.

```python
import collections, itertools, json, math
pairs = collections.defaultdict(lambda: collections.defaultdict(list))
with open("reports/local/stress-1.jsonl") as raw:
    for f in map(json.loads, raw):
        if f["id"].startswith("alcohol"):
            pts = [f["relaxed"][i:i+3] for i in range(0, 15, 3)]
            ds = [math.dist(p, q) for p, q in itertools.combinations(pts, 2)]
            pairs[f["seed"]][f["id"]].append([f["finalEnergy"]] + ds)

def match(a, b):
    return all(abs(x-y) < 0.001 for x, y in zip(a, b, strict=True))

duplicates = comparable = 0
for group in pairs.values():
    a, b = group["alcohol-a"], group["alcohol-b"]
    duplicates += any(match(i, j) for i, j in itertools.combinations(a, 2))
    comparable += all(any(match(i, j) for j in y)
                      for x, y in ((a, b), (b, a)) for i in x)
print(len(pairs), duplicates, comparable)
```
