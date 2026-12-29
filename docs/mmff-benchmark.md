# Warm MMFF94 energy and gradient benchmark

Protocol v4 adds `mmffWater` to the four [domain benchmarks](domain-benchmarks.md).
The [plan](../benchmarks/domains.json) and [Java worker](../benchmarks/DomainBench.java)
reuse the v3 timing and environment controls. There are 30 JVMs across five
workloads, one or two workers and three forks. Use the historical driver at
the measurement commit for earlier protocols.

## Work per operation

Each worker owns one force field with default MMFF94 settings and a water
molecule ordered O, H, H. Tables are initialized once before creating the
workers. Ring helpers are prepared before construction to avoid the known
[input ordering issue](mmff-inputs.md). Preparation and table loading are
outside the timed loop. Each operation sets nine Cartesian coordinates in Å,
evaluates total energy, clears the accumulator, adds the optimizer gradient
and checks all ten results. A batch visits eight geometries in order 512
times per worker. A two-worker batch therefore has 8,192 operations.

This measures a small bonded system with checks included. There is no
minimization, solvent model or receptor. Torsions, nonbonded cutoffs,
parameter lookup and larger flexible systems need other workloads.

## Independent expectations

The [Python driver](../scripts/domain_bench.py) uses the pinned water
coefficients from `bond.csv`, `angle.csv` and `stbn.csv`. It evaluates the
[water formula](mmff-inputs.md) and its analytic derivatives without running
OCL. For unit vectors **a** and **b** along the two O–H bonds of lengths
r and s and included angle θ, the first hydrogen derivative is

```text
(∂E/∂r) a + (∂E/∂θ) (cos(θ) a − b) / (r sin(θ))
```

The second exchanges the two bonds. The oxygen derivative is the negative
sum of the two. The plan stores energy in units of 10⁻¹¹ kcal/mol followed
by nine derivatives in units of 10⁻⁸ kcal/mol/Å as integers to make the
ordered checksum unambiguous. The driver recomputes these integers before
timing and when checking a report.

The largest absolute derivative is 66.96 kcal/mol/Å. In this range
`ForceFieldMMFF94.updateGradient()` applies its initial factor 0.1 and
omits the second scaling step. The Java worker therefore multiplies the
accumulator by ten before comparison. Absolute errors must be below
10⁻¹⁰ kcal/mol and 10⁻⁶ kcal/mol/Å, respectively. This preserves the
[water order study](mmff-order-paths.md) bounds.

The [controls](../scripts/test_domain_bench.py) include 144 centered
differences at steps 10⁻⁵ and 10⁻⁶ Å. The maximum deviation from the
analytic derivative was 1.48 × 10⁻⁷ kcal/mol/Å or less. A translation
with cyclic axis rotation, exchange of the H atoms and inversion through
the origin preserve energy and transform the derivatives accordingly.
Replacing all water checksums with one wrong value fails verification even
when checksums agree between forks and the report digest is recomputed.

Five disposable plan edits stopped Java preflight. Adding 100 stored units
to the first energy or changing one reference O–H length from 0.969 to
0.970 Å failed the energy check. Adding 1,000 stored units to the final
derivative of geometry six failed the component check. Substituting row
five for four or row eight for seven in the coordinates preserved energy
but failed the gradient check.

To repeat the five Java controls without editing the checkout, run this
from the project root after setup. Each JVM must exit at the indicated
assertion before timing starts.

```sh
PYTHONPATH=scripts python3 - <<'PY'
from copy import deepcopy
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import os
import domain_bench as b

plan = b.workload()
with TemporaryDirectory() as tmp:
    cp = os.pathsep.join(map(str, [tmp, b.jar, b.GSON]))
    run(["javac", "-cp", cp, "-d", tmp, b.JAVA], check=True)
    path = Path(tmp) / "changed.json"
    for k, error in enumerate(["energy", "gradient", "gradient", "energy", "gradient"]):
        changed = deepcopy(plan)
        p, q = changed["waterAngstrom"], changed["waterExpected"]
        if k == 0:
            q[0][0] += 100
        elif k == 1:
            q[5][9] += 1000
        elif k == 2:
            p[3] = p[4]
        elif k == 3:
            p[1][3] = 0.970
        else:
            p[6] = p[7]
        b.write(path, changed)
        r = run(["java", *b.OPTIONS, "-cp", cp, "DomainBench", path, "mmffWater", "1"],
                text=True, capture_output=True, timeout=45)
        assert r.returncode and f"AssertionError: water {error}" in r.stderr, k
PY
```

## Reproduction

Use a prepared Linux checkout and JDK 21. Run the following commands, then
supply the printed report path to `python3 scripts/domain_bench.py --check`.

```sh
python3 scripts/project.py doctor
python3 scripts/project.py benchmark-java
python3 scripts/test_domain_bench.py
python3 scripts/test_record_bench.py
python3 scripts/domain_bench.py
```

## December 29 development run

All 30 processes at `4ecfb4e` completed in 116.6 seconds.
The report passed a separate replay. The domain tests passed 7/7 and
the record tests passed 4/4. The benzene pilot retained `gFp@DiTt@@@`
with a median 34.55 ms per 1,000 molecules over seven measured batches
after three warmups.

The initial one-minute load was 7.73 and the CPU governor was
powersave. Other tasks ran on the same host. The following rates and
median absolute deviations are operations per second. Latencies in
milliseconds are pooled across complete batches. The ratio compares
two workers to one. Variation flags use the [domain timing
rules](domain-benchmarks.md#timing-protocol). These shared-host results
support no scaling or release-performance claim.

| Work | Workers | Median | MAD | p50 / p95 / p99 ms | Peak KiB | Variable | Ratio |
| --- | ---: | ---: | ---: | --- | ---: | --- | ---: |
| carbonyl | 1 | 1,047,217 | 46,028 | 3.18 / 6.57 / 10.59 | 155,360 | yes | — |
| carbonyl | 2 | 1,934,771 | 3,684 | 4.52 / 7.92 / 10.90 | 155,976 | yes | 1.85× |
| ffp512 | 1 | 1,929 | 64 | 30.14 / 38.27 / 44.36 | 154,972 | yes | — |
| ffp512 | 2 | 4,230 | 557 | 26.75 / 42.75 / 93.59 | 155,552 | yes | 2.19× |
| mmffWater | 1 | 3,944,088 | 32,633 | 0.91 / 1.63 / 2.40 | 134,876 | yes | — |
| mmffWater | 2 | 6,696,527 | 598,883 | 1.10 / 3.21 / 6.42 | 152,460 | yes | 1.70× |
| rigidFit | 1 | 299,704 | 50,796 | 5.64 / 10.19 / 12.91 | 151,144 | yes | — |
| rigidFit | 2 | 482,488 | 27,400 | 5.88 / 12.39 / 16.96 | 151,108 | yes | 1.61× |
| stereo | 1 | 246,557 | 65,227 | 0.63 / 1.64 / 2.86 | 159,248 | yes | — |
| stereo | 2 | 634,605 | 51,639 | 0.65 / 1.55 / 2.21 | 159,120 | yes | 2.57× |

The raw local report payload has SHA-256
`78a4de00c4838949ddeeb287b6967b0ac38ee4f931d2c77ee98e2b111e763dc8`.
The eight ordered water expectations have SHA-256
`983bb2b5db20edb0ea3d73b46f00e52cf2022801dca92d4c421294870a29f951`.

The two-worker water rate varied from 2.98 to 7.30 million operations
per second. The slowest fork also had a late-to-early batch duration
ratio of 1.73. Its complete timing series is retained.

## Fixed-affinity repeat

The same 30-process protocol under `taskset -c 3,5` restricted JVMs to
two different physical cores on this host. No core was reserved exclusively
for the benchmark. Initial load was 15.78. The run took
129.9 seconds and its saved report passed replay.
All 30 ordered checksums matched the first run with identical workload,
sources, jar and JVM options.

| Work | Workers | Fork range, operations/s | Median | MAD | Batch p95 ms | Peak KiB | Variable |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| carbonyl | 1 | 797,312–950,988 | 875,452 | 75,536 | 7.06 | 155,236 | yes |
| carbonyl | 2 | 902,804–1,701,878 | 1,405,928 | 295,950 | 11.63 | 155,912 | yes |
| ffp512 | 1 | 1,561–2,528 | 2,424 | 104 | 44.10 | 154,956 | yes |
| ffp512 | 2 | 1,686–3,284 | 2,034 | 348 | 90.18 | 155,528 | yes |
| mmffWater | 1 | 2,281,579–3,840,500 | 2,848,391 | 566,812 | 2.03 | 134,840 | yes |
| mmffWater | 2 | 2,326,619–4,276,054 | 3,024,982 | 698,363 | 4.67 | 135,176 | yes |
| rigidFit | 1 | 200,779–272,254 | 219,325 | 18,546 | 11.21 | 151,936 | yes |
| rigidFit | 2 | 200,411–386,022 | 359,606 | 26,415 | 22.49 | 150,832 | yes |
| stereo | 1 | 151,543–269,894 | 204,413 | 52,870 | 2.24 | 158,144 | yes |
| stereo | 2 | 236,151–489,274 | 284,827 | 48,676 | 3.43 | 160,216 | yes |

The raw local repeat payload has SHA-256
`d64bc5b08bf0d3c60f3edbcae985a676d180f7176b0b7d0f4cbe27d492ebeb25`.

All five workloads still showed timing variation. Water's ratio of
two-worker to one-worker median throughput fell from 1.70 to 1.06.
Fingerprinting fell from 2.19 to 0.84, with a lower two-worker median
in the repeat. The different background load prevents attribution to
affinity alone. Repeat on idle hardware before making performance
comparisons.
