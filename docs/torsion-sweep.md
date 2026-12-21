# Whole-molecule check for force-004

[TorsionSweep.java](../validation/force/TorsionSweep.java) measures how
the [near-planar derivative correction](torsion-parameters.md) affects
MMFF minimization. These are local observations for review. They do
not establish accepted reference values, global minima or port parity.

## Run the diagnostic

Use JDK 21 from the repository root with the JAR built by
`python3 scripts/project.py test-java`, or set `JAR` to a supplied
OpenChemLib JAR. The diagnostic needs no JUnit or external data files.

```bash
set -eu
JAR=${JAR:-.cache/source/target/openchemlib-2026.12.1.jar}
mkdir -p .cache
work=$(mktemp -d .cache/torsion.XXXXXXXX)
javac -proc:none -Xlint:all -cp "$JAR" -d "$work" validation/force/TorsionSweep.java
java -ea -Xmx512m -cp "$work:$JAR" TorsionSweep --control --tsv "$work/base.tsv"
```

Omit both flags for the summary alone. The optional TSV must be a new
file. With `--control`, each minimization is repeated on a fresh copy
without the observer or endpoint diagnostics. A differing status, final
energy or coordinate fails the run. Nonfinite endpoint data, a missing
conformer or an unsuccessful minimization also fail the diagnostic.

For the comparison use the pinned source at
`8b796f0e9e24d0e216baf42419806ed62f863ccf` and its matching JAR.
Compile only the altered class in a temporary directory. Keep the
pinned checkout and packaged JAR untouched.

```bash
mkdir "$work/patch"
python3 - "$work" <<'PY'
import sys
from pathlib import Path
src = Path("upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/TorsionAngle.java").read_text()
old = """        double sinTerm = -dE_dPhi * (Math.abs(sinPhi) < 0.00001
                ? (1.0 / cosPhi) : (1.0 / sinPhi));"""
new = """        double sinTerm = Math.abs(sinPhi) < 0.00001
                ? 0.5 * (v1 - 4.0 * v2 * cosPhi + v3 * (12.0 * cosPhi * cosPhi - 3.0))
                : -dE_dPhi * (1.0 / sinPhi);"""
if src.count(old) != 1:
    raise ValueError("Expected the pinned small-sine branch exactly once")
Path(sys.argv[1], "TorsionAngle.java").write_text(src.replace(old, new))
PY
javac --release 8 -cp "$JAR" -d "$work/patch" "$work/TorsionAngle.java"
java -ea -Xmx512m -cp "$work/patch:$work:$JAR" TorsionSweep --control --tsv "$work/fix.tsv"
```

## Inputs and measurements

In source order, generate one conformer per synthetic SMILES and seed
(7, 42, 53) with ConformerGenerator(seed, null, false). For each of the
20 molecules run MMFF94, MMFF94s and MMFF94s+ on fresh copies with atom
zero shifted along z by 0, 0.000005 or 0.15 Å. This gives 540 paired
starts. Use all default terms, no restraints and minimise(500, 1e−4, 1e−6).

The last term contributes zero energy and copies the raw gradient before
optimizer scaling. At each endpoint compare all Cartesian derivatives to
centered energy differences with step 1e−5 Å. Report the largest absolute
error and count cases exceeding 1e−6 kcal/(mol Å) in any component.
This threshold describes the discrepancy distribution. The finite
difference has both truncation and roundoff error. Count gradient calls
only during minimization. A two-pass case has at least one call with a
signed component above 10 after the initial factor of 0.1.

Each headerless TSV row begins with a case key (SMILES, seed, variant,
z shift separated by spaces), followed by the initial state, status,
optimizer gradient calls, two-pass calls and final state. A state contains
energy, positions in getState order, raw gradient, scaled gradient and
maximum derivative error. Arrays use JSON-compatible decimal notation.

## Compare geometry

Use Python 3.10 or newer with NumPy for this optional comparison. Require matching
keys and starting states. Align all atoms with equal weights and a
proper rotation after centering. Atom order is fixed, including H.
The largest pairwise distance change provides a second check independent
of the rotation.

```bash
python3 - "$work" <<'PY'
import json, sys
from pathlib import Path
import numpy as np

def rows(name):
    for line in Path(sys.argv[1], name + ".tsv").read_text().splitlines():
        key, *fields = line.split("\t")
        yield (key, *map(json.loads, fields))

records = []
for a, b in zip(rows("base"), rows("fix"), strict=True):
    if a[:3] != b[:3] or a[6] != 0 or b[6] != 0:
        raise ValueError(a[0])
    x, y = (np.array(row[10]).reshape(-1, 3) for row in (a, b))
    raw = np.max(abs(x - y))
    x, y = x - x.mean(axis=0), y - y.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
    rmsd = 0.0 if raw == 0 else np.sqrt(np.mean(np.sum((x @ r - y)**2, axis=1)))
    dx, dy = (np.linalg.norm(p[:, None] - p, axis=-1) for p in (x, y))
    records.append((a[0], b[9] - a[9], raw, rmsd, np.max(abs(dx - dy)), b[7] - a[7]))
if len(records) != 540 or len({row[0] for row in records}) != 540:
    raise ValueError("Incomplete or duplicated sweep")
for i, label in enumerate(["energy", "coordinate", "RMSD", "distance", "calls"], 1):
    peak = max(records, key=lambda row: abs(row[i]))
    if label in ("energy", "coordinate", "calls"):
        print(label, "changed", sum(int(row[i] != 0) for row in records))
    print(label, "max abs", abs(peak[i]), "at", peak[0])
PY
```

## Observations on OpenJDK 21.0.10

Both builds reported success on all 540 starts. All final energies were
at or below their initial values. The plain controls agreed exactly.

| Measurement | Pin | With force-004 |
|---|---:|---:|
| Cartesian components checked per endpoint | 19,197 | 19,197 |
| Maximum initial derivative error | 9.93639e−4 | 1.89899e−7 |
| Initial cases above threshold | 75 | 0 |
| Maximum final derivative error | 9.10239e−4 | 1.83472e−7 |
| Final cases above threshold | 254 | 0 |
| Largest absolute final raw gradient component | 0.001644 | 0.001798 |
| Optimizer gradient calls | 28,626 | 28,715 |
| Cases reaching two-pass scaling | 432 | 432 |

Gradient call counts changed in 106 cases. Final energies changed in
334 cases, by at most 5.183e−7 kcal/mol. The largest raw coordinate
difference was 0.4191 Å. The largest aligned RMSD was 0.0004814 Å
and the largest pairwise distance change was 0.0005857 Å. The latter
two maxima occurred for cyclopropylbenzene, seed 7, shift 0.15 Å in
MMFF94 and MMFF94s. More accurate derivatives need not leave an
individual optimizer path unchanged or produce smaller final gradients.
Large systems and constrained minimizations remain untested here.

For the SHA-256 digests concatenate big-endian binary64 values in case
order without framing. The start digest covers initial coordinates only.
The full stream contains initial energy, coordinates and raw gradient,
a signed big-endian 32-bit status, then final energy, coordinates and
raw gradient. The hashes identify these observations for reproduction.

| Stream | SHA-256 |
|---|---|
| Starts on both builds | `48592becf80ef7a4fce68f184016f0da2750ba912812ee0927ab18cb1b4bc165` |
| Pin | `defc3615697dbc22039747e16e523b0280584248ed4cd6469eee5203372c4c7e` |
| With force-004 | `ecee1868957ce5eddb5b0c97484f1ca1f6d42e3461033c39e08006bac1225560` |

The same streams were obtained on a repeat and at upstream 8172df5a.
Applying the separate [force-003 scaling correction](scale-gradient-audit.md)
to each build also preserved its stream in these cases. This check does
not cover the loose stopping tolerances that expose force-003.
