"""Check OCL SVD factors and basis solves against independent matrix identities."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile

import numpy as np


def matrices():
    for m, n, lo, hi in [(2, 2, -5, 5), (3, 3, -1, 1), (4, 3, -1, 1), (4, 4, 0, 1)]:
        radix = hi - lo + 1
        count = radix ** (m * n)
        indices = np.arange(count)
        entries = np.empty((count, m * n))
        for k in reversed(range(m * n)):
            indices, digit = np.divmod(indices, radix)
            entries[:, k] = digit + lo
        yield "exhaustive", entries.reshape(count, m, n)

    rng = np.random.default_rng(20261229)
    q = 2000
    for m, n in [(5, 3), (6, 6), (10, 7), (16, 10)]:
        dense = rng.normal(size=(q, m, n))
        yield "dense", dense
        zeros = dense.copy()
        zeros[np.arange(q), :, np.arange(q) % n] = 0
        yield "zeroColumn", zeros
        left = rng.integers(-4, 5, size=(q, m, n - 2))
        right = rng.integers(-4, 5, size=(q, n - 2, n))
        yield "lowRank", (left @ right).astype(float)

    scales = 2.0 ** np.arange(-400, 401, 10)
    for matrix in [
        [[0, 3], [0, 4]], [[0, -3], [0, 4], [0, 12]],
        [[1, 2, 3], [2, 4, 6], [3, 6, 9]], [[0, 1, 2], [0, 3, -1], [0, 0, 4]],
        [[6, 7], [2, 4]], [[0, 0], [0, 0]],
    ]:
        yield "scaled", scales[:, None, None] * matrix

    rng = np.random.default_rng(63319)
    q = 6000
    for m, n in [(3, 3), (4, 4), (5, 3), (5, 5), (7, 6), (9, 7), (10, 9)]:
        for rank in [1, 2, n - 1]:
            left = rng.integers(-2, 3, size=(q, m, rank))
            right = rng.integers(-2, 3, size=(q, rank, n))
            product = left @ right
            product[:q // 2, :, 0] = 0
            yield "products", product.astype(float)
        for values in [rng.integers(-1, 2, size=(q, m, n)), rng.normal(size=(q, m, n))]:
            values[:, :, 0] = 0
            values[:, :, 1] = values[:, :, 2]
            yield "duplicates", values.astype(float)


    rng = np.random.default_rng(337019)
    q = 12000
    for m, n in [(3, 3), (5, 3), (5, 5), (7, 6), (10, 7), (16, 4)]:
        u = rng.integers(-5, 6, (q, m)).astype(float)
        u[:, 0] = rng.integers(1, 6, q)
        v = rng.integers(-3, 4, (q, n)).astype(float)
        v[:, 0] = 0
        v[:, 1] = rng.integers(1, 4, q)
        u[:q // 2] *= 2.0 ** rng.integers(-12, 13, (q // 2, m))
        v[::2] *= 2.0 ** rng.integers(-12, 13, (q // 2, n))
        yield "outer", u[:, :, None] * v[:, None, :]


def assess(a, packed, reference, inverse):
    count, m, n = a.shape
    if packed.shape != (count, n * (1 + 3 * m + n)) or not np.isfinite(packed).all():
        raise ValueError("invalid SVD capture")
    s = packed[:, :n]
    offset = n + m * n
    u = packed[:, n:offset].reshape(count, m, n)
    v = packed[:, offset:offset+n*n].reshape(count, n, n)
    solutions = packed[:, offset+n*n:].reshape(count, 2, m, n).transpose(0, 1, 3, 2)
    scale = np.max(abs(a), axis=(1, 2))
    scale[scale == 0] = 1
    reconstructed = (u * s[:, None, :]) @ v.transpose(0, 2, 1)
    residual = np.max(abs(reconstructed - a), axis=(1, 2)) / scale
    values = np.max(abs(reference - np.sort(s)[:, ::-1]), axis=1) / scale

    def orthogonal(factors):
        gram = factors.transpose(0, 2, 1) @ factors
        return np.max(abs(gram - np.eye(n)), axis=(1, 2)) <= 1e-11

    # Directly squaring a raw inverse can overflow for the smallest scaled matrices.
    def norm(matrix):
        return np.hypot.reduce(matrix.reshape(*matrix.shape[:-2], -1), axis=-1)

    denom = norm(inverse)
    denom[denom == 0] = 1
    error = norm(solutions - inverse[:, None]) / denom[:, None]
    return {
        "decomposition": ((residual <= 1e-11) & (values <= 1e-11) & (s.min(axis=1) >= 0)
                          & orthogonal(u) & orthogonal(v)),
        "raw": error[:, 0] < 1e-10,
        "cutoff": error[:, 1] < 1e-10,
    }


def compare(a, before, after, outer=False):
    _, m, n = a.shape
    if outer:
        # A = u v^T has one singular value ||A||F and inverse A^T / ||A||F².
        square = np.square(a).sum(axis=(1, 2))
        reference = np.zeros((len(a), n))
        reference[:, 0] = np.sqrt(square)
        inverse = a.transpose(0, 2, 1) / square[:, None, None]
    else:
        reference = np.linalg.svd(a, compute_uv=False)
        inverse = np.linalg.pinv(a, rcond=max(m, n) * np.finfo(float).eps)
    old, new = (assess(a, data, reference, inverse) for data in (before, after))
    full = reference[:, -1] > 1e-10 * np.max(abs(a), axis=(1, 2))
    changed = (before.view(">u8") != after.view(">u8")).any(axis=1)
    out = {"count": len(a), "full": int(full.sum()), "fullChanged": int((full & changed).sum())}
    for key, passed in old.items():
        out[key + "BeforeFailures"] = int((~passed).sum())
        out[key + "AfterFailures"] = int((~new[key]).sum())
        out[key + "Regressions"] = int((passed & ~new[key]).sum())
    return out


def summarize(old, new):
    groups = {}
    total = Counter()
    for name, batch in matrices():
        for start in range(0, len(batch), 10000):
            a = batch[start:start + 10000]
            count, m, n = a.shape
            width = n * (1 + 3 * m + n)
            records = [np.fromfile(f, dtype=">f8", count=count * width).reshape(count, width)
                       for f in (old, new)]
            result = compare(a, *records, outer=name == "outer")
            groups.setdefault(name, Counter()).update(result)
            total.update(result)
    if old.read(1) or new.read(1):
        raise ValueError("unexpected trailing records")
    return {"groups": groups, "total": total}


def digest(path):
    with path.open("rb") as stream:
        state = sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            state.update(block)
        return state.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    probe = Path(__file__).resolve().parents[1] / "validation/differential/SvdPanel.java"
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        source, before, after = (folder / name for name in ("matrices", "before", "after"))
        with source.open("wb") as stream:
            for _, a in matrices():
                stream.write(struct.pack(">iii", *a.shape))
                a.astype(">f8").tofile(stream)
            stream.write(struct.pack(">i", -1))
        subprocess.run(["javac", "-proc:none", "-cp", args.parent, "-d", folder, probe], check=True)
        for jar, dest in ((args.parent, before), (args.candidate, after)):
            subprocess.run(["java", "-Xmx256m", "-ea", "-cp", os.pathsep.join((str(folder), str(jar))),
                            "SvdPanel", source, dest], check=True)
        with before.open("rb") as old, after.open("rb") as new:
            report = summarize(old, new)
        report.update(numpy=np.__version__, input=digest(source), parent=digest(args.parent),
                      candidate=digest(args.candidate), before=digest(before), after=digest(after))
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    totals = report["total"]
    print(totals)
    if any(totals[k] for k in ["decompositionAfterFailures", "cutoffAfterFailures",
                               "rawRegressions", "fullChanged"]):
        raise SystemExit("SVD regression or incomplete correction")


if __name__ == "__main__":
    main()
