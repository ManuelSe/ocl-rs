"""Exact configuration classes on symmetric and asymmetric carbon backbones."""

import argparse
from itertools import product
from common import local, jar, require, run, sha, write
from ring_corpus import binding, probe, register

halogens = ("F", "Cl", "Br")


def specimens(n):
    for sites in product(range(6), repeat=n):
        s = (
            "C"
            + "".join(
                "[C" + "@" * (1 + i % 2) + "H](" + halogens[i // 2] + ")" for i in sites
            )
            + "C"
        )
        yield sites, s


def mirror(sites):
    return tuple(i ^ 1 for i in sites)


def orbit(sites):
    # Chain reversal interchanges incoming and outgoing neighbours at every site.
    return min(sites, mirror(sites[::-1]))


def graph(sites):
    atoms = "C30" + "".join("C10" + halogens[i // 2] + "00" for i in sites) + "C30"
    edges = ["0-1:0"]
    for i in range(1, len(sites) * 2, 2):
        edges.extend([f"{i}-{i+1}:0", f"{i}-{i+2}:0"])
    return atoms, ",".join(sorted(edges))


def controls():
    # @,@ is meso on the difluoro backbone. @,@@ and @@,@ form a mirror pair.
    a, b = {}, {}
    for sites, code in [
        ((0, 0), "meso"),
        ((0, 1), "left"),
        ((1, 0), "right"),
        ((0, 2), "mixed"),
    ]:
        register(a, b, orbit(sites), code)
    register(a, b, orbit((3, 1)), "mixed")
    rejected = 0
    for sites, code in [
        ((1, 1), "left"),  # single inversion lost
        ((1, 0), "left"),  # enantiomers collapsed
        ((3, 1), "other"),  # correct reversal split
        ((2, 0), "mixed"),  # reversed without marker inversion
    ]:
        try:
            register(a.copy(), b.copy(), orbit(sites), code)
        except ValueError:
            rejected += 1
        else:
            raise ValueError("accepted wrong stereo relation")
    return rejected


def bound():
    return dict(**binding(), stereo=sha(__file__))


def main(limit, rdkit):
    folder = local / f"stereo-chains-{limit}"
    folder.mkdir(exist_ok=True)
    summary = folder / "summary.json"
    summary.unlink(missing_ok=True)
    start = bound()
    rejected = controls()
    sizes = range(2, limit + 1, 2)
    raw = folder / "input.smi"
    with raw.open("w") as out:
        for n in sizes:
            for _, s in specimens(n):
                print(s, file=out)
    for name in ["first", "repeat"]:
        with raw.open() as src, (folder / (name + ".tsv")).open("w") as dst:
            run(
                "java",
                "-Xmx512m",
                "-cp",
                jar,
                probe,
                stdin=src,
                stdout=dst,
                timeout=300,
            )
    capture = sha(folder / "first.tsv")
    require(capture == sha(folder / "repeat.tsv"), "replay drift")
    if rdkit:
        from rdkit import Chem, rdBase

        require(rdBase.rdkitVersion == "2025.09.3", rdBase.rdkitVersion)
    totals = {}
    with (folder / "first.tsv").open() as rows:
        for n in sizes:
            codes, inverse, smiles, reverse = {}, {}, {}, {}
            for sites, s in specimens(n):
                key, atoms, edges, code = next(rows).rstrip("\n").split("\t")
                require(s == key and (atoms, edges) == graph(sites) and bool(code), s)
                label = orbit(sites)
                register(codes, inverse, label, code)
                if rdkit:
                    mol = Chem.MolFromSmiles(s)
                    require(mol is not None, s)
                    register(smiles, reverse, label, Chem.MolToSmiles(mol))
            fixed = 6 ** (n // 2)
            require(2 * len(codes) == 6**n + fixed, "incorrect class count")
            meso = sum(codes[orbit(mirror(k))] == v for k, v in codes.items())
            require(2 * meso == fixed, "incorrect meso count")
            totals[n] = dict(inputs=6**n, classes=len(codes), meso=meso)
            print(n, totals[n], flush=True)
        require(next(rows, None) is None, "extra rows")
    require(bound() == start, "changed inputs")
    write(
        summary,
        dict(
            **start,
            controls=rejected,
            inputs=sha(raw),
            capture=capture,
            bySize=totals,
            rdkit=rdBase.rdkitVersion if rdkit else None,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-sites", type=int, choices=[2, 4, 6], default=4)
    parser.add_argument("--rdkit", action="store_true")
    args = parser.parse_args()
    main(args.max_sites, args.rdkit)
