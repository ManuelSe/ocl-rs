"""Generate out-of-scope and racemate controls for UniformBoundary."""

from uniform_sweep import smiles, sequence, flip, orbit

for s in sequence():
    n = len(s)
    if n < 6 or n > 10 or (n > 6 and int(s[::-1], 2) not in (0, 1, 11, 25, 37, 52, 56, 31)):
        continue
    x = smiles(s)
    if n == 6 and s not in orbit(flip(s)):
        print("v2000", x)
    for key in ["frag", "esr", "or", "unknown"]:
        print(key, x)
    for key, modified in [
        ("salt", x + ".[Na+]"),
        ("double", x + "." + x),
        ("ethyl", x.replace("F", "CC")),
        ("rooted", x.replace("F", "Cl", 1)),
        ("labelled", x.replace("[C", "[13C", 1)),
        ("methoxy", x.replace("F", "OC")),
        ("partial", x.replace(x[1 : x.index("]") + 1], "C", 1)),
    ]:
        print(key, modified)
    if n % 2 == 0:
        print(
            "alternating",
            "".join(t + ("F" if i % 2 == 0 else "O") for i, t in enumerate(x.split("F")[:-1])),
        )
