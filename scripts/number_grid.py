"""Read signed numeric arrays independently from the packed descriptor alphabet."""

from collections import Counter
from hashlib import sha256
import json, math, struct, sys
from pathlib import Path

LETTERS = "0123456789@ABCDEFGHIJKLMNOPQRSTUVWXYZ_abcdefghijklmnopqrstuvwxyz"
BITS = {c: f"{i:06b}" for i, c in enumerate(LETTERS)}
for bit, alphabet in [("0", "!#$%&()*+,-./"), ("1", ":;<=>?[]^{|}~")]:
    BITS.update({c: bit * (6 * i) for i, c in enumerate(alphabet, 2)})


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def double(word):
    return struct.unpack(">d", word.to_bytes(8, "big"))[0]


def read(text, n, width, floating):
    size = (168 if floating else 72) + n * width
    count = 1 + size // 32
    bits = "".join(BITS[c] for c in text)
    require(len(bits) == 6 * ((count * 32 + 5) // 6) and "1" not in bits[count * 32 :], "padding")
    packed = int.from_bytes(
        b"".join(int(bits[i : i + 32], 2).to_bytes(4, "little") for i in range(0, count * 32, 32)),
        "little",
    )
    require(
        packed & 255 == width and (packed >> 8) & 0xFFFFFFFF == n and packed >> size == 0, "header"
    )
    if floating:
        origin = double((packed >> 40) & ((1 << 64) - 1))
        span = double((packed >> 104) & ((1 << 64) - 1))
    else:
        origin = ((packed >> 40) + (1 << 31)) % (1 << 32) - (1 << 31)
        span = 1
    # Work in 32-bit words to avoid repeatedly shifting an entire long record.
    raw = packed.to_bytes(count * 4, "little")
    mask = (1 << width) - 1
    values = []
    codes = []
    for i in range(n):
        offset = (168 if floating else 72) + i * width
        p = offset // 8
        value = (int.from_bytes(raw[p : p + 9], "little") >> (offset % 8)) & mask
        if width == 64 and value >= 1 << 63:
            value -= 1 << 64
        codes.append(value)
        values.append(origin + (value / (1 << width) * span if floating else value))
    return origin, span, values, codes


def parse(text):
    return [double(int(x, 16)) for x in text.split(",")]


def compare(before, after):
    counts = Counter()
    first = {}
    with before.open() as a, after.open() as b:
        for left, right in zip(a, b, strict=True):
            x, y = [r.rstrip("\n").split("\t") for r in (left, right)]
            require(len(x) == len(y) == 5 and x[:3] == y[:3], "inputs")
            kind, bits, data = x[:3]
            width = int(bits)
            counts[kind] += 1
            if x == y:
                counts[kind + "Unchanged"] += 1
            if kind == "I":
                v = list(map(int, data.split(",")))
                require(width == (max(v) - min(v)).bit_length(), "integer width")
                require(
                    v == list(map(int, y[4].split(","))) == read(y[3], len(v), width, False)[2],
                    "integer values",
                )
                if x != y:
                    require(
                        width == 32 and x[3:] == ["ERROR:IllegalArgumentException", "-"],
                        "integer change",
                    )
                continue
            require(kind in ("F", "D") and 1 <= width <= 64, "type")
            v = parse(data)
            for role, row in zip(("before", "after"), (x, y)):
                base, span, unpacked, codes = read(row[3], len(v), width, True)
                values = parse(row[4])
                require(values == unpacked, "independent decoding")
                low, high = min(v), max(v)
                bound = math.ldexp((high - low) * 1.000002, -width) + 4 * math.ulp(
                    max(abs(low), abs(high))
                )
                error = max(abs(a - b) for a, b in zip(values, v, strict=True))
                if error > bound:
                    key = role + kind + ("FullWidth" if width == 64 else "Narrow")
                    counts[key] += 1
                    first.setdefault(key, [width, low, high, error, bound])
                if role == "after" and high > low:
                    require(codes[-1] > codes[0], "lost endpoint order")
                    if width < 64 and (high - base) / span >= 1:
                        require(codes[-1] == (1 << width) - 1, "top bin")
                        counts["roundedMaximum"] += 1
                    if width == 64:
                        if math.nextafter(low, high) == high:
                            require(base in (low, high) and values == v, "adjacent doubles")
                            require(codes[0] == 0 if base == low else codes[-1] == 0, "midpoint")
                            counts["adjacentExact"] += 1
                        else:
                            require(codes[0] < 0 < codes[-1], "signed endpoints")
                if width < 64 and x != y and role == "before":
                    require(span > 0 and (high - base) / span >= 1, "changed ordinary encoding")
    require(sum(counts[k] for k in ("I", "D", "F")) == 4524, "inventory")
    return dict(
        counts=counts,
        first=first,
        digests=[sha256(p.read_bytes()).hexdigest() for p in (before, after, Path(__file__))],
    )


if __name__ == "__main__":
    result = compare(*map(Path, sys.argv[1:]))
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
    if any(k.startswith("after") for k in result["first"]):
        sys.exit(1)
