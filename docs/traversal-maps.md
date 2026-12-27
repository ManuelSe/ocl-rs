# Comparing ring atom maps across traversals

The [substituted ring study](stereo-rings.md) predicts canonical identity
from cyclic words with no constitutional reflection symmetry. This
secondary check asks whether the original-to-canonical atom maps agree
across *different* inputs with the same identity. Matching IDCodes alone
would miss a permutation of two identical halogens.

For each IDCode take the first map as a coordinate system. Compose its
inverse with each later map. This gives an input-to-input permutation,
without using canonical atom numbers as a scientific expectation.
A cycle isomorphism is fixed by the images of two adjacent carbons.
Require consecutive steps of +1 or −1, each halogen to follow its own
carbon, and each local sign to reverse exactly for a backwards traversal.
The input uses alternating carbon and halogen indices. Correct the tags
at both ring closures before comparing signs.

## Expected multiplicity

A word of least rotational period p has p starting positions for each
direction. A reflection cannot identify them in this family. Each
identity must have exactly 2p distinct relative traversals, with offsets
taken modulo p. The check rejects a duplicate even if the row count
stays the same.

A proper period divides the ring size. Periods one and two would give a
constitutional reflection. Through eight sites only a three-site repeat
at six and a four-site repeat at eight are possible. Repeating the entire
signed word twice gives a bijection from the shorter classes. Thus eight
six-site classes have period three and 48 eight-site classes have period
four. Subtracting these from the [symmetry counts](stereo-rings.md) gives
2,396 and 85,608 full-period classes respectively.

## Replay

Run the eight-site capture first. Execute this Python 3.12 block with
assertions enabled from the repository root. The stored digest binds the
entire stream to the original graph and parity checks. The synthetic
controls cover rotation, reversal and a period-three symmetry. Five
damaged examples swap two halogens, exchange a carbon and a halogen,
omit sign inversion, rotate labels alone or reuse an offset.

```python
from collections import Counter
from pathlib import Path
import hashlib, json, re

capture = Path("reports/local/stereo-rings-8/first.tsv")
report = json.loads(Path("reports/stereo-rings-8.json").read_text())
with capture.open("rb") as f:
    assert hashlib.file_digest(f, "sha256").hexdigest() == report["capture"]

tags = re.compile(rb'(@@?)H\](1?)\((F|Cl|Br)\)')
def feature(key):
    return tuple((x, (tag == b"@@") ^ bool(end)) for tag,end,x in tags.findall(key))

def action(ref, current, word):
    inverse, base, period = ref
    n = len(base)
    assert len(word) == n and len(current) == 2*n
    first = inverse[current[0]] // 2
    delta = (inverse[current[2]] // 2 - first) % n
    assert delta in (1, n-1)
    reverse = delta != 1
    for i,(x,sign) in enumerate(word):
        j = (first + i*delta) % n
        assert inverse[current[2*i]] == 2*j and inverse[current[2*i+1]] == 2*j+1
        assert (x, sign ^ reverse) == base[j]
    return 1 << (first % period + int(reverse)*period)

def record(ref, current, word, mask):
    bit = action(ref,current,word)
    assert not mask & bit
    return mask | bit

base = feature(b"[C@@H]1(F)[C@H](Cl)[C@@H]1(Br)")
assert base == ((b"F",False),(b"Cl",False),(b"Br",False))
order = tuple(range(6))
ref = order,base,3
reverse = tuple((x,not s) for x,s in base[::-1])
assert action(ref,(4,5,2,3,0,1),reverse) == 32
assert action(ref,(2,3,4,5,0,1),base[1:]+base[:1]) == 2
repeated = tuple(range(12)),base*2,3
assert action(repeated,tuple(range(6,12))+order,base*2) == 1
for idx,word,mask in [
    ((0,3,2,1,4,5),base,0),
    ((1,0,2,3,4,5),base,0),
    ((4,5,2,3,0,1),base[::-1],0),
    (order,base[1:]+base[:1],0),
    (order,base,1),
]:
    try:
        record(ref,idx,word,mask)
    except AssertionError:
        continue
    raise ValueError("damaged control accepted")

seen = {}
masks = {}
with capture.open("rb") as f:
    for count,line in enumerate(f,1):
        key,_,_,_,code,mapping,*_ = line.split(b"\t")
        order = json.loads(mapping)
        word = feature(key)
        if code not in seen:
            n = len(word)
            assert sorted(order) == list(range(2*n))
            p = next(k for k in range(1,n+1) if word[k:]+word[:k] == word)
            seen[code] = (tuple(order.index(i) for i in range(2*n)),word,p)
            masks[code] = 0
        masks[code] = record(seen[code], order, word, masks[code])
for code,(_,word,p) in seen.items():
    assert masks[code] == (1 << (2*p))-1
actual = Counter((len(w),p) for _,w,p in seen.values())
assert count == 1612848 and len(seen) == 103476
assert actual == {(3,3):8, (4,4):48, (5,5):384, (6,3):8, (6,6):2396,
                  (7,7):14976, (8,4):48, (8,8):85608}
print(count, len(seen), sorted(actual.items()))
```

All 1,612,848 inputs in 103,476 classes passed, including the 56
short-period classes. The five damaged examples failed as required.
No condition requires equivalent atoms to keep arbitrary canonical
indices across symmetry-related inputs.

## Odd-chain control

Repeat the comparison with the [odd-chain capture](odd-chains.md).
A chain permits two traversals. Its terminal methyl carbons exchange
places, and each interior carbon moves with its attached halogen.
Reversing the entire flat array would incorrectly exchange each carbon
with a halogen. When the two arms at the central carbon are identical,
only the discarded center tag distinguishes the two input spellings.
In this case either the same map or the reversed map is acceptable.

All 143,190 pairs with a meaningful middle tag had reversed maps.
The 777 remaining pairs also used reversed maps on this pin. Preserve
that last observation separately from the allowed symmetry. The four
damaged controls keep the same order when reversal is required, reverse
all indices, repeat an index or exchange two halogens.

```python
from collections import Counter
from pathlib import Path
import hashlib, json, re

capture = Path("reports/local/stereo-odd-7/first.tsv")
report = json.loads(Path("reports/stereo-odd.json").read_text())
with capture.open("rb") as f:
    assert hashlib.file_digest(f, "sha256").hexdigest() == report["capture"]

def direction(a,b,redundant):
    n = len(a)
    assert n == len(b) and sorted(a) == sorted(b) == list(range(n))
    if a == b:
        assert redundant
        return "same"
    opposite = [a[-1]]
    for j in range(n-3,0,-2):
        opposite.extend(a[j:j+2])
    opposite.append(a[0])
    assert opposite == b
    return "reversed"

a = list(range(8))
assert direction(a,a,True) == "same"
assert direction(a,[7,5,6,3,4,1,2,0],False) == "reversed"
for bad in (a, a[::-1], [7,5,6,3,4,1,2,2], [7,5,6,3,2,1,4,0]):
    try:
        direction(a,bad,False)
    except AssertionError:
        continue
    raise ValueError("damaged map accepted")

tags = re.compile(rb'(@@?)H\]\((F|Cl|Br)\)')
pending = {}
done = set()
counts = Counter()
with capture.open("rb") as f:
    for count,line in enumerate(f,1):
        key,_,_,_,_,_,code,mapping,*_ = line.split(b"\t")
        word = [(x,tag==b"@@") for tag,x in tags.findall(key)]
        order = json.loads(mapping)
        assert code not in done and len(order) == 2*len(word)+2
        if code not in pending:
            pending[code] = word,order
            continue
        prev,a = pending.pop(code)
        assert word == [(x,not sign) for x,sign in reversed(prev)]
        center = len(word)//2
        redundant = word[:center] == prev[:center]
        counts[redundant,direction(a,order,redundant)] += 1
        done.add(code)
assert not pending and len(done) == 143967 and count == 287934
assert sum(v for (redundant,_),v in counts.items() if redundant) == 777
print(counts)
```
