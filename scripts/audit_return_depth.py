"""Remeasure the saved development run from planes and oriented angles."""

from collections import Counter
import hashlib
from itertools import combinations
import math

import return_depth as protocol
from common import dump, local, read, require, sha

# Independent path maps in paired order.
PAIRS = (("CCCCC", "C(CCC)C"), ("CCCCCl", "ClCCCC"))
PATHS = ((0,1,2,3,4), (4,0,1,2,3), (0,1,2,3,4), (4,3,2,1,0))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def dot(u, v):
    return sum(a*b for a, b in zip(u, v, strict=True))


def direction(p, q):
    edge = tuple(b-a for a, b in zip(p, q, strict=True))
    length = math.hypot(*edge)
    require(.5 < length < 2.5, "implausible CC or CCl distance")
    return tuple(x/length for x in edge)


def angle(first, axis, last):
    u, v = cross(first, axis), cross(axis, last)
    require(min(math.hypot(*u), math.hypot(*v)) > 1e-8, "undefined plane")
    radians = math.atan2(dot(cross(u,v), axis), dot(u,v))
    # An ambiguous boundary requires examination instead of arbitrary reassignment.
    require(abs(abs(radians)-2*math.pi/3) > 1e-10 and abs(radians) > 1e-10,
            "ambiguous angular boundary")
    if abs(radians) > 2*math.pi/3:
        return 0
    return 1 if radians > 0 else 2


def pose(words, path, chlorine):
    require(len(words)==30, "frame dimensions")
    points = []
    for j, i in enumerate(path):
        a = 4*i
        require(int(words[a]) == (17 if j==4 and chlorine else 6), "element")
        points.append(tuple(float(x) for x in words[a+1:a+4]))
    actual = [int(t) for t in words[20:]]
    edges = {tuple(sorted((a,b))) for a,b in zip(path,path[1:])}
    require(actual == [int(p in edges) for p in combinations(range(5),2)], "bonds")
    vectors = [direction(p,q) for p,q in zip(points,points[1:])]
    return 3*angle(*vectors[:3]) + angle(*vectors[1:])


def block(lines, seed):
    for mode in (2,3):
        for group, names in enumerate(PAIRS):
            pair = []
            for side, name in enumerate(names):
                path = PATHS[2*group+side]
                values = []
                for slot in range(1,11):
                    fields = next(lines,"").split()
                    require(fields[:4] == [str(mode),str(slot),str(seed),name], "record key")
                    if fields[4:]==["exhausted"]:
                        require(slot != 1, "missing initial frame")
                        state = 9
                    else:
                        require(not values or values[-1]!=9, "post-exhaustion pose")
                        state = pose(fields[4:],path,group==1)
                    values.append(state)
                pair.append(values)
            yield mode, group, pair


def recount(lines):
    bins, different = Counter(), Counter()
    for index in range(12288):
        key = ("ocl-return-depth-v1/%d" % index).encode("ascii")
        seed = int(hashlib.sha256(key).hexdigest()[:12],16)
        for m, g, (left,right) in block(lines,seed):
            different[m,g] += left != right
            for slot, states in enumerate(zip(left,right,strict=True),1):
                for side,state in enumerate(states):
                    bins[m,g,slot,state,side] += 1
    require(next(lines,None) is None, "extra row")
    return bins,different


def check(report, bins, different):
    n=12288
    radius=math.sqrt(2*math.log(80000)/n)
    require(report["blocks"]==n and report["slots"]==80*n, "schedule")
    require(report["margin"]==.1 and report["radius"]==radius, "bounds")
    require(report["powerAtZero"]==1-800*math.exp(-n*(.1-radius)**2/2), "power")
    require(report["boundaryTies"]==0, "ties require manual review")
    cells=iter(report["comparisons"])
    groups=iter(report["groups"])
    missing=0
    passed=True
    for m in (2,3):
        for g,names in enumerate(PAIRS):
            total=different[m,g]
            expected = dict(mode=m, names=list(names), discordant=total)
            require(dump(next(groups, None)) == dump(expected), "group")
            last=[0,0]
            for slot in range(1,11):
                distance=0
                for state in range(10):
                    counts=[bins[m,g,slot,state,i] for i in range(2)]
                    delta=counts[0]-counts[1]
                    distance+=abs(delta)
                    accept=abs(delta)<=702
                    passed &= accept
                    expected = dict(mode=m, names=list(names), slot=slot, state=state,
                                    counts=counts, effect=delta/n, inside=accept)
                    require(dump(next(cells, None)) == dump(expected), "cell")
                require(distance<=2*total, "traversal difference")
                for i in range(2):
                    require(sum(bins[m,g,slot,s,i] for s in range(10))==n,"mass")
                    exits=bins[m,g,slot,9,i]
                    require(last[i]<=exits and (slot>1 or exits==0),"resumed stream")
                    last[i]=exits
                    missing+=exits
    require(not list(cells) and not list(groups),"extra comparisons")
    require(report["exhausted"]==missing and report["frames"]==80*n-missing,"sample size")
    require(report["equivalent"] is passed,"decision")


def main():
    before=protocol.binding()
    report=read(local/"return-depth.json")
    require(all(report[k]==v for k,v in before.items()),"source binding")
    raw=local/"return-depth-1.txt"
    require(report["raw"]==sha(raw)==sha(local/"return-depth-2.txt"), "raw identity")
    with raw.open() as data:
        check(report,*recount(data))
    require(report["raw"]==sha(raw) and before==protocol.binding(),"changed files")
    print("Recounted 400 comparisons and all ordered return slots")


if __name__=="__main__":
    main()
