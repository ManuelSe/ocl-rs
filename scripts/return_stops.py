"""Follow up early nulls without changing the prespecified development study."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

from common import Path, jar, local, require, run, sha, write
import return_depth as protocol

PROBE = Path("validation/ensembles/ReturnStopProbe.java")
ARCHIVE = Path("reports/return-depth.txt")
NAMES = ("CCCCC", "C(CCC)C", "CCCCCl", "ClCCCC")


def requests():
    schedule = []
    full = Counter()
    with ARCHIVE.open() as stream:
        for seed, line in zip(protocol.SEEDS, stream, strict=True):
            key, row = line.split()
            require(int(key) == seed and len(row) == 80, "state order")
            for j in range(8):
                mode, name = 2 + j // 4, NAMES[j % 4]
                seq = row[10*j:10*j+10].rstrip("9")
                require(7 <= len(seq) <= 9 and len(set(seq)) == len(seq), "unexpected return")
                if len(seq) == 9:
                    full[mode, name] += 1
                    if full[mode, name] > 16:
                        continue
                schedule.append((f"{seed} {mode} {name}", len(seq)))
    return schedule


def replay(schedule, workers):
    with TemporaryDirectory() as build:
        run("javac", "-proc:none", "-cp", jar, "-d", build, PROBE, timeout=60)

        def part(rows):
            payload = "".join(key + "\n" for key, _ in rows)
            return run("java", "-Xmx256m", "-XX:ActiveProcessorCount=1", "-cp",
                       os.pathsep.join([build, str(jar)]), "ReturnStopProbe",
                       input=payload.encode(), stdout=PIPE, timeout=240).stdout

        with ThreadPoolExecutor(max_workers=workers) as pool:
            return b"".join(pool.map(part, (schedule[i:i+128] for i in range(0, len(schedule), 128))))


def check(schedule, data):
    counts = Counter()
    for (key, n), line in zip(schedule, data.decode().splitlines(), strict=True):
        prefix = key + " "
        require(line.startswith(prefix), "record order")
        result = tuple(map(int, line[len(prefix):].split()))
        require(result[:4] == (n, n, 9, 9) and len(result) == 6, "return count")
        counts[result] += 1
    return sorted([*key, value] for key, value in counts.items())


def main():
    before = protocol.binding()
    source = sha(ARCHIVE)
    schedule = requests()
    first = replay(schedule, 4)
    second = replay(schedule, 3)
    require(first == second and source == sha(ARCHIVE) and before == protocol.binding(), "drift")
    counts = check(schedule, first)
    path = local / "return-stops.txt"
    path.write_bytes(first)
    write(local / "return-stops.json", dict(inputs=before, archive=source, java=sha(PROBE),
          script=sha(__file__), digest=sha(path), records=len(schedule), counts=counts))
    print(len(schedule), counts)


if __name__ == "__main__":
    main()
