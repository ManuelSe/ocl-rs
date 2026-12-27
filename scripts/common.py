import hashlib, json, os, subprocess
from pathlib import Path

root = Path(__file__).resolve().parents[1]
os.chdir(root)
up = Path("upstream/openchemlib")
local = Path("reports/local")
pilot = Path("validation/java")
# Avoid host display probes when running desktop drawing checks.
drawing_flags = ("-Djava.awt.headless=true", "-Ddpifactor=1.0")
source = Path(".cache/source")
jar = source / "target/openchemlib-2026.12.1.jar"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate JSON key")
    return result


def loads(s):
    return json.loads(
        s, object_pairs_hook=unique, parse_constant=lambda x: require(False, x)
    )


def read(path):
    return loads(Path(path).read_text())


def dump(x):
    return json.dumps(x, sort_keys=True, allow_nan=False, separators=(",", ":"))


def write(path, x):
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(x, sort_keys=True, allow_nan=False, indent=2) + "\n")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run(*args, **kw):
    return subprocess.run(args, check=True, **kw)


def output(*args, **kw):
    return run(*args, stdout=subprocess.PIPE, text=True, **kw).stdout.strip()


def git(*args):
    return output("git", "-C", up, *args)


def java(cls, *args):
    return [
        "java",
        "-Dfile.encoding=UTF-8",
        "-cp",
        str(pilot / "target/classes")
        + os.pathsep
        + (pilot / "target/cp").read_text().strip(),
        cls,
        *args,
    ]


lock = read("upstream/upstream.lock")


def schema(name):
    from jsonschema import Draft202012Validator

    data = read("contracts/" + name + ".schema.json")
    Draft202012Validator.check_schema(data)
    return Draft202012Validator(data)
