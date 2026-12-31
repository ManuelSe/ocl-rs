"""Negative controls for the linked-zinc capture and extended patch study."""

from pathlib import Path
from tempfile import TemporaryDirectory
import json
import shutil
import sys
from zinc_factors import digest, require
from zinc_factor_extension import extension


def controls(archive, first, original, pair, folder):
    for action, reason in [
        ("omit", "extended inventory"),
        ("source", "changed source"),
        ("assertion", "assertions"),
        ("parent", "changed primary observation"),
        ("wider", "extended replication"),
    ]:
        with TemporaryDirectory() as temp:
            out = Path(temp)
            for path in folder.glob("*.jsonl"):
                (out / path.name).symlink_to(path.resolve())
            data = json.loads((folder / "captures.json").read_text())
            items = data["results"]
            if action == "omit":
                del items["447"]
            elif action == "source":
                files = items["31"]["files"]
                files[next(k for k in files if k.endswith("/ShapeVolume.java"))] = "1" * 64
            else:
                # Substitute another valid capture. Rehash both modes in the last two cases.
                mask = 510 if action == "wider" else 30
                for mode in ["da"] if action == "assertion" else ["da", "ea"]:
                    key = f"{mask}-12-{mode}"
                    target = out / (key + ".jsonl")
                    target.unlink()
                    shutil.copyfile(folder / f"62-12-{mode}.jsonl", target)
                    items[str(mask)]["records"][key] = digest(target)
            (out / "captures.json").write_text(json.dumps(data))
            try:
                extension(archive, first, original, pair, out)
            except ValueError as exc:
                require(str(exc) == reason, str(exc))
            else:
                raise AssertionError(action)
            print("rejected", action)


if __name__ == "__main__":
    controls(*map(Path, sys.argv[1:]))
