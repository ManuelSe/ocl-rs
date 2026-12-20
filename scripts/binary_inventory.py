"""Audit compiler additions separately from Java source coverage."""

from collections import Counter
import re
from common import require


# Pinned Java 8 bytecode. Reconcile compiler changes explicitly on an upgrade.
access = {
    "class initializer": {8},
    "synthetic class": {0x1020},
    "bridge": {0x1041, 0x1044},
    "synthetic constructor": {0x1000},
    "accessor": {0x1008},
    "lambda": {0x1002, 0x100A},
    "enum array factory": {0x100A},
    "enclosing object": {0x1010},
    "captured variable": {0x1010},
    "enum array": {0x101A},
    "switch table": {0x1018},
    "assertion flag": {0x1018},
}


def category(key, flags):
    owner, _, name = key.partition("#")
    if flags == 8 and name == "<clinit>()V":
        return "class initializer"
    require(flags & 0x1000, "non-synthetic binary member " + key)
    if not name and "$" in owner:
        return "synthetic class"
    if "(" in name:
        if flags & 0x40:
            return "bridge"
        if name.startswith("<init>("):
            return "synthetic constructor"
        if re.match(r"access\$[0-9]+\(", name):
            return "accessor"
        if re.match(r"lambda\$.+\$[0-9]+\(", name):
            return "lambda"
        if name.startswith("$values()"):
            return "enum array factory"
    if ":" in name:
        if name.startswith("this$"):
            return "enclosing object"
        if name.startswith("val$"):
            return "captured variable"
        if name.startswith("$VALUES:"):
            return "enum array"
        if name.startswith("$SwitchMap$"):
            return "switch table"
        if name == "$assertionsDisabled:Z":
            return "assertion flag"
    raise ValueError("unclassified binary member " + key)


def reconcile(api, binary):
    groups = Counter()
    fields = {}
    methods = {key.split("(")[0] for key in api if "(" in key}
    for key, flags in binary.items():
        kind = category(key, flags)
        owner, _, member = key.partition("#")
        require(type(flags) is int and flags in access[kind], "invalid flags " + key)
        require(key not in api, "duplicate binary ID " + key)
        require(owner in api or binary.get(owner) == 0x1020, "missing owner " + key)
        if kind == "bridge":
            name = member.partition("(")[0]
            inherited = api.get(owner, {}).get("inherited", [])
            require(
                owner + "#" + name in methods
                or any("#" + name + "(" in m for m in inherited),
                "orphan bridge " + key,
            )
        groups[kind] += 1
        if kind in ("enclosing object", "captured variable"):
            owner, member = key.split("#")
            field, descriptor = member.split(":")
            captures = fields.setdefault(owner, {})
            require(field not in captures and flags == 0x1010, "invalid capture " + key)
            captures[field] = descriptor

    resolved = set()
    for key, row in api.items():
        require("unmatched" not in row, "missing bytecode " + key)
        if "binaryConstructor" not in row:
            require("captures" not in row, "missing constructor " + key)
            continue
        owner, signature = key.split("#")
        names = row["captures"]
        actual = fields.get(owner, {})
        require(
            row["kind"] == "CONSTRUCTOR"
            and row.get("implicit") is True
            and "public" not in row["modifiers"]
            and signature.startswith("<init>(")
            and isinstance(names, list)
            and names
            and len(names) == len(actual)
            and set(names) == set(actual),
            "invalid captured fields " + key,
        )
        outer = "".join(actual[n] for n in names if n.startswith("this$"))
        locals_ = "".join(actual[n] for n in names if n.startswith("val$"))
        args = signature.removeprefix("<init>(").removesuffix(")V")
        expanded = f"{owner}#<init>({outer}{args}{locals_})V"
        require(
            row["binaryConstructor"] == expanded
            and expanded not in resolved
            and expanded not in api
            and expanded not in binary,
            "conflicting binary constructor " + key,
        )
        resolved.add(expanded)
    return dict(
        capturedConstructors=len(resolved), binaryKinds=dict(sorted(groups.items()))
    )
