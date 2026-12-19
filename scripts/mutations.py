"""Compile independent source mutants outside the pin. Require specific scientific failures."""

import os
import tempfile
from common import (
    Path,
    local,
    jar,
    read,
    sha,
    up,
    require,
    java,
    output,
    run,
    write,
    dump,
    loads,
    schema,
)
import states

# target, literal return expression, replacement, witness case, expected predicate
changes = [
    ("Molecule", "mAtomCharge[atom]", "-mAtomCharge[atom]", "ionize", "'net'"),
    ("Molecule", "mAtomMass[atom]", "0", "mass", "'mass'"),
    ("Molecule", "Math.abs(mAtomMapNo[atom])", "0", "hydrogen-map", "'maps'"),
    (
        "Molecule",
        "(mAtomFlags[atom] & cAtomFlagsCIPParity) >> cAtomFlagsCIPParityShift",
        "0",
        "rr",
        "'cip'",
    ),
    (
        "Molecule",
        "(mBondFlags[bond] & cBondFlagsCIPParity) >> cBondFlagsCIPParityShift",
        "0",
        "trans",
        "'bondCip'",
    ),
    (
        "ExtendedMolecule",
        "(mRingSet != null && bond<mBonds) ?\n\t\t\t\tmRingSet.getBondRingSize(bond) : 0",
        "0",
        "macro",
        "ring edge",
    ),
]


def test():
    inputs = read(states.spec)
    schema("states").validate(inputs)
    facts = read(states.facts)
    schema("state-facts").validate(facts)
    measured = []
    for owner, old, new, name, predicate in changes:
        case = next(c for c in inputs["cases"] if c["id"] == name)
        checks = dict(
            facts=[x for x in facts["facts"] if x["at"] == name], identities=[]
        )

        def observe(command):
            rows = [loads(output(*command, input=dump(case) + "\n", timeout=30))]
            schema("traces").validate(rows)
            return rows

        states.science([case], observe(java("StateTrace")), checks)
        with tempfile.TemporaryDirectory() as tmp:
            original = (
                up / "src/main/java/com/actelion/research/chem" / (owner + ".java")
            )
            source = Path(tmp) / original.name
            text = original.read_text()
            pattern = "return " + old + ";"
            require(text.count(pattern) == 1, "mutation precondition " + name)
            source.write_text(text.replace(pattern, "return " + new + ";"))
            run(
                "javac",
                "-proc:none",
                "-Xlint:-options",
                "--release",
                "8",
                "-classpath",
                jar,
                "-d",
                tmp,
                source,
            )
            command = java("StateTrace")
            command[command.index("-cp") + 1] = (
                tmp + os.pathsep + command[command.index("-cp") + 1]
            )
            rows = observe(command)
            try:
                states.science([case], rows, checks)
            except ValueError as err:
                require(predicate in str(err), "unexpected mutant failure " + str(err))
                measured.append(dict(case=name, source=sha(source), caught=str(err)))
                print("killed", name, str(err))
            else:
                raise ValueError("surviving mutant " + name)
    write(local / "mutations.json", dict(jar=sha(jar), killed=measured))
