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


def domains():
    from common import pilot

    changes = [
        (
            "conf/Conformer",
            "return -Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "return Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "EnsembleTest",
            "coordinateControls",
        ),
        (
            "forcefield/mmff/table/Charge",
            "return sign * get_bci_f(a2lo, 3);",
            "return -sign * get_bci_f(a2lo, 3);",
            "ParameterTest",
            "exhaustiveBondChargeLookup",
        ),
        (
            "forcefield/mmff/BondStretch",
            "grad[3*a1 + i] += dE_dr",
            "grad[3*a1 + i] -= dE_dr",
            "MechanicsTest",
            "individualEnergyTerms",
        ),
        (
            "docking/scoring/plp/PLPTerm",
            "return energy;",
            "return -energy;",
            "DockingTest",
            "piecewiseScoreAndLigandGradient",
        ),
        (
            "phesa/Gaussian3D",
            "return Vij;",
            "return 0.5 * Vij;",
            "ShapeTest",
            "independentProductIntegral",
        ),
        (
            "SSSearcherWithIndex",
            "1L << (63-i%64)",
            "1L << (i%64)",
            "FingerprintTest",
            "keyOrderAndTraversal",
        ),
        (
            "conf/BondAngleSet",
            "return (i1 < i2) ?",
            "return true ? 0 : (i1 < i2) ?",
            "BridgeTest",
            "unminimizedBridgeheads",
        ),
    ]
    measured = []
    for owner, old, new, suite, method in changes:
        with tempfile.TemporaryDirectory() as tmp:
            base = up / "src/main/java/com/actelion/research/chem" / (owner + ".java")
            mutant = Path(tmp) / base.name
            src = base.read_text()
            require(src.count(old) == 1, "mutation precondition " + owner)
            mutant.write_text(src.replace(old, new))
            witness = Path(tmp) / "Witness.java"
            witness.write_text(
                f"""
import org.opentest4j.AssertionFailedError;
class Witness {{
  public static void main(String[] args) throws Exception {{
    try {{ new {suite}().{method}(); }}
    catch (AssertionFailedError err) {{
      if (args.length == 0) throw err;
      System.out.println("caught");
      return;
    }}
    if (args.length != 0) throw new AssertionError("survived");
  }}
}}"""
            )
            cp = os.pathsep.join(
                [
                    str((pilot / "target/test-classes").resolve()),
                    os.pathsep.join(
                        str(Path(p).resolve())
                        for p in java("Witness")[-2].split(os.pathsep)
                    ),
                ]
            )
            run("javac", "-proc:none", "-cp", cp, "-d", tmp, witness)
            cmd = ["java", "-ea", "-cp", tmp + os.pathsep + cp, "Witness"]
            run(*cmd, cwd=pilot, timeout=40)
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
                mutant,
            )
            require(output(*cmd, "mutated", cwd=pilot, timeout=40) == "caught", owner)
            measured.append(
                dict(owner=owner, mutated=sha(mutant), test=suite + "." + method)
            )
            print("killed", owner, method)
    write(local / "domain-mutations.json", dict(jar=sha(jar), killed=measured))
