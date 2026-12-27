# Graph and identity entry gaps

The 2,012-test run entered 566 of 575 graph and 94 of 101 identity
methods and constructors. The experiment below uses the same pinned
JAR in a separate JVM. It contributes no entries to the main run.

| Unentered declaration | Separate observation |
|---|---|
| AtomComparator constructor | Called by an anonymous subclass comparing carbon and oxygen |
| AtomFunctionAnalyzer, MoleculeNeutralizer, MoleculeStandardizer and NamedSubstituents constructors | Public no-argument construction succeeds. This checks allocation only. |
| RingHelper anonymous comparator | Two rings connected by a single bond exercise sorting, including a tie. Repeated calls return the larger size. |
| MoleculeFilter.moleculeQualifies and both MutationBiasProvider methods | Abstract in javap. No method bodies to enter. Preserve the separate dispatch evidence. |
| CanonizerUtil.IDCODE_TYPE.values and valueOf | All five names round trip. Both methods appear in javap. JaCoCo 0.8.13 lists only the class initializer. |
| MesoFragmentBranch constructor and its two iterator methods | The cursor starts after the first choice and returns −1 after exhaustion. |
| CanonizerParity.compareTo and Canonizer.ESRGroup.compareTo | The former compares group then descending rank. The latter compares length then ascending ranks. |

The last two rows use package access. On the pin, CanonizerMesoHelper
allocates a branch array but no branch instance there. Canonizer sorts
packed integers in the parity path. No direct constructor calls for the
three helper classes were found in these sources. The fixture exercises
their local contracts only. The ESR rank arrays are synthetic. Keep the
[stereochemical checks](stereo.md) and [odd chain study](odd-chains.md)
separate. No public operation or scientific exception is signed off.

## Standalone fixture

Save the Java block in a scratch directory as Boundary.java. Use JDK 21 with assertions enabled. The package
matches OCL so the fixture can access package-private names. Keep all
class output outside the pinned checkout.

```java
package com.actelion.research.chem;

public class Boundary {
    public static void main(String[] args) throws Exception {
        var comparator = new AtomComparator() {
            public int compare(Object a, Object b) {
                return Integer.compare(mol_.getAtomicNo((int)a), mol_.getAtomicNo((int)b));
            }
        };
        comparator.setMolecule(new SmilesParser().parseMolecule("CO"));
        assert comparator.compare(0,1) < 0;
        assert new AtomFunctionAnalyzer() != new AtomFunctionAnalyzer();
        assert new MoleculeNeutralizer() != new MoleculeNeutralizer();
        assert new MoleculeStandardizer() != new MoleculeStandardizer();
        assert new NamedSubstituents() != new NamedSubstituents();
        for (String text : new String[]{"C1CC1CC2CCCC2", "C1CCCC1CC2CC2", "C1CCCC1CC2CCCC2"}) {
            StereoMolecule m = new SmilesParser().parseMolecule(text);
            m.ensureHelperArrays(Molecule.cHelperRings);
            RingHelper rings = new RingHelper(m);
            assert rings.getRingCollection().getSize() == 2;
            assert rings.getLargestRingSize() == 5;
            assert rings.getLargestRingSize() == 5;
        }
        String[] modes = {"NORMAL","NOSTEREO","BACKBONE","TAUTOMER","NOSTEREO_TAUTOMER"};
        var types = CanonizerUtil.IDCODE_TYPE.values();
        assert types.length == modes.length;
        for (int i=0; i<types.length; i++)
            assert CanonizerUtil.IDCODE_TYPE.valueOf(modes[i]) == types[i];
        var branch = new MesoFragmentBranch(new int[]{12,8,6},2,4);
        assert branch.hasNextMirrorAtom() && branch.getNextMirrorAtom() == 8;
        assert branch.hasNextMirrorAtom() && branch.getNextMirrorAtom() == 6;
        assert !branch.hasNextMirrorAtom() && branch.getNextMirrorAtom() == -1;
        var p = new CanonizerParity(1,0,1,4);
        assert p.compareTo(new CanonizerParity(2,0,1,4)) == 0;
        assert p.compareTo(new CanonizerParity(1,0,1,5)) > 0;
        assert p.compareTo(new CanonizerParity(2,1,1,5)) < 0;
        assert p.compareTo(new CanonizerParity(2,0,2,5)) < 0;
        var mol = new SmilesParser().parseMolecule("F[C@H](Cl)Br");
        var can = new Canonizer(mol);
        var a = can.new ESRGroup(Molecule.cESRTypeAnd,0);
        var b = can.new ESRGroup(Molecule.cESRTypeAnd,1);
        assert a.compareTo(b) == 0;
        a.rankList = new int[]{1,3};
        b.rankList = new int[]{5};
        assert a.compareTo(b) > 0;
        b.rankList = new int[]{1,4};
        assert a.compareTo(b) < 0 && b.compareTo(a) > 0;
    }
}
```

After coverage-java, run from the checkout root on Linux.

```sh
set -eu
: "${SOURCE:?Set SOURCE to the path of Boundary.java}"
jar=$(cut -d: -f1 validation/java/target/cp)
out=$(mktemp -d)
javac -proc:none -cp "$jar" -d "$out" "$SOURCE"
java -ea "-javaagent:.cache/org.jacoco.agent-0.8.13-runtime.jar=destfile=$out/probe.exec" \
    -cp "$out:$jar" com.actelion.research.chem.Boundary
java -jar .cache/org.jacoco.cli-0.8.13-nodeps.jar report "$out/probe.exec" \
    --classfiles "$jar" --xml "$out/probe.xml"
```

Match the XML by owner, name and descriptor against unentered rows in
`reports/local/api-scope.jsonl` for graph and identity. Eleven of the 16
had a covered METHOD counter. The remaining five are the two generated
methods and three abstract declarations above. No denominator changes.

## Follow-up on public calls

[RingOrderTest](../validation/java/src/test/java/RingOrderTest.java)
joins two saturated rings by a single bond. The joining edge is a
bridge. It cannot belong to any cycle. The only two cycles have the
chosen lengths, so their maximum is known before parsing. Check both
orders and ties for every size from three through eight, including a
repeat read. This gives 36 cases. The separate enum test checks name
lookup, declaration order and rejection of a lowercase spelling. The
package-only probe above remains separate.
