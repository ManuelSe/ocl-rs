# MMFF keys and prediction details

This is a follow-up to the [first seven component reviews](component-readiness.md)
at OpenChemLib `8b796f0e`. The three components have no declared component
dependencies. The [coverage snapshot](../reports/domain-coverage.json)
at `abb632d` records 12 of 12 methods and constructors, 54 of 54 lines and
56 of 56 branches. The [integrated mutations](../reports/domain-mutations.json)
cover a constant pair hash and a masked string type. There is no integrated
PeriodicTable mutation. These counters alone cannot establish sensitivity
to the boundary cases below.

## Reproduction

After setup and `python3 scripts/project.py test-java`, use the
[comparison environment](chains.md) with the Linux RDKit 2025.09.3 wheel.

```sh
python3 scripts/test_leaf_behavior.py
.cache/comparison/bin/python scripts/leaf_behavior.py --rdkit --junit
cmp reports/local/leaf-behavior/first.tsv reports/local/leaf-behavior/second.tsv
```

The [driver](../scripts/leaf_behavior.py) also runs with ordinary Python
without either optional switch. Both runs check the pin and JAR, compile the
[Java probe](../validation/differential/LeafBehavior.java) in a temporary
directory and evaluate the same ordered inputs in two fresh JVMs. The
inputs are in `reports/local/leaf-behavior/inputs.txt`. Each zero-based
record is identified by its position and complete ASCII command. Compare
every key and value exactly, including signed integers, UTF-16 code units
and exception classes. No tolerances, random samples or filtered inputs
are used. The [controls](../scripts/test_leaf_behavior.py) reject seven
damaged captures and localize a changed boundary value.

The local summary `reports/local/leaf-behavior.json` records input, probe,
driver and observation hashes, operation counts, the first differing
record per mutant and the exact JVM descriptors checked against the
[call map](../inventory/test-api.json). The two captures each had 8,037
records and SHA-256
`a7c0dbebd419b38369daed26dd4c04cee74f9f39e35ebd0df23b61e7cabcf246`.

## PeriodicTable

[BoundaryAuditTest.parameterRows](../validation/java/src/test/java/BoundaryAuditTest.java)
already covers atomic numbers 1 through 55. The new panel evaluates
`row(int)` and `rowtm(int)` on 1 through 118 plus −1, 0 and both signed
32-bit extremes. The first five [IUPAC periods](https://media.iupac.org/reports/periodic_table/IUPAC_Periodic_Table-21Jan11.pdf)
have lengths 2, 8, 8, 18 and 18. Use a zero-based period for the
[stretch-bend lookup](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Dfsb.java#L70).
For the [bond fallback](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/table/Bond.java#L172)
use one-based periods with a special zero for hydrogen. Multiply the
period by ten for the two ten-site d blocks, including zinc and cadmium.
Both methods return zero outside 1 through 54. Preserve this only as a
compatibility observation. A zero key does not establish parameter support.

The [rowtm comment](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/PeriodicTable.java#L60)
says helium gives 2. The executable method gives 1, consistent with
helium's period and [RDKit's two MMFF helpers](https://github.com/rdkit/rdkit/blob/Release_2025_09_3/Code/GraphMol/ForceFieldHelpers/MMFF/AtomTyper.cpp#L232-L270).
With `--rdkit`, call those exported scalar functions in the specified
wheel. The C++ symbol names are specific to that ABI. All 244 returned
integers matched. The two implementations may share historical conventions.
This resolves the numerical comparison and leaves a documentation mismatch.
It supplies no evidence for assigning a helium bond parameter. See also
[the molecular fallback checks](mmff-defaults.md).

## SortedPair

The [separation table](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Separation.java#L57)
uses a Hashtable and includes diagonal keys. Thus `a ≥ b` includes equality.
[BoundaryAuditTest.pairIdentityAndOrdering](../validation/java/src/test/java/BoundaryAuditTest.java)
already checks self-equality, ties in the first component, signed extremes
and 625 pair comparisons. [ElectrostaticTest.pairKeys](../validation/java/src/test/java/ElectrostaticTest.java)
exercises all five public descriptors.

Use nine signed inputs including adjacent extremes to generate 81 ordered
constructor calls. Independently sort each key descending. Check both
public fields, `toString()`, XOR `hashCode()` and symmetric `equals(Object)`
with a subclass inheriting the implementation. For all 6,561 comparisons
use Python tuple ordering and compare the signs from typed
`compareTo(SortedPair)` and erased Comparable calls. Null comparison
throws NullPointerException in both paths. The erased call rejects
a string with ClassCastException. The synthetic bridge adds no API credit.

For 64 diagonal keys the XOR is zero. For 64 pairs of complementary
integers the XOR is −1. Both Hashtable and HashMap must retain 128 keys,
replace each value under reversal and report a miss for an absent diagonal.
Negative integers exercise the container contract only.

## ParameterizedStringList

[LookupPanelTest.orderedPredictionDetails](../validation/java/src/test/java/LookupPanelTest.java)
checks all five public descriptors. [DruglikenessPredictor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/prediction/DruglikenessPredictor.java#L105)
uses adjacent structure and numeric records. Preserve the pair of values
at each index. The list itself does no chemistry or number parsing.

Construct two lists and alternate 141 `add(String,int)` operations.
Check `getSize()` on both, then check `getStringAt(int)` and
`getStringTypeAt(int)` immediately and in reverse order after growth.
Tags span both signed extremes. Java reflection reads all three constant
values directly, avoiding compiler inlining. The records include duplicate
entries, null and empty strings, isolated surrogates, a surrogate pair
and both forms of an accented character. Sixty-four 1,024-unit strings
span all 65,536 UTF-16 code units. Integer minimum, −1, current size and
integer maximum must raise IndexOutOfBoundsException for either getter
on each empty and populated list. Java preservation of isolated surrogates
leaves the future cross-language representation open.

## Sensitivity

Compile the three unchanged sources as a control, then change one class
at a time in a temporary directory ahead of the same JAR. Reject missing,
misordered or malformed observations before assessing a mutation. Require
a semantic difference on the specified operation. All 18 changes were
detected. Six alter period boundaries or helium, five alter pair operations
and seven alter string storage, indexing or constants.

With `--junit`, replay eight existing methods through the [test listener](../validation/deviations/Challenge.java)
against the pin, the clean recompile and all 18 mutated classes. The tests
remain compiled against the pin throughout. They passed both controls and
detected 13 changes through assertion failures. Five changes survived
this subset. The supplementary checks distinguish them as follows.

| Change | Why this subset missed it | Supplemental witness |
| --- | --- | --- |
| Replace XOR by OR | Both explicit hash examples use disjoint bits | The pair (1, 1) must hash to zero |
| Change the text tag from 2 to 3 | The existing compiled test embeds the constant | Read the field at runtime |
| Clamp negative text indices to zero | The negative index probe covers the type getter | Query a populated list at −1 |
| Narrow a tag to a signed short | Existing tags fit in 16 bits | Integer minimum survives a round trip |
| Replace an isolated high surrogate | Existing strings use ordinary Unicode text | The single code unit D800 must survive |

This comparison is limited to the eight selected methods. It makes no
claim about survivors in the complete Java suite. These 18 changes remain
outside the gate's integrated mutation count.

## Additional comparison

Both the comparison checkout at `4a80692d` and the combined tree
`d84ca23b` contain identical sources for these three classes. Two fresh
JVMs per build reproduced the same complete capture. To repeat for a
separately built JAR, set `candidate` to its path and run after the
pinned study.

```sh
(
  set -e
  out=$(mktemp -d)
  trap 'rm -rf "$out"' EXIT
  data=reports/local/leaf-behavior
  javac -proc:none -d "$out" -cp "$candidate" validation/differential/LeafBehavior.java
  for run in 1 2
  do
    java -ea -Xmx256m -cp "$out:$candidate" LeafBehavior <"$data/inputs.txt" >"$out/$run.tsv"
    cmp "$out/$run.tsv" "$data/first.tsv"
  done
)
```

The Java observations preserve the input behavior of the pin. Approval
of an API contract, the helium documentation correction and the global
Java validation decision remain separate.
