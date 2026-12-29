# Observed test receivers

The [static dispatch inventory](dispatch.md) finds plausible implementations
in the pinned JAR. A hit anywhere in the suite does not establish what
happened at a particular invocation. The supplementary [receiver
probe](../validation/differential/ReceiverProbe.java) observes the receiver
at matching bytecode instructions in freshly compiled copies of the tests.
It never rewrites an upstream class.

See [paired test hits](method-windows.md) for concrete methods and constructors.

## Reproduction

Run after a matching `coverage-java` capture in the current checkout.

```sh
python3 scripts/test_receivers.py
python3 scripts/receivers.py
cp reports/local/receivers.json reports/local/receivers-first.json
python3 scripts/receivers.py
cmp reports/local/receivers-first.json reports/local/receivers.json
```

The [driver](../scripts/receivers.py) checks the binding of the coverage
run, XML, scope, unentered list and ASM dependency before compiling.
For an exact symbolic owner, name and descriptor match, save the arguments
in temporary locals and record the receiver class before invocation.
Record a second event after normal return. The sets report distinct
(test, declaration, receiver) triples. A normal return means at least one
successful invocation for that triple. A thrown exception on another
invocation may still have occurred. No arguments or molecule data are
recorded. Hidden and proxy types are grouped separately to avoid recording
process-specific identifiers. For known receivers use the static superclass
and bridge analysis to identify a candidate body. These are inferred
mappings, not additional method coverage.

## Main run on 8b796f0e

Select 218 test roots from the 295 abstract declarations with explicit
references and no direct method hit. All selected tests passed. The main
capture associates observations on the JUnit thread only.

| Observation | Attempts | Normal returns |
| --- | ---: | ---: |
| Test roots with events | 197 | 196 |
| Declarations | 290 | 288 |
| Distinct declaration and receiver pairs | 488 | 486 |
| Triples | 753 | 751 |
| Distinct inferred implementation bodies | 426 | 424 |
| Triples without a JAR mapping | 46 | 46 |

The two attempts without a return are JMatrix calls through DenseMatrix.
OrthogonalFactorTest.nonsymmetric checks eig on a nonsquare input.
PivotFactorTest.rowPermutations checks lu on the pin. Both expect
exceptions. The return observations include 104 triples resolved through
bridges. A callback in SubsumptionTest.filteredBias reaches
SubstructureFilter through MoleculeFilter. Its local NitrogenBias
implementation is invoked through an interface. The static root walk
does not link this call back to that test. Keep the observation separate
from the accepted source map.

The [control suite](../scripts/test_receivers.py) exercises mixed width
arguments, generic bridge dispatch, nonempty operand stacks, an exception
and a null receiver. It rejects ambiguous bodies and seven damaged
captures. A receiver absent from the pinned hierarchy is recorded without
a body. A callback or generated class cannot be credited to a library
implementation merely because it satisfies the interface.

## Isolated replay

For the five remaining declarations run each of their seven possible
test roots alone in a new JVM. Allow events on other threads only while
that one test is active. Keep a reference through a child interface
only if exactly one matching declaration is found in its known ancestry,
including the child. Preserve the bytecode owner as well as the inferred
declaration. This rule cannot resolve external interfaces or attribute
arbitrary asynchronous calls outside the test lifetime.

| Test | Additional declarations | Normal returns by triple |
| --- | --- | ---: |
| BasisWidthTest.radial | Function.f through RadialBasisFunction | 1 |
| ClusterScoreTest.centroids | Clustering.predict and Distance.d | 2 |
| Five CustomAtomInputTest methods | GenericDialogCallback.onClose and GenericEventListener.eventHappened | 10 |

Together the two captures show attempts on all 295 declarations and
normal returns on 293. The two exceptional declarations above remain
separate. Filtering, proxy grouping and the source inventory still apply.
The five control tests include a joined worker observed only in a
single-test JVM, a child interface, an override and competing parents.
