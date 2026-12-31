# Which test calls returned?

The [method panel](method-panel.md) compares statically attributed
methods with the bodies that ran in each test. Here the complementary
question is whether a corresponding call instruction ran on the
launch thread. It can return successfully even if a different
implementation supplied the body.

On the 3,317-test suite, 41,586 of the 41,638 pairs belonged to
JUnit. The other 52 came from the separately traced protocols.
For each JUnit pair take events present in both test orders and
assign the first applicable row below.

| Common event | Body matched | Body unmatched |
|---|---:|---:|
| At least one call returned normally | 38,240 | 17 |
| Call attempted without a common return | 189 | 90 |
| Method reference created | 96 | 23 |
| No matching event on the launch thread | 2,120 | 811 |

The 17 returns without matching body coverage were replayed with
the [receiver probe](receivers.md). There were 21 distinct
test, declaration and receiver triples. In every case the hierarchy
resolved to a different body. For instance JMatrix overrides
DenseMatrix arithmetic. Other examples include a file filter and
several implementations of IPharmacophorePoint. A replay can
support an explanation of the earlier run but cannot recover its
actual receiver. No original verdict changes.

The only two order-dependent events were before and after a call to
ForceFieldMMFF94.initialize in the same native refinement test.
The other cases without a direct observation can involve helpers,
unselected paths, launches in separate processes or worker threads.
A method reference can be created without invocation. A call attempt
can fail before entering the method. Multiple calls with the same
signature collapse to one set of events, so a normal return does
not imply every invocation succeeded.

## Method and replay

[CallWindows](../validation/differential/CallWindows.java) instruments
temporary JUnit class copies before and after ordinary invocations
and after creation of references via invokedynamic. The public
[logger](../validation/differential/CallLog.java) is available to
packaged helpers and child JVMs. Its window is thread-local and
empty in a child process. Neither the reference JAR nor the production
class files are rewritten. Resolve inherited symbols only for a
single known declaration. Constructors never inherit. Static calls,
missing receivers and bodies outside the available hierarchy do
not justify an override claim.

The [driver](../scripts/call_windows.py) checks coverage and scope
bindings, then requires the input pairs to be an exact partition.
The [controls](../scripts/test_call_windows.py) include overloaded
calls, a throwing constructor and static method, a double argument,
a long return value, a reference with no invocation, ambiguous
inheritance, null receivers and missing attempts.

Run after coverage-java and the ordinary method panel in the same
checkout. The local reports bind the probe and driver sources.
Their counts will vary with the suite.

```bash
python3 scripts/test_call_windows.py
python3 scripts/call_windows.py --jobs 2
cp reports/local/call-windows.json reports/local/first-calls.json
python3 scripts/call_windows.py --jobs 2
cmp reports/local/first-calls.json reports/local/call-windows.json
```
