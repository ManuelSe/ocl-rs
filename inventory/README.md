# Reading the inventory

Use generated.json sources keyed by repository-relative upstream path. Join api
entries via source to component, then components.mapping to components.json.
The pilot mapping applies only to the explicit JVM IDs in its python dictionary.
Other entries inherit defaults with unknown destinations. Source links accept
a #L suffix with the declaration line. Method descriptors are erased, signature
preserves generic type information. Inherited IDs may refer to external APIs.
Implicit declarations and compiledOnly (JVM access flags) include compiler
artifacts. Non-public unmatched constructors may carry captured variables.
Resolve them before classifying these types for parity.

Source references include external types and conservative imports. Dependencies
and strongly connected components schedule files as units, prerequisites first.
Use coverage.md for gaps. Consumers are filename matches in source text. Dynamic
call candidates and unlinked assets require manual tracing. Files includes all
tracked hashes. Tests and examples list candidate locations, not executed tests.
Verify regenerates in memory and compares bytes. Review any drift before running
inventory to update generated files. Never edit generated rows by hand.

## Java validation update

For partial components the validation mapping supersedes pilot-only counting.
Evidence.java attributes constructors, method invocations and method references
with javac. It follows local helpers from each JUnit method and the two Java
entry points to explicit com.actelion.research calls. test-api.json is the
generated relation. The static union counts overloads once. It may include
conditional paths and omits internal calls, reflective dispatch and other
namespaces. An empty list on the origin test reflects its class-location check.
Use JaCoCo separately for execution metrics. Only the pilot subset has curated
Python names. An unmapped name remains undecided. Review mapping diffs and
missing tests before accepting regenerated output.
