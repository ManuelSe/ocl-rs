# Coverage in isolated Java probes

Some tests need a temporary working directory, a specific locale or
encoding, or a bounded worker count. JaCoCo on the JUnit JVM alone
cannot see an upstream method entered only by such a child process.
This affected the public ChemicalSpaceCreator workflow even though
the generated role and product files were already checked.

[ChildJvm](../validation/java/src/test/java/ChildJvm.java) forwards
the active project JaCoCo runtime argument to these Java processes.
It recognizes the absolute agent and result paths used by
[the instrumentation command](../scripts/metrics.py) from the Maven
project directory. The instrumented packages stay the same. Child
JVMs append to the same execution file as the parent. The final report
unions probes for a given class. Running the same code in several
processes cannot multiply the number of covered methods.

The helper forwards no other VM options. Explicit settings, class
paths and disposable directories stay with each test. With no matching
agent the process command is unchanged. An external tool, another
coverage agent or a different working directory may require separate
coverage collection. Keep the runtime path in the helper synchronized
with any later JaCoCo upgrade.

## Control run

A focused run of the 13 suites that call ChildJvm passed 104 tests
without an agent and produced no execution file. The same selection
passed all 104 tests with the project agent, no failures or skips.
The JaCoCo CLI `execinfo` command reported 30 sessions including
nonzero probes in ChemicalSpaceCreator and its CombinatorialLibrary.
Both runs used the unchanged 8b796f0e library.

For the full measurement use `python3 scripts/project.py coverage-java`
after setup. Coverage measures entry, not scientific approval. In
particular this change does not establish correctness of an unobserved
reaction rule or move any acceptance boundary.
