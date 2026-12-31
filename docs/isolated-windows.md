# Fresh processes for deferred test windows

The [ordinary panel](method-panel.md) runs the JUnit groups in both
orders. For a separate experiment, take the union of the pairs
marked deferred and the pairs with a hit in one order only. Run
each selected method alone in a fresh JVM twice, once in each
scheduling order. Reuse the same JaCoCo listener, child capture
and exception settings. Require exact agreement of the selected
method hits and child capture status. No window in this diagnostic
changes the suite-wide reach or the original paired verdict.

For the 3,300-test panel there were 161 deferred pairs and 33
order-sensitive pairs. Thirty belonged to both groups. The resulting
164 pairs covered 29 JUnit methods. Ten had child data. In 58
processes, 110 pairs matched on both repetitions and 54 remained
unseen.

* All 105 classifier pairs appeared on a fresh execution. Each of
  seven tests can launch the same child computation, whose results
  are cached. A hit there does not prove that a specific assertion
  checks that operation.
* The three charge-assignment windows each entered Tables.newMMFF94.
  Ordinary runs reuse the tables.
* CompoundExportTest.compactDwar reached average bond length and
  coordinate distance. No causal claim is made for those indirect
  calls.
* Unseen pairs comprised 24 in IndexedSearchTest, 11 in
  CompoundFilesTest, five each in ChemistryClipboardTest and
  Mol2EntryTest, three each in ClassifierRemapTest and
  CompoundExportTest, two in ClassifierWordTest and one in
  ByteVectorTest. The separate first-instruction marker is still
  deferred for these classes.

After the [method panel](method-panel.md) in the project environment,
run the following commands without changing the coverage inputs.
The local result includes the individual pairs and the panel digest.
The selection is computed again for each version.

```sh
python scripts/test_isolated_windows.py
python scripts/isolated_windows.py
```
