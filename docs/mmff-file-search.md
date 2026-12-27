# MMFF validation files and parameter searches

## Reference paths

[MmffSdfPathTest](../validation/java/src/test/java/MmffSdfPathTest.java)
checks the folder callback and fixed-width coordinate reader in
[Sdf](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Sdf.java).
Each temporary input has a matching reference with the same stem.
The callback compares paths independently of filesystem iteration
order. A non-SDF file is ignored. LF and CRLF V2000 atom blocks yield
the exact signed xyz coordinates written in the first record. Truncation
after the first atom leaves the other two entries null on the pin.
This helper is limited to fixed-width fields in the first molecule.

**force-017** affects reference selection. A file `set.sdf.1.sdf`
should be paired with `set.sdf.1.ref`. The pin passes `set.ref.1.ref`
to the callback. It also changes `sets.sdf.refs` to `sets.ref.refs`.
The callback therefore reports two missing references out of three in
an ordinary directory and all three in the affected directory. The
candidate replaces only the final suffix. All six matches succeed.

## Half-open search intervals

[MmffSearchRangeTest](../validation/java/src/test/java/MmffSearchRangeTest.java)
checks [Search](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Search.java)
against linear scans. A nine-row sorted column includes both integer
extremes and duplicate groups. All 45 nonempty intervals, eleven keys
and both search directions give 990 checks. A further 432 three-column
lookups sort by column 1, then 0, then 2. Equal keys return the first
matching row. Access budgets of 64 or 100 reads fail a stalled search.

**force-018** concerns an empty range. No index satisfies 1 ≤ i < 1,
yet the pin returns row 1 when both rows hold 3 and the key is 3.
An empty interval at either edge or an empty table causes an invalid
row access. The candidate returns −1 immediately after clipping the
bounds if no rows remain. The tests also check that no read is made.
No new convention for an empty list of key columns is established.

## Verification

Run `python3 scripts/project.py test-java` after integration.
Focused `javac -proc:none` and `java -ea -jar <junit-console> execute`
runs passed the six new tests and four [torsion controls](torsion-seams.md)
twice on pin `8b796f0e`, on release 2026.12.2 and on snapshot
`4a80692d`. Both corrected expectations failed on unchanged builds.
Matching checks passed for each isolated Java 8 fix and for combined
overlays. The two draft examples were run on each parent and isolated
and combined fixes. Scratch mutations reversing z and selecting the
first duplicate regardless of direction failed their controls.
Independent review remains pending.
