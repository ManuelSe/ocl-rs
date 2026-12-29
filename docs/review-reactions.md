# Reaction registry and synthon review

[ReviewReaction.java](../validation/differential/ReviewReaction.java) challenges
[dbreaction-001](reaction-participants.md) and [syncreator-001](chemical-space.md)
with synthetic inputs through downstream callers. Retain S3-A for both pending
review. The risks are silent misassociation of stored IDs and silent loss of
mapped material. Each occurs on a separate public path, so keep the changes
separate. This follow-up supplies new controls from the original contributor.
Independent scientific sign-off remains open.

## When the classifier inserts a copy

Assign registry numbers 701, 702 and 703 to methyl bromide, ammonia and
dimethylamine. The methyl map occurs twice in the product.
`ReactionClassifier.classify(cIndexOnePermToFile, d)` returns success.
`ensureCleanMapping` inserts a second methyl bromide at the front and
assigns a different map to the copy. The original objects now occupy
positions 1–3. On the parent, the four IDs read `[701,702,703,-1]`.
Ammonia now has the product ID. The proposal preserves all three IDs
with `[0,701,702,703]`. Zero is the default of a new slot in an allocated
table. Whether a duplicate should inherit an ID requires a caller decision.
The same shift occurs with water and dimethyl ether. The methylamine
control uses the methyl map once and retains all three IDs on every build.

The stream case round-trips an in-memory record on the same build. Catalyst
edits and a rejected product position preserve IDs. Inserting bromide and
appending water through a Reaction reference must shift the original
product to slot 4. The parent gives `[701,702,703,-1,-1]` instead of
`[701,702,0,0,703]`. Reusing another populated target in
`ReactionEncoder.decode` for ethanol to acetaldehyde leaves `[701,702]`
on the parent. The proposal returns `[-1,-1]`, as for a fresh table.

The classifier uses reaction-level metadata. Application code must assign
the individual IDs and read them after mutation to encounter the risk.
Yield and reaction number survive reuse and must be set separately.
Legacy inconsistent streams and cross-version migration remain untested.
Allocating and copying on every insertion after assignment can be costly.

## When a role supplies two pieces

Insert oxygen 6 in the 2–4 bond of a methyl ethyl ketone bearing carbon-13
on the acetyl methyl. A second pair replaces the terminal ethyl methyl with
a stereocentre bearing F and Cl. These are graph transformations without
claims about reagent suitability. All inputs have CIP helpers prepared.
Reverse role order in both template creation and assembly.

Use the four Reactor modes of `ChemicalSpaceCreator.transformToSynthon`,
require a single normalized product and, more strictly, exactly one raw
product per role. Decode each generated IDCode and call `SynthonReactor.react`.
The pin and parent return `CCO[U]` for both orders. The other four results
are `F[C@@H](CO[U])Cl` or its opposite. A connector remains and the labelled
acetyl group is missing. An ordinary ethyl bromide to ethylamine
substitution passes throughout.

The corrected product must match the specified ester. Separately traverse
the graph from the unique labelled methyl through the carbonyl, bridging
oxygen, methylene and terminal carbon. Account for every atom and bond,
charge and isotope. Rebuild CIP helpers on a copy. Priorities are Cl, F,
methylene and H, so `C[C@H](F)Cl` here is R and `@@` is S. Check ownership
of all maps and one each of connectors 92 and 93 per role, in memory and
in the exported RXN molfile blocks. These additional checks run after
the assembled identity passes. RXN export and assembly now work for
these disconnected roles. This does not cover all external consumers,
competing matches, stereocentres at cuts or full library enumeration.

## Reproduction

Run on JDK 21 from the project root with an absolute OCL classpath in
`OCL_CP`. Each run needs an empty private directory because classification
writes diagnostics and synthon generation writes RXN files. All twelve
cases are attempted. Any failure gives a nonzero exit.

```sh
work=$(mktemp -d)
mkdir "$work/run"
javac -proc:none -cp "$OCL_CP" -d "$work" validation/differential/ReviewReaction.java
(cd "$work/run" && timeout 12 java -ea -Xmx256m -XX:ActiveProcessorCount=2 \
    -Djava.awt.headless=true -cp "$work:$OCL_CP" ReviewReaction)
```

For each isolated run compile the changed class with `javac --release 8`
against the parent JAR and prepend its output directory to that JAR.
The local integration contains both classes byte-for-byte at source level.
The table counts passes. Each row was run with assertions enabled.

| OCL source | Registry / 5 | Synthon / 7 |
| --- | ---: | ---: |
| Pin 8b796f0e | 1 | 1 |
| Parent 4a80692d | 1 | 1 |
| Registry only 6b70a0b6 | 5 | 1 |
| Synthon only 6a433805 | 1 | 7 |
| Local integration 2f7778c5 | 5 | 7 |

No interaction appeared in these cases. This standalone review does not
change the default test suite, Java baseline, approval status or gate.
