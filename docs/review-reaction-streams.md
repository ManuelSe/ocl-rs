# Stored reactions through classification and synthon generation

[ReviewReactionStreams](../validation/differential/ReviewReactionStreams.java)
extends the [earlier checks](review-reactions.md) across Java serialization
boundaries. The public client in this probe calls both APIs in sequence.
No internal OCL client doing the entire sequence was identified.
ReactionClassifier consumes DatabaseReaction metadata for indexing.
ChemicalSpaceCreator uses SynthonCreator on Reaction inputs. Registry IDs
in this test are assigned and checked by the client.

Keep **S3-A** for dbreaction-001 and syncreator-001. The proposed changes
can be applied separately. Both are needed for all five cases. There is
no evidence of a new conflict. Two legacy storage limitations remain.

## Five cases

- **clean** serializes a complete, mapped two-role reaction with IDs
  601, 602, 603. Molecule's custom stream stores atoms, maps and bonds.
  Neighbour tables must be rebuilt. The original role lookup throws a
  null pointer exception because no reactant map entries were found.
- **warm** prepares CIP helpers after reading the same graph. Lookup
  succeeds. On the original build the first role has just one piece
  instead of three. This separates the two issues within syncreator-001.
- **edited** registers the first reactant and the product first, then
  inserts the second reactant and assigns its ID. The old writer
  overwrites 603 before saving. Even a corrected reader sees 601, 602,
  −1. New writes retain 603. A reader cannot infer that lost value.
- **short** assigns both reactant IDs before appending the product.
  Check a direct assignment of the product ID after reading. Separately
  restart from the same bytes, insert water at position 1, then assign
  the product in its new position. The required IDs after that insertion
  are 601, 0, 602, 603. A corrected reader handles the insertion even
  with an older two-slot table. Direct assignment to the missing slot
  of the old table still throws. This case explicitly fails if either
  operation fails. The trial preserves the distinction between −1 for
  a missing slot and 0 for a new slot in an allocated table.
- **amine** uses ethyl bromide and ammonia with a repeated ethyl map
  in diethylamine. ReactionClassifier succeeds and inserts an educt
  copy. Verify identities of all three original participants. Generate
  the three synthons and reassemble the requested CCNCC graph, retaining
  the classifier's new mapping. All builds assemble diethylamine. The
  original reader reports 601, 602, 603, −1 after classification. With
  the registry repair the result is 0, 601, 602, 603.

For the first three cases the specified graph edit inserts O8 between
C2 and C4 and O9 between C4 and C5 of a labelled diketone. The
oxygen donor supplies two disconnected pieces. The original skeleton
contributes the two acyl ends and the central methylene separately.
Check maps 1–7 and 8–9 by owner, connectors 92–95 exactly once per
role, the unique carbon-13 at 1, both carbonyls, the exact mapped edge
set and all charges. This is a formal edit with no synthesis claim.

On successful generation, repeat on the same source, reversing assembly
order. Compare source object identities, element and mass, charge, atom
maps, coordinates, indexed bonds and metadata across calls. Roles share
the original reactant objects. These checks exclude explicit H, query
hydrogen conversion, coordinate modifications by external consumers
and mutation of returned aliases. The test makes no promise of deep
copying. The previous [library checks](split-library.md) cover generator
output through the public library API.

## Observations

Each direction uses a new JVM. Every byte sequence could be deserialized.
The failures below occur in graph processing or registry checks.

| Writer → reader | Passes / 5 | Cases failing |
| --- | ---: | --- |
| Pin → pin, parent → parent | 0 | All five |
| Registry alone → same | 2 | clean, warm, edited |
| Synthon alone → same | 2 | edited, short, amine |
| Pair → pair, union → union | 5 | None |
| Pin → union, parent → union, parent → pair, synthon alone → union | 3 | edited, short |
| Union → synthon alone | 3 | short, amine |
| Union → pin, union → parent, pair → parent | 0 | All five |

The old reader can read the new record's intact assignments but still
performs its original faulty edits. In particular, the old writer's
truncated table and missing data must be considered separately from
wire compatibility. This review does not endorse reconstruction of
historical IDs from positions.

## Reproduction

Use trusted local OCL builds on JDK 21. Pin 8b796f0e, parent 4a80692d,
registry 6b70a0b6, synthon 6a433805 and integration 80ffdd15 were tested.
The two isolated classes were compiled with `javac --release 8` against
the parent JAR. For the pair, put both compiled class directories ahead
of that JAR. Supply an absolute colon-separated reader classpath and
pass each absolute writer classpath entry as a separate argument. The
writer runs in its own class loader. Only its newly generated in-memory
bytes are read. The private working directory confines RXN and classifier
output. All cases are attempted and failures cause a nonzero exit.

```sh
out=$(mktemp -d)
mkdir "$out/run"
javac -proc:none -cp "$READER" -d "$out" validation/differential/ReviewReactionStreams.java
(cd "$out/run" && java -ea -Xmx192m -XX:ActiveProcessorCount=2 \
  -Djava.awt.headless=true -cp "$out:$READER" ReviewReactionStreams "$WRITER_JAR")
```
