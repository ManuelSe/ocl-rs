# Mirror configurations on uniformly substituted rings

[PR 353](https://github.com/Actelion/openchemlib/pull/353) was opened on December 31.

**chirality-006** was submitted at S3-A. In a nine-membered example,
the mirror's IDCode is returned when the original IDCode is read and
encoded again. The error can already be seen after helper preparation
on the input. A coordinate-free decoder reproduces it. The [earlier
meso proposal](inversion-rings.md) is already submitted as #309 and
addresses a different class of rings.

## Independent construction

Place one H and one F on every carbon of a saturated cycle. A binary
word describes the fluorine positions above and below an oriented ring.
For a SMILES starting with F, the closure precedes the continuation at
the first carbon and precedes the final F at the last carbon. Each
endpoint reverses the internal tag convention. The probe also uses
three-dimensional rings generated directly from a regular polygon.

Every automorphism of the labelled graph acts on the cycle by choosing
one of n starting vertices and one of two directions. A reversal swaps
the two ring neighbours at every carbon. Thus words are equivalent
under rotation or under reversal **and** complementation followed by
rotation. Reflection through the ring plane just complements the word.
A mirror is superimposable exactly when that complement belongs to
the original orbit. This is a configuration test with no assignment of
individual CIP labels or claim about conformational stability.

For 110100 none of the twelve mappings superimposes the mirror.
For 100110000 none of the eighteen does. On the parent, after the
parities of the latter ring have been normalized, the encoded structure
has the opposite hand. The [probe](../validation/differential/UniformSweep.java)
reads signs by following carbon neighbours, correcting each atom-index
parity for the permutation into predecessor, F, successor order. The
[comparator](../scripts/uniform_sweep.py) checks the orbit independently,
including RDKit stereo matching and an exhaustive count of graph maps.

## Results

The [paired report](../reports/uniform-rings.json) covers every sign
word for n = 3 through 12. The 8,184 inputs form 429 identity classes.
The counts below are per input and overlap.

| Check | Parent | Proposed |
|---|---:|---:|
| Chiral inputs reported nonchiral | 5,388 | 0 |
| Inverted helper parity pattern | 458 | 0 |
| Inverted IDCode parity pattern before coordinate generation | 458 | 0 |
| Inverted local signs after rebuilding helpers on decoded structure | 314 | 0 |
| Changed IDCode on first round trip | 458 | 0 |
| Inverted SMILES export | 208 | 0 |

A second normalization can invert the local signs again, which is why
reading signs after decoding alone misses cases. All 7,726 stable
IDs were retained and all achiral control traces were unchanged.
Explicit hydrogen IDs agreed with implicit ones on both builds through
size 10. The raw captures were identical with and without assertions.
Pin, parent 4a80692d, master 46b34fc3 and combined tree b00f31fb
matched one another. The isolated proposal 2492d66ec and combined tree
bf73bb12 matched one another. Two analyses agreed exactly.

[UniformRingTest](../validation/java/src/test/java/UniformRingTest.java)
keeps the pin's counts for 864 chiral configurations at n = 6, 9, 10
and 368 achiral controls through n = 8. The separate corrected expectation
fails at chiralPatterns on the pin, release 2026.12.2, parent, master
and pre-change combination. It passes on the isolated and combined
changes. The Java 8 example in the draft returned false then true.

## Scope of the proposal

Canonizer determines molecular chirality before the final pseudo
parities are found. At each carbon the two paths initially have equal
rank. The relative parity normalization can invert an entire group.
The proposal tests both ways around a single saturated ring with
one terminal substituent and one H per carbon and two initial ranks.
A complete uniform ESR assignment and known configurations are required.
If the signed ring matches its mirror, the original path is used.

Absolute drawings keep their original ranking. When the ring is chiral,
the individual parities are kept absolute and the stereo-centre flags
are set consistently. For a single relative group, adjacent cis/trans
relationships are used in both stereo-ranking passes. The number of
incident trans edges at a site is unchanged by reversing all signs.
A single group is numbered zero internally, covering the sparse index
case also encountered in [stereoedit-004](stereo-edit.md).

Simply removing inversion split achiral identities. Reranking every
absolute example changed stable IDs. Updating only the molecular flag
left atom-level counts inconsistent. An intermediate version also
allowed a second canonizer to reinterpret partially marked rings during
SMILES export. Retaining already computed pseudo flags in that path
restored the original outputs. The following checks cover the revision
under review.

* [UniformGroups](../validation/differential/UniformGroups.java) checked
  16,164 3D inputs using one AND group, one OR group, or setToRacemate.
  Both relative groups used index 4. Each represented pair kept one
  ID under reflection, copying through IDCode and helper invalidation.
  Distinct pairs stayed separate.
* [UniformBoundary](../validation/differential/UniformBoundary.java)
  checked both V2000 chiral flag values on twelve chiral six-membered
  inputs, including copy, invalidation and IDCode. The 1,136 outside
  controls were byte-identical before and after on the parent and
  combined builds. These include fragments, salts, partial tags,
  unknown configuration flags, one marked site, isotopes and longer
  side chains. Unchanged behaviour outside the fix is not a scientific
  validation of mixed or partially defined groups.
* 166 existing tests retained all outcomes under each assertion setting
  on the pin, parent and combined tree. Five EditorStereoTest cases
  have an existing dependence on assertions on the combined tree.
  These are enantiomers, explicitHydrogen, hydrogenOrder,
  queryHydrogenPolicy and reaction. Both sets of outcomes were preserved.
  The 451 proposal heads composed in four orders across 506 overlapping
  pairs without conflicts.

An ID already written with the opposite configuration cannot identify
which drawing was meant. Original source structures should be retained.
The correction remains outside the accepted pin.

## Reproduce

Use Java 21 and the [comparison environment](chains.md). Use new
directories and set BUILD separately for each jar. JUnit is used by
the 3D fixture class. Repeat with -da and compare corresponding files.

```sh
CP=$(cat validation/java/target/cp)
mkdir -p "$WORK"
javac -proc:none -cp "$CP" -d "$WORK" validation/differential/Uniform{Sweep,Groups,Boundary}.java validation/java/src/test/java/RootedRingTest.java
.cache/comparison/bin/python scripts/uniform_sweep.py | java -ea -cp "$WORK:$BUILD:$CP" UniformSweep >"$WORK/words.tsv"
.cache/comparison/bin/python scripts/uniform_boundaries.py | java -ea -cp "$WORK:$BUILD:$CP" UniformBoundary >"$WORK/controls.txt"
.cache/comparison/bin/python scripts/uniform_sweep.py "$BEFORE/words.tsv" "$AFTER/words.tsv"
java -ea -cp "$WORK:$FIX:$CP" UniformGroups
.cache/comparison/bin/python scripts/uniform_boundaries.py | java -ea -cp "$WORK:$FIX:$CP" UniformBoundary candidate >"$AFTER/full.txt"
cmp "$BEFORE/controls.txt" "$AFTER/full.txt"
```
