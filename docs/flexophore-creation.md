# Flexophore point construction and conformer controls

[FlexophoreCreationTest](../validation/java/src/test/java/FlexophoreCreationTest.java)
exercises [CreatorMolDistHistViz](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/generator/CreatorMolDistHistViz.java)
and [ConformerGeneratorStageTries](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/generator/ConformerGeneratorStageTries.java)
on 8b796f0e. The examples use synthetic geometries in ångströms.
The coordinate tolerance of 10⁻¹⁰ Å allows arithmetic roundoff without
any encoding step. Histogram bytes, memberships and flags are exact.

## Supplied conformations

- The terminal N and O of aminoethanol are at x = −0.5 and 2.
  Both have transverse radius 1.25 about the C–C axis. Rotating the
  oxygen through four quarter turns gives endpoint distances of 2.5,
  √9.375, √12.5 and √9.375 Å. With 80 half-ångström bins and a scale
  of 100 this gives **25, 50 and 25** at indices 5, 6 and 7.
  All other bins are zero. Reversal of the supplied list and a cyclic
  axis permutation with translation leave both compact and visual
  descriptors equal. A single member has a different distribution.
- The displayed coordinates come from the first conformer. The supplied
  set uses one shared molecule. On this path Java calls
  `Conformer.toMolecule()` for every pose, so the backing molecule ends
  with the last coordinates. This documented operation is recorded as
  an observation. The single-molecule path copies the input, and moving
  an input atom later leaves its point unchanged.
- In a three-point amino alcohol the point positions form a 3–4–5
  triangle. Original atom indices identify the vertices after
  canonicalization, including the two nitrogen points. The three edges
  occupy bins 6, 8 and 10. The compact and visual interfaces use the
  caller's output buffer, unit weights and no mandatory points.
- Distances just below, at and above 0.5 distinguish the first two bins.
  The last bin includes 40. The next representable double above 40
  and unequal coordinate list lengths cause exceptions. The first-bin
  relative distance is zero. The proposed change to the last-bin relative
  scale is covered separately in [cluster tests](flexophore-clusters.md).

## Graph and coordinate conventions

Carbon attached to a heteroatom is removed from a group if no adjacent
carbon belongs to that group. The same atom survives with an adjacent
carbon present. The exocyclic nitrogen in the supplied aminodiazine
pattern is removed, while the aniline control is unchanged. These are
Flexophore-specific rules. Masking accepts entire groups only, including
the case of an incomplete phenol ring with a retained oxygen point.
The placeholder histogram before generation has a one in every bin.

Two specified groups of unlike atoms have arithmetic centers (1, 2, 3)
and (4, 6, 3). Their 5 Å separation gives bin 10. A second coordinate
sample must append to each group and leave its first position intact.
The augmented molecule contains one labeled center atom per typed
group member. The source indices, interaction types, flags, elements
and complete group membership are checked independently.

## Generated controls

`DescriptorHandlerFlexophore` routes generated structures, supplied molecules
and supplied conformer sets through different creator entry points.
`DescriptorWeightsHelper` calls the subgraph selector. The tests use fresh
generators for independent samples. The shared instance is checked only
for identity. The stage wrapper starts with seed 123456789 and the default
creator requests up to 200 conformers. No absolute generated pose is
prescribed. The single-pose bin is derived geometrically from the returned
coordinates. Standardized and direct aminoethanol paths agree. Zero
requested samples raise `ExceptionConformationGenerationFailed`.

Filling placeholders agrees with full creation. For this three-state
example, rounding three percentages independently permits a total of
99 through 101. The output list records one generation attempt at a time
and may be empty after exhaustion. `isOnlyOneConformer` is checked only
for the documented multiple-conformation path with multiple possible
states and a single requested result.

## flexogen-001 · Optional coordinates and cancellation

The stage API explicitly permits a null coordinate list. On the pin the
list is cleared unconditionally before generation. Separately, a cancelled
first attempt can trigger a new seed and the replacement generator loses
the thread master. Changing strategies also replaces the generator.

Six independent assertions cover no list, initial cancellation, explicit
reseed, strategy change, creator reuse and cancellation during histogram
setup. With cancellation always requested, aminoethanol still returns a
conformer with four heavy-atom coordinates on the pin. Existing placeholder
histograms are overwritten. Resetting the stage and removing the thread
master allows ordinary generation on both builds.

The proposal retains the controller across generator replacements, polls
before retries and coordinate transfer, and handles an omitted list.
Failed initialization clears stale single-result state. Histogram filling
leaves the prior bins intact if no pose was obtained. Extra polls can
affect stateful controllers. Partial ensembles, time limits and sampling
preferences are unchanged. The proposal is pending review.

## Verification

Run JUnit Platform Console with Java 21, `-ea -Djava.awt.headless=true`,
the compiled tests and the library on the classpath, and
`execute --select-class FlexophoreCreationTest`.

- All nine pin characterizations passed on the pin, 2026.12.2, parent
  4a80692d and the prior combined build c76ab9e9. Only
  `optionalOutputAndCancellation` failed corrected expectations on the
  pin, parent and prior combined build. All six subchecks failed there.
  Both patched overlays passed all nine corrected tests.
- Additional runs with one and four active processors passed on the pin
  and patched combined build. The 41 existing HistogramGraphTest and
  MolDistHistVizHelperTest cases passed on the pin and isolated patch.
- The Java 8 example printed true then threw on the parent, and printed
  false then true on the fix. A separate 18-case probe exercised hexane,
  1,3-propanediol and isopropanol with normal and omitted output and four
  cancellation paths. All 12 cancellation attempts returned no conformer
  after correction and all six generation controls succeeded.
- Nine temporary expectation changes failed all nine tests, covering
  group selection, mask count, center count, triangle edges, ensemble
  frequencies, upper endpoint, coordinate counts and cancellation.
  The focused Evidence scan found 79 public targets including 42
  previously unmapped calls. Full integration is checked separately.
