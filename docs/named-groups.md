# Named groups and structure metadata

[NamedGroupTest](../validation/java/src/test/java/NamedGroupTest.java)
exercises NamedSubstituents and StructureInfo. Run
`python3 scripts/project.py test-java` against the pinned Java sources.
The editor checks atom labels first, then calls identify for a completion
and getSubstituent for insertion. A missing prefix returns null. Ambiguity
returns the empty string. Hyphens are ignored. A fresh structure is returned
on each successful lookup.

## Expectations

Each attachment has one atom of atomic number zero. Attach to carbon and
compare with independently specified product SMILES, including the two
butyl isomers, cyclopropyl, phenyl, benzyl and benzoyl. For the coordinate-free
parser used here a null StereoMolecule.getIDCode is documented. Use an
explicit Canonizer for the round trip. Metadata keys, nulls, float formatting,
NaN omission and object identity are checked separately. Purity is a string.

## Investigations

- **names-001**. The historical [dictionary change](https://github.com/Actelion/openchemlib/commit/d2bb3725)
  replaced an allyl IDCode by the string Al. This raises an array bounds error
  in the decoder. The previous entry gives three carbons and one attachment
  point. Methyl attachment gives 1-butene. The separate aluminium label is
  untouched.
- **names-002**. The same change used commas for two synonym pairs. Direct
  lookup misses all four names. Use the semicolon already used by the other
  entries. Literal comma strings cease to be keys. Compare nitromethane and
  neopentane after attachment. Nine other pairs retain their behaviour.
- **names-003**. The Turkish locale maps uppercase I differently. Verify
  full and partial lookup of I-PROPYL and restore all locale defaults in
  a finally block. The candidate normalizes with Locale.ROOT and uses class
  initialization to publish the whole map. The prior lazy implementation
  assigned a shared TreeMap before filling it. In a separate stress probe,
  eight workers were released at a barrier to look up Xyl in each of 100
  fresh class loaders. Missing values and exceptions were seen on the pin.
  Some comparison runs timed out. All 800 lookups succeeded on the isolated
  change and again on the cumulative build. Scheduling is variable. Only
  the deterministic locale discrepancy is used as the failure witness.
