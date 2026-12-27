# Direct subreaction search

[SubreactionTest](../validation/java/src/test/java/SubreactionTest.java)
checks [SRSearcher](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/SRSearcher.java)
and the two specialized SSSearcher instances it uses.
[ReactionSearch](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/ReactionSearch.java)
supplies encoded targets and query objects. Exercise both representations
on each side, both object overloads, both match overloads and reuse after
`stop()`. Run `python3 scripts/project.py test-java` after registration.

## Independent expectations

* A mapped C–O single bond changing to C=O must keep its endpoints.
  Methanol, ethanol and a secondary alcohol supply positive contexts.
  Reversal, missing counterpart maps and a changed element reject.
  For two methanols mapped as (1,2) and (3,4), oxidation at (c,o) is
  possible exactly when o = c + 1. Permute the reactants and cross
  the product oxygen assignments. Even when both products have the
  required local atom features, crossed bonds must fail.
* Include mapped formation and cleavage, a minimum substitution
  requirement, an excluded chlorine and a product bond order list.
  Atom maps need only agree within a reaction. Map numbers can be sparse
  and the query can use different numbers from the target.
* For methyl halide substitution with hydroxide, each of carbon,
  halogen and oxygen occurs once on each side. The query and target
  independently map any subset of these atoms. A hit requires matching
  halogens and all query maps represented in the target. There are
  8 × 8 × 2 × 2 × 2 = 512 combinations with reversed component order.
  For each element the permitted mapping states are absent in both,
  target only and present in both. Thus 3³ × 2 equal halogen choices
  × 2 orders = 108 expected hits.
* Real FragFp descriptors are compared with direct hits and misses.
  Synthetic eight-word arrays isolate each screen at both ends of the
  bit range. Passing both screens still requires a valid embedding.
  With any missing array, the pin bypasses both screens.
* Single participants passed as a query become fragments in place.
  Multiple participants are merged into buffers and the original
  molecule flags are preserved. Compare with explicit merged copies.
  Replace query and target repeatedly after hits, misses and invalid inputs.

## Pending review

Three differences affect pin 8b796f0e, release 2026.12.2 (fca222ea)
and snapshot 4a80692d. The tracked PIN assertions retain the observed
behavior. A separate test copy checks the proposed results.

* **srsearch-001** (`oneSidedCode`). Object setters reject missing sides.
  After decoding a reactant-only record, splitting attempts to read
  product zero. A product-only query also throws when its missing
  reactant is made a fragment. Check both side counts after decoding.
* **srsearch-002** (`emptyProduct`). A product participant with zero atoms
  is present but its underlying searcher clears the molecule or fragment.
  Feature setup then fails. Return false as for empty reactants.
* **srsearch-003** (`unmappedDelta`). For an unmapped query atom no
  correspondence exists from which to calculate a neighbor count change.
  The default zero is compared to the target's actual delta. Extra target
  maps on the leaving halogen or entering oxygen suppress 60 valid hits.
  The pin finds 48 of 108. Comparing deltas only at mapped query atoms
  recovers all 108 with no extra positives. Mapped atoms still require
  a target map and equal change. Unmapped query atoms already match
  mapped targets when degrees are unchanged.

**srsearch-004** (`productMode`) affects the release and snapshot only.
A fresh mass-sensitive search for `C>>C` in `C>>[13CH4]` correctly fails
on the pin. The final product search uses the default mode after features
have been prepared with the requested mode. Old caching retained the
requested features. Since the [search-001](search.md) correction, switching
back to default updates features and the isotope mismatch is accepted.
The same occurs for charge. Pass the requested mode into the final search.
The test has one expectation across versions. Every mode comparison starts
a fresh searcher to separate this from caller-driven mode switching.

## Boundaries

The pin accepts a mapped C–O cleavage query in
`[CH2:1](C)[O:2]C>>[CH3:1][OH:2]` where both atoms lose a neighbor but
the C–O bond survives. Disconnected substructure queries can generally
match connected targets. Whether all absent edges must also be absent
in a reaction embedding is unspecified. No change or binding expectation
is proposed for this case. Malformed or duplicate maps, asynchronous
interruption, stereo transformations and data source scheduling are
outside this panel.

## Verification

* JUnit Console ran 16 tests with assertions enabled for each of three
  builds, both expectation sets and six source states (original, four
  isolated changes, all changes). All 36 runs matched the expected named
  differences. The proposed expectations failed three tests on the original
  pin and four on each newer build. Each applicable correction removed
  only its own failure. With all changes all 16 passed on each build.
  Reverse patch order produced identical sources.
* The four draft examples were compiled with `javac --release 8` and
  run unchanged, individually fixed and jointly fixed on each build.
  All 36 outputs agreed. On the combined pin, 41 adjacent indexed search
  and reaction tests also passed.
* In a separate two-worker ReactionSearch probe the rows represented
  methyl bromide substitution with just carbon mapped, the same
  reaction fully mapped and a methyl chloride control. Query
  `[CH3:1]Br>>[CH3:1]O` initially found row 0 alone. With srsearch-003
  alone or all changes applied, rows 0 and 1 were returned. This held
  with and without real FragFp data on each of the three builds.
* JaCoCo 0.8.13 on the pin covered 211/211 lines and 142/152 branches
  in SRSearcher and 6/6 lines and 16/16 branches in its two anonymous
  matchers. Guard combinations remain uncovered. Local
  `python3 scripts/project.py verify` passed with temporary registration and
  regenerated inventory and review inputs. The Rust gate remains closed.
