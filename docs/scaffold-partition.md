# SAR scaffold partition and exit vectors

`ScaffoldPartitionTest` covers all three `CoreBasedSARAnalyzer.setMolecule`
overloads with valid query coordinates. The object path, the object path with
a long fingerprint and the IDCode path with coordinates and a fingerprint
are exercised separately. Query matches are unique. A missed row returns
zero and leaves its data null. The two matched object paths turn the matched
atoms into attachment markers in place during `SARMolecule.buildSubstituents`.
The tests pass disposable copies. No ownership guarantee is inferred.

## sar-001

The algorithm introduced in `a53bee49` groups rows by their extracted core.
Exocyclic double or triple bonds are distinguished by marking the atom of the
core from which they leave. Under this policy, `NC=O` and `O=CN` must share
a scaffold. With an N–C query, `CN=O` differs because the double bond leaves
N instead of C. With unchanged input order, replacing O with S in `NC=O`
changes the substituent at the same site and preserves the scaffold.

The mapping from molecule atoms to core atoms is converted to canonical
indices before the markers are put on the original core. For object input,
the two spellings of formamide produce two scaffolds. Formamide and
nitrosomethane are grouped together even with IDCode input. The candidate
delays the index conversion until the key has been calculated. Mapping for
the canonical core, exit vectors and substituents is retained.

The three linked methods are `externalPiBonds`, `distinctSites` and
`siteOrderPartition`. The last groups 30 targets by the site and order of
the outgoing multiple bond, including a class for single bonds alone.
Every target is used in both atom orders. For each input path, the N–C,
F–C and F–C–C series have 22, 18 and 20 rows. Their 231, 153 and 190 pairs
give 1,722 same-or-different decisions over the three paths. The unchanged
pin disagrees on 184. The correction agrees throughout.

A separate local sweep over 30 small targets, all their atom permutations
and forward and reverse bond order gave 4,176 rows in 90 analyses. The
unchanged pin and snapshot split a single identity in 44 analyses. The
isolated change kept a single scaffold in all 90 and zero varying groups
in each. The 552 target pairs from [atom-list valence](atom-list-valence.md)
retained their previous SAR outputs. Maven passed all nine pinned tests.
On 2026.12.1, 2026.12.2 and 2026.12.3-SNAPSHOT, the three independent
expectations fail before the fix. The corrected suite passes on the
patched pin and snapshot. The combined snapshot passed 47 tests across
six classes with earlier graph, stereo and atom-list proposals.

## Neighbor order and stereochemistry

`SARScaffold.getExitVectorAtom` uses topicity for distinguishable positions.
The two enantiomers of CHBrClF give two changing slots at the carbon of an
F–C query. Reordering a single enantiomer while preserving its configuration
gives none. When no topicity is available, `SARScaffoldGroup` documents an
index among the non-core neighbors as the fallback. This convention is
observable even with an ordinary carbon query and no atom lists.

For `FC(Cl)(Cl)Br` versus `BrC(Cl)(Cl)F`, the two object paths report two
varying slots and the IDCode path reports zero. The reverse tradeoff appears
for `FC(Cl)(Cl)Br` versus `FC(Cl)(Cl)C`, where object input keeps the two
constant chlorines aligned and IDCode input reports two varying slots.
A separate comparison of 4,608 pairs with two constant branches and one
changing terminal atom gave one varying slot throughout with aligned object
input. After canonical encoding, 1,512 pairs had two varying slots and 504
had three. Canonicalizing all inputs would therefore change assignments
even for a one-site series. This is recorded as a policy boundary. No
change to stereochemistry, neighbor assignment or the number of exit
vectors is proposed here.
