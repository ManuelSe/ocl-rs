# Molecule construction and extended graph predicates

`GraphConstructionTest` exercises the thirteen previously unentered public
Molecule and ExtendedMolecule signatures in the local API scope. It also
calls inherited methods on their declaring types. The two base classes and
the StereoMolecule subclass have different helper and copy behavior.

## Geometry and state

A simple carbon cycle of size n with k double bonds has n distinct vertices,
degree two everywhere and 2n−2k implicit hydrogens. All edge lengths must
match the intended scale. The existing shared edge determines the scale
when a ring is added to a bond. Tests cover editor coordinates, reversed
bond directions, 32 alkene projections, spiro addition and rejection at
occupied sites. The angled substituent overload is used by SARScaffold.
The root-to-first-atom vector has components L sin θ and L cos θ. NaN keeps
the original orientation. The method moves the supplied substituent.
These tests use one unlabeled attachment and check which end owns a wedge.
They do not extend the earlier [Markush](markush-enumeration.md) work on
parity transfer.

The query and helper controls remove excluded neighbors, compare explicit D
and heavy counts, adapt bond options and switch tautomeric aromaticity on
and off again with a pyridone and three controls. The compact copy has
independent atom storage. `getChiralText` on the base ExtendedMolecule returns
null. The deprecated clear alias and low-level construction methods are
tested with initialized storage. Helper validity is restored only after
setting an unchanged atom count. Writing CIP and chirality fields here
checks storage alone.

All 118 elemental numbers are checked against the documented or historical
sets. The static organic policy includes Ge while the whole-molecule list
omits it. Relative to the method comments the alkali and alkaline earth
lists also include Fr and Be/Ra respectively, the chalcogens include Po,
and halogens include At. These controls characterize OCL conventions.

## Provisional findings

- **moledit-001, scaledRings.** A requested bond length of 1.5 gives one
  atom and no bonds on a saturated ring, or an invalid bond index on an
  aromatic ring. The absolute snap tolerance of four includes the preceding
  vertex. Commit 9f7208c0 added the length arguments for UI scaling.
  GenericEditorArea uses the molecule's average when present. Its fallback
  uses the usual 24-unit scale. No minimum length is specified. Capping
  the snap tolerance at half the actual edge length preserves the existing
  threshold from eight units up.
- **moledit-002, sharedAlkene.** Adding a benzene ring to an isolated
  C=C at the default scale produces four double bonds, giving C6H4. Begin
  with a single bond when the shared bond is already double. This retains
  the existing edge and gives C6H6. Test direct bond orders and hydrogen
  inventory because aromatic rendering can hide the difference.
- **moledit-003, multipleBondSelfMatch.** The documented amide, thioamide
  and amidine predicate accepts a nitrile, simple imine and N₂. The bond
  is being used as its own neighboring multiple bond. Skip that comparison
  and retain the imino bond of an amidine when the carbon has a second
  nitrogen. The existing broader heteroatom rule, including sulfonamides,
  is preserved. No production callers were found for this predicate.

## Checks

Offline Maven `-Dtest=GraphConstructionTest test` passed 12/12. JUnit
Console reproduced the committed observations twice on 8b796f0e and once
each on 2026.12.2 and 4a80692d. The isolated `PIN = false` copy failed
the three named tests on all parents. Applying each correction separately
on pin and snapshot changed only the associated test. The combined builds
passed 12/12 corrected tests. Each Java 8 example ran on all parents,
isolated pin and snapshot and combined snapshot. Reversing the two ring
patches gave identical sources.

A separate sweep on both combined builds covered 6,734 starts per build
across 13 lengths from 0.1 to 48, ring sizes three through eight, 32 angles,
both bond directions and fusion at each edge of benzene. All checked
dimensions, ring bonds and hydrogen totals passed. Arbitrary collision
handling in crowded drawings is outside this evidence. Accepted outputs
are unchanged and independent review remains pending.
