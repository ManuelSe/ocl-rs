# Molecular graph state and mutation

[GraphStateTest](../validation/java/src/test/java/GraphStateTest.java) runs against
the [locked source](../upstream/upstream.lock) on 2026.12.1. The tests use
zero-based indices before and after each explicit mapping. Counts, bit masks,
integer charges in elementary charges, isotope mass numbers, flags and IDCodes
are exact. Coordinates serve only to avoid or deliberately create collisions in
Java's input coordinate units. The sole coordinate equality check verifies a
copy retained the original double exactly.

## Source and preconditions

[Molecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L711)
owns primary state. [ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3631)
prepares neighbours and rings. [StereoMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L198)
can reuse a cached Canonizer after parity preparation. These classes are in the
AromaticityResolver dependency group. Tests explicitly prepare helpers or
invoke getIDCode before reading derived fields. The cache probes deliberately
compare primed state with a rebuild. The graph operations require no explicit
parameter files. Static analysis cannot exclude indirect loads.

[ScaffoldHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ScaffoldHelper.java#L57)
uses bulk deletion. [MMP](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMP.java#L222)
uses fragment stripping. Downstream callers must respect both index compaction
and changes to formal charge.

## Independent expectations and pinned conventions

- **exhaustiveChainCuts** starts with nine labelled carbon positions. At step
  i from 0 through 255 the edge mask is i XOR (i shifted right by one).
  Bit k represents the single bond from k to k+1. Each transition changes
  exactly one edge. Every subgraph is a forest, so E edges imply 9−E components.
  Carbon tetravalence implies 4−degree implicit H per vertex and 36−2E in
  total. Check adjacency, degree, component labels, cache invalidation and
  fresh reconstruction via explicitly separated SMILES. This is 256 labelled
  states and 255 edits in one test. Different states can be isomorphic.
- **chargeMassAndRadicalEdits** checks ammonia, ammonium, nitrogen-15 and
  methyl radical. Protonation adds one H and one positive charge. Removing
  one H atom from methane leaves three bonds and an unpaired electron.
  Each reversal must recover the original identity.
- **bondOrderAndRestoration** checks the carbon pair at orders one through
  three, requiring six, four and two implicit H. **explicitSulfurValence**
  requests valence four and then restores default valence two. These are
  valence bookkeeping tests with no stability prediction.
- **validationFailuresAndRepair** uses tetrafluoromethane, then a fifth F
  overlapping C, then a separated fifth F. [Validation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3192)
  checks geometry before valence. A trial using a very long bond enlarged
  the distance cutoff and also triggered the geometry guard. The final
  fixture uses one unit along z. Deleting the fifth F restores valid CF4.
  Six singly bonded F exhaust sulfur's valence in SF6. Java's rejection
  of isolated chloride as unbalanced is an API policy.
- **saltFragmentChargeAndMapping** follows [fragment stripping](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L1243)
  from sodium acetate to neutral acetic acid, mapping old indices to
  [-1,0,1,2,3]. **metalConnectivityModes** checks Fe with two N ligands,
  three components excluding coordination edges and one including them.
- **stableDeletionAndCompaction** deletes O from CCONCF and then removes the
  two ends and the remaining N–C link. **deletionReducesOppositeCharge**
  tests the [documented deletion rule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L1958)
  on nitromethane. Removing singly bonded negative O neutralizes its positive
  N neighbour. These are editing conventions, not proposed reactions.
- **emptyClearAndReuse** includes invalid labels, self-loop rejection and
  state reset. **copyIsolationAndAppendMapping** checks constructor, compact
  and destination copies with independent edits of coordinates, map number,
  isotope, label and connectivity. Appending to N#N shifts indices by two.

## Reproduced discrepancies awaiting review

1. **duplicateBondUpgradeLeavesCachedSingle** primes the IDCode of CC and
   calls addBond(1,0,cBondTypeDouble). The [existing-edge branch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L778)
   changes bond type without clearing helper flags. After requesting CIP the
   direct order is two, the neighbour order is one, H count is six and the
   IDCode still matches ethane. Explicitly invalidating cHelperCIP and
   rebuilding gives four H and ethene identity. The separate bond order
   test expects the correct result through setBondOrder.
2. **abnormalValenceLeavesCachedIdentity** primes S then calls
   [setAtomAbnormalValence(0,4)](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3183).
   The H count becomes four while the IDCode remains the original divalent
   code. Explicit invalidation restores agreement with sulfur constructed
   directly at valence four.

Both characterizations fail on a changed outcome to trigger investigation.
Neither is an approved scientific deviation. Effects across other versions,
unrelated setters, query fragments, unusual metals and concurrent edits
remain unclassified.

## Reproduction

Run python3 scripts/project.py verify. During isolated development, all 13
graph methods and eight Bootstrap methods passed without skips. A scratch
copy of the test class also detected three input mutations individually
by assertion failure. Replace the edge endpoint k+1 with (k+2) modulo 9,
the nitrogen charge +1 with −1, or the first order-two edit with order one.
The scratch probes do not measure upstream mutation coverage.

## Additional graph-002 controls

The same pinned test checks the plain-H partition after setting explicit
valence one, then returning to the default, at neighbour, ring and CIP levels.
Compare warm identities against copies for carbon, nitrogen, phosphorus and
sulfur. A cold carbon valence-two build also checks the singlet flag and IDCode
round trip. Out-of-range values leave the carbon unchanged. The release
and snapshot contain [PR 189](https://github.com/Actelion/openchemlib/pull/189)
and pass the corrected expectations.
