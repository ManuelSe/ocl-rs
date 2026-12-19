# Hydrogen and helper arrays · Java characterization

Run `python3 scripts/project.py test-java` and `python3 scripts/project.py verify`.
[HydrogenHelperTest](../validation/java/src/test/java/HydrogenHelperTest.java)
uses nine named JUnit methods at the [source lock](../upstream/upstream.lock).
These use explicit atom and bond tables unless a parser mode is under test.
All comparisons are exact. X values in permutation tests are integer position
tags in arbitrary coordinate units. Counts, atomic numbers, charge in elementary
charges, isotope mass numbers, bit flags and zero-based indices are discrete.

## State and mapping

[ExtendedMolecule.getAtoms](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L400)
requires valid neighbours. Cold and stale values are recorded solely for
compatibility. An O–H construction starts with two stored atoms, zero prepared
atoms. Preparing neighbours yields one relevant atom. Substituting D leaves the
old count visible until rebuilding yields two. The same distinction applies
to bonds. H mass changes invalidate all helpers. Carbon mass changes retain ring
information. Mapping metadata alone leaves helper status unchanged.
See [setAtomMass](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3343)
and [stereo preparation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java#L198).
Requesting parity also prepares CIP on this pin.

[Preparing neighbours](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3674)
moves suppressible H and its bonds to the tail. Record maps **before** that
call, as [SmilesParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L742)
does. For H–C–O–H entered in path order the old-to-new atom map is
`[2,1,0,3]` and bond map `[1,0,2]`. The boolean overload mutates its input
mask from `[true,false,false,true]` to `[false,false,true,true]`. A short mask
throws ArrayIndexOutOfBoundsException on this version.

The permutation check enumerates 4! atom orders × 3! bond orders for this
path, with distinguishable atom maps 100 through 103. Each predicted
permutation must be bijective. Check each new location against the input
element, X tag, mapping number and automatic/manual flag, then check both
ordered endpoints of every relocated bond and reverse bond lookup.
Independent valence check for neutral methanol with all single bonds:
carbon has valence four with O and one H drawn, leaving two implicit H.
Oxygen has valence two with both neighbours drawn. The canonical code must
match implicit methanol independently of insertion order and map numbers.

## Suppression boundaries

- [The atomic predicate](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3983)
  ignores map numbers. Isotopes, charge and custom labels disqualify H.
  Label assignment, repeated assignment and empty byte-array clearing
  exercise invalidation and no-op behaviour.
- [Topology filtering](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3923)
  retains isolated H, H₂, bridging C–H–C, double-bonded H and H bonded to Fe.
  Aluminium has a specific exception for single bonds. A zero-order metal
  ligand bond is counted separately. These are storage probes without any
  assertion that the stressed valences describe stable chemical species.
- [Fragment handling](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L4166)
  converts two simple H on a query carbon into exclusions of zero and one H.
  With hydrogen protection enabled the atoms remain explicit and that query
  mask stays clear. Deletion requires additional index accounting beyond the
  partition maps.
- [Explicit removal](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L4000)
  can drop a mapped natural H. H–O–D retains D and gains one implicit H,
  preserving water stoichiometry across repeated calls. In explicit parser
  mode the two mapped H on water survive parsing. Removal with valid 2D
  coordinates preserves identity for one tetrahedral fluoroalcohol and
  distinguishes its mirror.

The graph and helper methods share the AromaticityResolver dependency group.
The parser uses the SmilesAtomParser group. These tests exercise in-memory
operations. They do not establish behaviour for every SMARTS combination,
3D fragment, stereochemical environment or bond type. Independent review
is pending. No exception is approved.
