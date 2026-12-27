# Stereo validation immediately after a mutation

`MutatorStereoTest` supplements the [mutation checks](mutator.md).
It examines the state returned by `Mutator.performMutation()` before
any postprocessing by the caller.

## mutator-008 · Stale stereo diagnostics

Deleting either side chain of `CC1C(Br)CCC1` leaves a monosubstituted
cyclopentane. The two paths around the ring from the remaining
substituted carbon are equivalent. No atom parity is needed.
Both former stereocenters have parity `None`, yet both have a stereo
problem flag. The first call to `validate()` fails. Invalidating only
`cHelperBitsStereo` makes the same structure pass without editing
its coordinates, bonds or configuration.

The source passes validation. Both sites are marked unknown by the
SMILES parser. The adjacent cyclopentane example has two true centers.
The 1,4-disubstituted cyclohexane control `CC1CCC(Cl)CC1` has two
pseudo parities. Both reproduce the error on a fresh parse, after
neighbor or ring preparation, and with parities, CIP or stereotopic
symmetry prepared. The failure is observed for both deletions under
all six preparations.

During stereo repair, `Canonizer.flagStereoProblems()` can flag
a declared unknown center that has lost its parity. The subsequent
`Molecule.setAtomParity()` clears the unknown marker for parity
`None`. The recorded problem can outlive that marker while the
stereo helpers are still considered valid. The proposal invalidates
only the stereo helpers when a problem is recorded at an atom with
no parity after mutation repair. The caller's next request recalculates
the diagnostics. No stereo warning is suppressed directly.

## Controls and scope

Both assigned ring configurations give valid monosubstituted products.
The remote tetrahedral and E/Z controls retain their configurations.
A separate unbalanced charge continues to fail validation. The
`lostCenters` and `alkeneConfiguration` assertions distinguish the
observed and corrected outcomes.

A separate local sweep covered rings of size 3 through 7 with a methyl
group and F, Cl or Br at every other position in turn. Unknown and
two assigned configurations were tested. Both possible deletions were
performed in each case. All 360 products matched the separately
constructed monosubstituted ring IDCodes before and after stereo
recalculation. Validation initially passed for 240 assigned inputs
and failed for all 120 unspecified cases. All 360 passed under the
isolated correction and the combined mutation proposals on both
the pin and the snapshot.

Run `mvn -f validation/java/pom.xml -Dtest=MutatorTest,MutatorStereoTest test`
with the pin configured. The 36 tests were checked on the pin
(8b796f0e), 2026.12.2 and the snapshot (4a80692d). The proposed
correction is awaiting review. The evidence covers this mutation
path and does not generalize to arbitrary stereo edits, enhanced
stereo or macrocycle scaffold changes.
