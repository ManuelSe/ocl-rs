# Racemization of atom centers

`RacemateStateTest` covers the deferred request in `Molecule.setToRacemate()`
and its consumption by `StereoMolecule.ensureHelperArrays()` and
`validateESR()`. The legacy IDCode reader and the MDL reader use this request
for formats where absolute stereochemistry was left unspecified. The setter
documents conversion of absolute centers. It should preserve the relative
configuration of those centers and any groups already present.

## Independent expectations

A pair of distinguishable centers has four assignments. Inverting both
together makes two enantiomer pairs. Permitting either center to invert alone
admits both pairs. The V2000 chiral flag distinguishes the single absolute
configuration from the racemic pair in this restricted example.

For four chemically distinguishable sites, each is assigned one of three
roles, absolute, shared AND or shared OR. All 16 configurations are tested
under each of the 81 role assignments. After conversion every occupied role
can be flipped as a unit. Flipping all bits in each role until its highest
bit is clear gives an independent representative. The resulting partition has
16 divided by two for each occupied role, and the AND and OR types are
checked separately. A repeated conversion should preserve that partition.

## racemate-001 · provisional upstream discrepancy

On 8b796f0e a warm same-level helper request can keep the previous single
enantiomer and its chiral flag. A forced rebuild consumes the request but
splits old AND groups and combines OR members with absolute sites. Of 81
role assignments, 59 give an incorrect class count. Another forced conversion
changes 1,152 of 1,296 IDs. The committed tests characterize these outcomes
with `PIN = true`. The alternate assertions exercise the independent contract.

The isolated proposal invalidates stereo on request and assigns one fresh
AND group to previously absolute atom centers. Each half alone fails one
of the two regressions. Together they remove both discrepancies. The scope
includes tetrahedral and allene centers. Bond-based axial stereo and inputs
exceeding ESR group capacity remain outside this result.

## Checks

- Maven `-Dtest=RacemateStateTest test` passed six tests. JUnit Console
  reproduced the observations against pin, 2026.12.2 and 4a80692d.
- With `PIN = false`, warmRequest and relativeGroups failed on all three
  originals. All six passed with the proposal on pin and snapshot and
  alongside the earlier stereo edits on snapshot. The standalone example
  printed false twice on the three parents and true twice on these builds.
- A separate parity-only IDCode check agreed with cold geometry on 1,600
  inputs per build on pin and proposal. Adjacent stereo and format suites
  passed 79/79 on both. The combined reader, writer and racemate corrections
  passed 16/16 focused tests. Accepted outputs are unchanged.
