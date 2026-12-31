# Relative identity when every member is a biaryl axis

This extends the [mixed-axis investigation](mixed-axis-identity.md) for
canonical-007. The combined proposal supersedes the initial candidate. The
committed tests still record the unchanged Java implementations.

## Contract and history

`Molecule.setBondESR()` specifies relative configuration among atoms and
bonds sharing an ESR type and number. The comment above
`Canonizer.canNormalizeGroupParities()` describes using the highest-ranked
atom or bond to orient a group. A TODO for BINAP parities dates to upstream
1f049dc9. The optional `DISTINGUISH_RACEMIC_OR_GROUPS` mode in 58f7f8bf
preserves the drawn OR orientation. These sources support normalizing a pure
AND group and an ordinary OR group while keeping the optional mode distinct.

A single AND axis represents a racemic pair and has one identity. Two
distinguishable axes sharing one group have two possible relative
configurations. Two independent groups give one mixture of four forms.
Absolute axes and OR groups in the distinguish mode retain all four
orientations. The oracle chooses the smaller bit pattern under independent
whole-group flips and checks equality **and** inequality of the resulting
classes. Numerical ID values are never used as scientific expectations.

## Observations and correction

`BondAxisIdentityTest` exercises 112 starts, including shuffled atom and bond
orders, sparse names, single and multiple groups and repeated components.
The pin produces distinct IDs for both orientations of a single racemic axis.
Two distinguishable axes give four IDs even when both can be inverted together.
OR assignment follows any ring rebuild because the pin can otherwise lose
the OR bit. OR copy and decode controls were run separately on the newer
snapshot with the earlier axial flag correction.

The combined proposal propagates the atom orientation in mixed groups.
For groups without atom centers it uses the highest ranked axis only when
every axial site has a distinct higher endpoint rank before stereo ranking.
The inversion is applied consistently to ranking, canonical copies and IDs.
The original mixed controls still distinguish flipping one member from
inverting the entire group.

When axes share a constitutional rank, an inversion may change the order
that was used to choose it. An unrestricted trial introduced new permutation
failures on repeated identical biaryls. The combined proposal leaves the
previous treatment of axis-only groups in these molecules unchanged.
`repeatedComponentLimit` retains a known unresolved example. Two identical
isolated axes in a shared AND group give different IDs after joint inversion
of the two like-oriented members. This remains a limitation. General group
ranking, V2000 conversion and IDCode capacity above eight groups of one
type are outside these claims.

## Verification

- Offline Maven `-Dtest=MixedAxisIdentityTest,BondAxisIdentityTest test`
  passed 11/11. Console runs reproduced the pin twice, 2026.12.2 and
  4a80692d. The seven independent failures with `PIN = false` are
  `MixedAxisIdentityTest` methods `sharedGroup`, `mixedAllene`,
  `threeSites`, `copyAndDecode` and `BondAxisIdentityTest` methods
  `singleAxis`, `jointAndIndependent`, `orGroup`.
- The corrected expectations passed 11/11 on patched pin, patched snapshot
  and snapshot with canonical-002 through canonical-006 and racemate-001.
  The Java 8 example changed from true, false, false to false, true, true.
  Adjacent suites passed 85/85 on patched pin. The 64-start mixed racemate
  boundary sweep passed with both fixes on pin, snapshot and the full stack.
- A separate snapshot sweep covered 4,608 distinguishable three- and
  four-axis starts with ethylene linkers or disconnected components,
  both OR modes, group relabeling, shuffled order, copies and decoding.
  All matched the independent class partition. For 3,456 repeated-axis
  starts the IDs, final atom ranks, copy IDs and decoded IDs matched the
  earlier mixed candidate byte for byte. This last comparison checks
  preservation of behavior, including the unresolved cases above.

The finding remains provisional pending independent review. No accepted
data or upstream files were changed.

## December 31 follow-up

The limitation in [PR 313](https://github.com/Actelion/openchemlib/pull/313)
is now exercised by the [repeated axis panel](axis-counts.md). The
pinned expectation remains unchanged. The corrected expectation in
`repeatedComponentLimit` requires joint inversion of the two like
axes to preserve identity and a single inversion to change it.
The first proposal alone still fails this additional assertion.
