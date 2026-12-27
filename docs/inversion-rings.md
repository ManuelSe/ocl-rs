# Inversion symmetry in substituted rings

[InversionRingTest](../validation/java/src/test/java/InversionRingTest.java)
checks whole-molecule chirality separately from canonical identity. Run
`python3 scripts/project.py test-java` after setup. The tetrahedral
configurations are synthetic. Ring coordinates exercise stereochemistry
without a claim about a stable conformation or an equilibrium geometry.

## chirality-004

The following two configurations have identical IDCodes. Both are
reported as `this enantiomer` with `cChiralityKnownEnantiomer` on
8b796f0e, 2026.12.2 and 4a80692d.

```text
[C@@H]1(F)[C@H](Cl)[C@H](Br)[C@@H](F)[C@@H](Cl)[C@H]1(Br)
[C@H]1(F)[C@@H](Cl)[C@@H](Br)[C@H](F)[C@H](Cl)[C@@H]1(Br)
```

The second SMILES inverts all six centres. Starting three positions
later around the same ring restores the first arrangement. Each centre
has four distinguishable ligands. For example at the first carbon,
F has highest priority, the path toward Br precedes the path toward Cl,
and H is last. The absolute assignments in order are R,S,R,S,R,S for
the first string. RDKit 2026.03.4 `rdCIPLabeler.AssignCIPLabels`
independently confirms the sequence. The structure is meso.

The Java geometry check does not require SMILES input. Use a regular
carbon polygon with 1.5 Å edges in the xy plane. Put each halogen
0.7 Å radially out and ±1.3 Å above or below the plane. This makes the
stereochemistry explicit in three dimensions. The ascending neighbour
order at every centre is predecessor, substituent, successor up to an
even permutation. With implicit H behind the centre, positive z gives
parity 2 and negative z gives parity 1. Test every sign assignment for
each cyclic labelling below.

| Ring size | Repeated block | Labellings | Sign patterns | Meso inputs | Other inputs |
| --- | --- | ---: | ---: | ---: | ---: |
| 6 | ABC | 6 | 64 | 48 | 336 |
| 8 | AABC and rotations | 24 | 256 | 384 | 5,760 |

A, B and C are distinct permutations of F, Cl and Br. Neither block has
a reflection symmetry. Each ring has only two label-preserving actions,
identity and a half-turn. Reflection through the ring plane flips all
signs. The half-turn undoes this exactly when opposite signs occur at
every opposite pair. Equivalently, spatial inversion maps every atom
to its partner. Thus the first half of the signs is free and the other
half is fixed for these meso inputs. Their drawings have no remaining
nonidentity stabilizer, giving 48/12 = 4 and 384/16 = 24 distinct meso
identities. The suite verifies these 28 IDCodes collectively, including
decoding and reclassification.

## Why the pin misses these cases

`CanonizerMesoHelper.findMesoFragments` seeds its mirror search with
equivalent neighbours of an atom or equivalent ends of a bond. Here the
only equivalent carbons are across the ring. The search misses the
inversion. `Canonizer.determineChirality` then classifies the specified
absolute centres as a known enantiomer. This differs from the incompatible
local mirror planes in [chirality-001](pseudo-stereo.md) and the repeated
arms in [chirality-002 and chirality-003](mirror-balance.md).

The isolated proposal adds a check only at this last classification step.
It covers connected saturated monocycles with even centre count, no bond
stereo, absolute configurations and two atoms per constitutional rank.
The rank exchange must preserve every bond, reverse every tetrahedral
configuration and leave no ambiguity in the rank order of neighbours.
The connectivity check excludes disconnected mirror pairs. Query
fragments, custom label or selection ranking and higher rank multiplicities
remain outside this extra check. This is a sufficient criterion with
linear auxiliary storage, leaving more general improper symmetries open.

**Import compatibility.** In V2000 with an unset chiral flag,
`MolfileParser` schedules `setToRacemate`. The existing
`StereoMolecule.validateESR` exempts meso structures. On the pin this
input becomes an AND group with `cChiralityRacemic`. With the corrected
classification the six centres stay ABS and the imported IDCode matches
that of the flag-1 drawing. This is an intentional change for affected
imports. The all-same-sign chiral control retains the AND group with
flag 0 and the absolute assignment with flag 1.

## Verification

All three methods passed on the unchanged pin and on the isolated fix
with only the `PIN` observation switch changed. The same checks passed on
the release and snapshot parents and their isolated fixes. The corrected
assertions on the unchanged pin fail `inversionPairs` and `v2000ChiralFlag`
only. The pin run with 14 other canonical, stereo, CIP, mirror, molfile
and related test classes passed 77/77 both before and after the change.

A separate paired capture on each build compared all 6,528 explicit
structures. Only the 432 expected chirality labels changed, from 262144
to 131073. IDCodes, graph index maps, atom parities and counts of stereo,
pseudo and absolute centres were unchanged for these absolute inputs.
The suite also exercises atom reordering, helper levels, carbon-13,
incomplete assignments, ESR, disconnected structures and query fragments.
The isolated correction awaits review. Keep the pinned observations.
