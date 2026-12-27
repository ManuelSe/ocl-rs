# Attached hydrogen atoms in automatically detected SMARTS

[SmartsHydrogenTest](../validation/java/src/test/java/SmartsHydrogenTest.java)
uses original queries and neutral targets. Run
`python3 scripts/project.py test-java` after registration. The default
mode in the test's query comparisons is `SMARTS_MODE_GUESS`. The
explicit SMARTS mode provides a separate implementation control.

## smiles-011 · Minimum hydrogen count

`[#8][H]` requires an oxygen bonded to at least one hydrogen.
Methanol and water qualify. Dimethyl ether and formaldehyde have no
hydrogen on oxygen. In `[H][#7][H]` both attached hydrogens are needed,
so ammonia and methylamine qualify while dimethylamine and
trimethylamine do not. Methane and ethane contain a carbon bearing
at least three hydrogens. No carbon in cyclopropane or ethene does.
These counts can be inferred from bond order and normal neutral
valence independently of either parser mode.

The unchanged parser identifies the atomic-number predicate as SMARTS
and returns a fragment. In guess mode the attached H atoms are removed
without recording their lower bound. Before SMARTS detection, a
bracket atom with no H count is provisionally marked as having zero
implicit hydrogens for SMILES. A later SMARTS branch ignores that
marker but skips the code that processes explicit H neighbours.
The proposed change ignores the provisional marker for representable
minima so that those neighbours are counted by the existing logic.

The `attachedHydrogen` test checks query bits and actual substructure
matches in both traversal directions, including an any-bond query,
an exclusion and two labels for the same element. The expected
minimum is encoded by excluding all smaller counts. Separate controls
check exact counts in `[#8H0]`, `[#8H1]` and `[#8H2]`, an unrestricted
oxygen, explicit hydrogen mode, D and T labels, forced SMARTS and
reuse of the parser for ordinary SMILES. No change is proposed for
compound predicates combining an exact bracket count with additional
hydrogen neighbours.

## Interaction with smiles-010

The [atom-list proposal](smarts-guess.md) changes detection. The
hydrogen issue is reproducible independently with `[#8][H]` even
before that proposal. When `[O,O][H]` or `[n,N][H]` is recognized as
a query, the list can collapse to a single atomic number and leave
the provisional hydrogen marker in place.

In a separate local comparison of 15 targets, the atom-list change
alone enabled three correct and three incorrect matches for
`[O,O][H]`. The incorrect matches were dimethyl ether, formaldehyde
and dioxygen. For `[n,N][H]` it enabled two correct and two incorrect
matches. Trimethylamine and acetonitrile were the incorrect matches.
The two changes together preserved the intended methanol and
methylamine matches and excluded those five incorrect matches.
Apply the hydrogen correction first to avoid the intermediate result.

A supplemental local comparison used 28 bracket forms with 20
neighbour strings in both orders and five parser configurations.
The 5,600 invocations include duplicates and unsupported inputs.
Exception classes were compared for rejected inputs. Applying
smiles-011 on top of smiles-010 removed the 32 remaining differences
between automatic and forced modes in that sample. Strict parsing,
forced query graphs, 2,660 ordinary parser-reuse invocations and
840 reaction invocations were unchanged. These comparisons measure consistency.
The hand-counted examples establish the chemical direction.

## Four-hydrogen boundary

The target search buckets are 0, 1, 2 and 3 or more. A lower bound
of four cannot be represented by this mask. For
`[#6]([H])([H])([H])[H]`, guess mode leaves the mask empty, accepting
both methane and ethane. Forced SMARTS excludes all four buckets and
rejects even methane. The first draft inherited this false negative
in guess mode. The revised proposal leaves both four-H observations
unchanged. The `fourHydrogens` test records that known limitation.
Neither result is a scientific expectation. Handling four separately
would require an independent decision on representation and matching.

## Verification

The pin 8b796f0e, release 2026.12.2 (fca222ea), snapshot 4a80692d,
isolated smiles-010 (6a800a66) and cumulative merged208 (74707040)
were each checked before and after the isolated parser change.
The five tests were run with both the pinned and corrected assumptions.
All 20 runs had the expected pass and failure sets. Only
`attachedHydrogen` changed. All ten standalone example runs matched.
The five neighbouring SMARTS detection tests passed with the relevant
expectations on every build before and after the change. On the pin,
the additional four neighbouring parser suites brought that check to
43/43 before and 43/43 after the correction.
