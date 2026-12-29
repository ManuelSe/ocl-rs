# Ranking more than one OR group

Canonical identity should not depend on the numeric names of relative
groups. Molecule.setAtomESR defines membership by type and number.
The comment on Canonizer.canRecursivelyFindCanonizedParities also
explicitly rules out use of the original labels as ranking information.

## Minimal case

Use the literal SMILES in OrGroupRankingTest. The two labelled pairs are
atoms (1, 9) and (3, 13). Each pairs a different stereocentre on the
iodinated side with one of the two fluorinated arms. Exchange the OR
group numbers 0 and 1 without moving an atom or reversing a configuration.

On the reference pin, 2026.12.2 and 4a80692d the two IDs differ.
Re-encoding the second ID after reading it with IDCodeParser gives
the first. With only the proposed correction, both are the first ID.
The group partition is checked at every helper level used in the
regression. No explicit preparation, neighbours, rings, parities, CIP
and both symmetry options give the same conclusion. The corresponding
AND controls agree with each other and remain distinct from OR.

In compileESRGroupMembers the OR list is built from the previous AND
list for the same number. The earlier OR members disappear from the
temporary ranking input. The proposed correction appends to the OR
list. No change is proposed to the serialized format. Stored keys may
nevertheless change, so existing indexes need separate review.
The local rating for canonical-008 is S3-A. This is a demonstrated split
in canonical identity. A merger of two different structures was not shown.

## Perturbation checks

Compile validation/differential/ReviewMirrors.java and OrGroupPaths.java
together against the jar under test. Run OrGroupPaths with assertions
enabled, passing observe to retain rows on a failing build. Without an
argument it requires one stable ID per series and no re-encoding changes.

Five drawings include a tertiary amine, an amide and three alcohol
variants. For each use all three partitions of four centres into pairs
and four assignments of AND and OR types. Each series covers 12 orders
and both label assignments. No equivalence across series is assumed.

| Build | Series with a split out of 60 | Unstable rows out of 1,440 |
| --- | ---: | ---: |
| Pin, 2026.12.2, parent and combined before this change | 10 | 95 |
| Isolated change and combined after it | 0 | 0 |

All 95 changed rows had two OR groups. Each new ID matched the
corresponding original re-encoded ID. Every other row stayed byte
identical. Output digests are
`9c7ffbaab8024d4e92b4d27a5f1e97b9db3ba7519b90c17155b29d8b7ba6f18b`
before and
`f19767e42d0374b2a97bc97d2e7c1f7e7c801797c62bd45846719fe017daaaf6`
after. The combined build includes the pending relative configuration
and biaryl changes. This check does not establish general invariance
for nested mirror fragments or other shapes of enhanced stereo groups.
