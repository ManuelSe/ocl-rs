# Interaction types, distance statistics and fitted functions

`InteractionStatisticsTest` verifies atom typing and pair potentials
on the pin `8b796f0e`, 2026.12.2 and `4a80692d`. The repository records
Java observations with `PIN=true`. The two changes below are separate
proposals awaiting review.

## Atom type fields

The overload taking an explicit group and flags is checked over
14 groups, three elements, four hybridization fields and four flag
combinations. The low seven bits identify the element. Hybridization
begins at bit 7. Bits 9–11 hold the neighbour field used by the text
formatter. The molecular typing path leaves it zero. Aromaticity and
stabilization occupy bits 12 and 13. The functional group ID starts at
bit 16. Every group string is checked against the enum and type formatter.
Both generic donor and acceptor use hydroxyl oxygen. The generic positive
site uses sp³ nitrogen and the negative site uses sp² carboxyl oxygen.

An 18-molecule panel assigns groups, hybridization and flags to specific
atoms by SMILES traversal. It covers nitro, ester, carboxyl, sulfonamide,
sulfonate, phosphonate, sulfoxide, sulfone, amide, amidine, guanidine,
aromatic tautomeric nitrogen, vinylamine and enol, plus benzene,
nitrile, ammonium and fluorine controls. Scalar and bulk assignment
are checked with ordinary hydrogens implicit and explicit. The labels
refer to the OCL typing scheme. They are not protonation predictions.

## interaction-004 · Explicit hydroxyl hydrogen

The doubly bonded oxygen of `CS(=O)(=O)O` changes from SO3 to SO2
after explicit hydrogen addition. On `CP(=O)(O)O` the PO3 group
disappears. All affected terminal oxygens on six traversals are checked
at ring, CIP and simple symmetry helper levels. The low 16 bits remain
unchanged. No bonds between heavy atoms or formal charges change.

The path count used for P–O–R and S–O–R substitution includes plain
hydrogen on the second step. The proposal uses `getConnAtoms` there.
Only the two wildcard calls can currently match ordinary hydrogen.
A real carbon substituent still counts. OCL treats deuterium as an
explicit relevant neighbour. That convention is retained, including
the existing assignment for `CS(=O)(=O)O[2H]`. This is intentionally
limited to ordinary hydrogen. Changing the group can change which
potential is selected for a hydrogenated acid. No counts are refitted.

## interaction-005 · Helper preparation

On freshly built methanol, bulk assignment leaves both sentinel values
untouched because `getAtoms()` requires neighbour helpers. Requesting
neighbour helpers alone leads to an aromaticity check on a null ring
collection. With a previously valid ring collection, adding another
oxygen can instead cause an out-of-bounds access. Ring, CIP and simple
symmetry controls all give 390 for carbon and 392 for oxygen.

The proposal requests ring helpers before counting and before scalar
typing. When a supplied scalar atom index may be affected by initial
hydrogen reordering, `getHandleHydrogenMap` is used first. On H–O–C
with input order H,C,O, oxygen moves from 2 to 0. Querying the original
index 2 returns hydrogen type 1 on the parent and oxygen type 392 with
the correction. Bulk typing still skips trailing negligible hydrogen.
Initial helper calculation can mutate atom order. The fixture uses whole
molecules. An ordinary H converted into a query feature may cease to
have a corresponding atom and is outside this test.

`CreatorMolDistHistViz` has both ring-prepared paths and
`createWithoutCoordinates` calls that delegate directly to the bulk
method. Scalar consumers include pharmacophore construction, docking,
statistical strain and symmetry-corrected RMSD.

## Independent table and derivative checks

The pinned `resources/interactionstatistics/InteractionStatistics.txt`
has SHA-256 `b1e020890c48040d41470166170eece8814334d511a5ecd3afe1e560f26c6d52`.
The test parses the resource directly. Its 2,577 distinct pairs span
107 types and 332,113,788 counts. Every bin count and total is checked.
After removing common factors, the shell volume at bin i is proportional
to (i + ½)³ − (i − ½)³ = 3i² + ¼. The counts divided by this factor
are normalized within each row. The mean over 367 rows with both
type numbers below 4096 supplies the reference. For each of 77,310
discrete values the expected score is log((reference + 0.0001) /
(density + 0.0001)) to absolute tolerance 2e−12.

The exact key packs the smaller nonnegative type into the upper 32 bits.
An independent ordered mask table predicts the selected entry for all
11,449 ordered queries. The fallback uses strictly more than 500
observations except for the final basic pair. Among 5,671 distinct
unlike pairs, 151 select different records in reverse order. For example,
65671 and 196872 select (264, 65671) in that order and (135, 196872)
in reverse. Receptor and ligand are supplied in distinct roles in
`InteractionTerm` and `ScoringTask`. Selecting a new priority among ties
would be a policy change. No symmetry assumption is imposed on fallback.

The spline test translates a known cubic to the local origin on each
side of a knot. It checks values and derivatives, including extrapolation.
For every fitted potential, derivatives are also checked at five distances
with centered 1e−5 Å steps and tolerance 2e−7 × (1 + absolute slope).
The raw spline can extrapolate beyond the last knot. The docking term
has its own cutoff at 5.8 Å. The discrete getter uses nearest-bin
rounding and throws above the final valid index. The collector checks
6 Å before insertion and ignores a rounded index of 30 even at 5.95 Å.
These are separate observed conventions.

Collection and re-reading run in a disposable class loader with a
separate singleton. Only temporary files are written. The synthetic
row is verified against the expected bins and every original row is
compared with a fresh export from the untouched caller singleton.

## Verification

The test was compiled with `javac -proc:none` and both isolated proposals
and examples with `javac --release 8`. Running
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class InteractionStatisticsTest`
passed eight observations twice on the pin and once on each comparison
build. The corrected suite failed in both affected methods on the parent,
only the other method on each isolated fix and none on the combined
changes. The two examples were run on all three builds in these states.
The acid labels are retained and the fresh oxygen changes from −1 to 392.
On the pin, 84 existing docking, alignment, shape, interaction and torsion
checks passed on the parent, each isolated fix and both together.
