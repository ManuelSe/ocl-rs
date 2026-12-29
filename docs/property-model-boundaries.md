# Property models and matched molecular pair calculations

## Independent expectations and compatibility

`PropertyModelBoundaryTest` checks a methanol carbon packed as central code 2
and a single-bond oxygen field 0x14 at offset 15. The simplified neighbour
field is 0x15. Header order, one and four neighbour rows, a benzene aromatic
environment and both print methods are checked. Console capture is isolated
and restored in a finally block. Both 32-bit halves of raw interaction pair
keys provide the 107 expected atom identifiers. The singleton must give a
bijection without relying on hash iteration order. An absent type currently
throws on unboxing. Index 107 is outside the array.

The 17 minimum and maximum text pairs are compatibility observations. A
single logistic bound gives half fitness at its edge. A two-sided interval
adds the opposite factor evaluated at the interval width. Simple paths,
a star and a cycle check the atom-normalized diameter. Stereo and rotor
counts are checked on defined and symmetric centres and branched alkanes.

For ethanol the methyl, hydroxyl and methylene types are 0x90002,
0x90004 and 0x54090002. Hand sums using the model tables give
0.4886 − 0.0749 − 0.3632 for logP and −0.530 − 0.227 + 0.106 + 0.174 for
logS. The hydroxyl contributes 20.23 Å² to polar surface area. The separate
total area model gives 19.01 + 13.10 + 13.76 Å². The displayed terms are
checked separately from the unrounded sums. These are checks of published
model parameters in the Java source, without claims of experimental
accuracy. Helium checks the no-match druglikeness string. Empty graph and
immediate cancellation distinguish absence of a fragment match from an
unknown result in all four risk categories. No safety inference is made.

## mmp-011 – fragment enumeration

`MmpComplexityTest` covers two series with 4 through 16 bonds. For a
chain with b bonds the selected length k is min(floor(b/2), 7). Every
connected k-bond subgraph of a carbon chain is the same path. A terminal
alcohol adds just one type containing oxygen. Expected scores are therefore
zero and ln(2)/k respectively. On the pin the MMP search leaves earlier
root bonds selected. Forward chain insertion gives b−k+1 lengths instead.
Pentane gives 0.54931 even with CIP helpers prepared. Four cyclic shifts
of bond insertion, neopentane and benzene also give spurious positive
scores. A centre with four different halogens retains all six distinct
pairs on both builds. Formatted MMP scores allow 5.1e−6 absolute error
for five significant digits in this range. Fast binary32 scores use 2e−8.

For zero to three bonds the pinned MMP traversal throws array exceptions.
The proposed zero follows the fast calculator's existing convention.
Both paths read a cached bond count before preparation. Directly assembled
1-butanol therefore gives zero in the fast path, including through
`MolecularPropertyHelper`. The proposal prepares neighbours before sizing,
guards small graphs and clears the root in MMP while retaining double
precision there. Graphs are simple neutral structures. The fast calculator's
standardization guidance still applies. Disconnected mixtures remain outside
this test. Regeneration of calculated complexity fields may change values.

## mmp-012 – neighbour state

`MmpPropertyStateTest` uses separate copies to avoid priming later reads.
Fresh methanol with implicit or explicit OH hydrogen gives zero heavy
atoms in MMP and throws on donor lookup through MMP and
`MolecularPropertyHelper`. Appending oxygen to a one-atom-capacity methane
graph after constructing a `PropertyCalculator` produces a bounds failure
on all three donor paths. Explicit neighbour preparation restores one
donor. The proposal requests neighbour helpers at each affected read.
Simple hydrogens can move during preparation. Ether, ketone, methylamine
and aminoethanol plus field metadata serve as controls.

`MMPReader.generateData` requests calculated fields for virtual molecules.
An IDCode request can already prepare helpers there. The freshness problem
was reproduced on direct public calls. Its frequency in generated data
is unknown. The legacy MMP key `acidic_nitrogens` counts acidic oxygen
sites, including one in acetic acid. No change to this ambiguous key,
its displayed text or unknown-property handling is proposed.

## Verification

The tracked classes retain pin observations with `PIN = true` where needed.
JUnit Platform Console with assertions enabled ran all 16 tests against
8b796f0e, release fca222ea, PR parent 4a80692d and the combined proposal
baseline on b0660c44. All passed. With the two corrected test variants,
seven tests fail on the unchanged parent and the other nine remain valid.
The two patches applied with zero fuzz and compiled with
`javac --release 8` on each baseline. All six complexity tests and four
state tests passed against their respective isolated corrections. All 16
passed together on each corrected baseline. Both Java examples reproduced
before and after on each build. The pooled pin also passed 72 existing
tests selected by `(Mmp.*|Prediction.*|AtomType.*|AtomFunction.*|Formula.*|InteractionStatistics.*|Complexity.*)Test`.
Both findings await independent review. No Java exception is accepted as
a future scientific requirement.
