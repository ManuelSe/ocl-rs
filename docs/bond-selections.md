# Query flags on selected bonds

## bondvector-001

Select the C–O bond of the SMARTS query `[C;R]CO`. Only the first
carbon needs a ring. After that carbon has been omitted, methanol
should match the selected fragment. Reversing the query must not
affect the answer. `BondSelectionTest` checks the match on methanol,
a ring alcohol and an amine. With a wildcard at the cut, ethanol
supplies the extra neighbour. The retained-site control selects the
first C–C bond and requires rejection of ethane.

On the pin, release and development snapshot the forward extraction
misses methanol. The reversed spelling matches. The query masks in
the original atom order are 8, 0, 0. The first two extracted masks
are 8, 0 in the forward example and 0, 0 after correction. The error
is also visible in the carbon skeleton and wildcard forms.

`BondVector2IdCode.convert` calls `ExtendedMolecule.copyMoleculeByBonds`.
This sets the destination fragment flag for query input and invokes
`Molecule.copyAtom`, which copies the query flags. The returned map
is indexed by the original atom and contains the destination index,
or −1. A subsequent loop uses that destination index to read flags
from the original molecule. Removing the loop preserves the original
copy and leaves boundary wildcards unchanged. Callers include
`RunBondVector2IdCode` and `ExhaustiveFragmentGeneratorParallizer`.
Search results, IDCodes and counts grouped by IDCode can change.
Regenerate affected query fragments before comparing those products.

## Permutations and controls

The [standalone check](../validation/differential/BondSelectionSweep.java)
uses a path of four carbons. Label each position with a distinct
atom map. Independently enumerate all 24 insertion orders and each
of the seven nonempty edge subsets. A position is retained if it is
an endpoint. One wildcard is expected per edge with exactly one
retained endpoint in wildcard mode. Check that the input flags have
not changed. Repeat with each query site, four helper levels and
both choices for wildcards. The levels are neighbours, rings,
parities and CIP.

After setup, point JAR at the tested library and run
`java -Xmx384m -cp "$JAR" validation/differential/BondSelectionSweep.java original`.
Use `corrected` as the last argument for the proposal.

| Condition at one site | Incorrect of 2,688, plain | Incorrect of 2,688, with wildcards |
|---|---:|---:|
| None | 0 | 0 |
| Ring | 672 | 672 |
| Aromatic | 672 | 672 |
| Both | 672 | 672 |
| At least one H | 0 | 0 |

The three unmodified builds give identical totals. All 26,880 checks
pass on the isolated correction. Ring membership here is a query
constraint on the original site. The procedure does not infer an
open-ring requirement from the original graph. A separate test
checks every subset of a three-membered ring with two substituents.
An open ring overlaps exactly one or two ring edges. Empty selections
are used only for that predicate. Bond indices must be prepared before
building a mask. A changed source graph needs a new converter because
the ring list is captured at construction.
