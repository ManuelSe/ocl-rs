# Carbonyl recovery in six-membered rings

## Development records

Use the [CCD development projection](ccd.md). Select six-carbon cycles
with two ring double bonds and two terminal C=O groups in ortho or para
positions. For each site the source must contain a double bond to a
singly connected oxygen. The [selector](../scripts/quinone_orders.py)
checks the frozen input digest. Of 97 matching records, 814 lacks ideal
coordinates and 0K8 lacks a charge on ruthenium. Retain both as missing
data. The remaining 95 have complete coordinates and charges.

The [Java probe](../validation/differential/QuinoneOrders.java) receives
heavy atom connectivity with no bond orders, coordinates, elements,
formal charges and the two sites. Hydrogens are omitted. Isotopically
labelled inputs are rejected. Reconstruct each molecule in the source
atom order, reversed order and 30 seeded shuffled orders. Supply single
bonds in the original and reverse sequence, then try with no supplied
bonds. Compare connectivity before interpreting the two assigned orders.

| Input to BondOrderCalculator | Runs | Same edges and both C=O recovered |
|---|---:|---:|
| Explicit connectivity | 6,080 | 6,080 |
| Coordinates without bonds | 3,040 | 3,008 |

The 32 exceptions are all 4QS. Its oxygen atoms at zero-based rows 9
and 13 are 1.588 Å apart. With no supplied bonds, a new bond joins
them and both carbonyls become single bonds. This is a connectivity
ambiguity in the supplied geometry. It persisted across all atom
orders. These checks do not establish the correctness of all other
bond orders or chirality.

The exploratory input adapter initially used the isotope slot for
charge. It was corrected before the recorded runs. The four charged
records 936, DAJ, GXU and O73 were included in the corrected runs.

## Reproduction

Use the project JDK and Gson 2.11.0. Set GSON and JAR to the two file
paths and CCD to the development directory. Choose new output directories.

```sh
for run in first second
do
  python3 scripts/quinone_orders.py "$CCD/reference.jsonl" \
    "reports/local/quinone-$run" "$GSON" "$JAR"
done
cmp reports/local/quinone-first/summary.json reports/local/quinone-second/summary.json
cmp reports/local/quinone-first/summary.json reports/quinone-orders.json
```

The last comparison is for the pin. The [summary](../reports/quinone-orders.json)
covers the 9,120 observations. Both runs on each build reproduced it
apart from the JAR digest when changing builds. Pin 8b796f0e and combined
tree b64b5697 had identical output. The checker rejects missing rows,
extra rows, a wrong order pair and the wrong unexpected edge.

## Order sensitivity on synthetic inputs

The [JUnit cases](../validation/java/src/test/java/PdbBondGeometryTest.java)
use a regular hexagon with two terminal oxygen atoms. Vary the ring edge
between 1.39 and 1.42 Å, the C–O length between 1.20 and 1.37 Å and the
positions between ortho, meta and para. Repeat each of the 12 geometries
across the 12 cyclic or reversed atom orders, two rigid placements and
two connectivity modes. Check valence through hydrogen counts, charges,
aromaticity, both terminal bonds and the positions of both remaining
double bonds for quinones.

If the two oxygen bonds become double, the remaining ring carbons
must be paired. That is possible for ortho and para sites and impossible
for meta sites under the neutral closed-shell assumption. The long C–O
inputs gave diols. The short para inputs and the short ortho inputs at
1.42 Å gave quinones. A uniform quinone expectation **failed** on 24
of the 48 short ortho drawings at 1.39 Å. This changes inferred formula
between C₆H₄O₂ and C₆H₆O₂. The test preserves the split explicitly.

For the 1.39 Å ortho example the preliminary aromatic matching changes
the path used by [the scorer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/calc/BondOrderCalculator.java#L1101).
The direct four-atom path scored about 0.184. The eight-atom path
scored about −0.025. The cutoff is 0.02. Scoring only the bonds changed
from the initial matching gives two different decisions even though
both paths can reach the same quinone.

A trial selecting the higher score for an unsubstituted six-carbon ring
made the regular example consistent. It also selected oxidation on a
distorted catechol example. Resolving the ambiguity requires a rule for
this heuristic and evidence for the chosen preference. The trial stays
outside the review queue. No correction, scientific exception or
production threshold is approved by this experiment.
