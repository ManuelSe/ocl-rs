# Tautomer identity, chemical scope and stored search keys

**Review recommendation for tautomer-001 is S3-B.** The electron count,
lost isotopes and deployment risk are directly reproducible. The choice of
additional donor paths requires maintainer review. This analysis leaves the
[existing regression expectations](canonizer-util.md) and grades unchanged.

## What is required

`TautomerHelper.createGenericTautomer` documents one custom label per
region, recording π electrons and the D and T counts. It also states that
different tautomers should produce the same generic identity. For the
already mutual pair `N#CC(C)C` and `N=C=C(C)C`, two π bonds account
for four electrons in either representation. No new transfer rule is
needed to correct this label.

The reverse step has a different purpose. The helper already emits ketene
from ethynol. On restart from ketene, only ketene is emitted. An isolated
π-count change cannot make those generic structures agree because one
input has no variable region. The existing corrected
`CanonizerUtilTest.reverseTransfer` explicitly requires both forms.
Adding the reverse step addresses that test and the documented identity
goal. Which donors to admit, or whether to restrict the forward direction
instead, is a chemical-model decision. Neither observed reachability nor
formal valence proves that a species is stable or abundant.

## Controlled comparison

[TautomerBalance](../validation/regression/TautomerBalance.java) checks
22 source structures. The **narrow** comparison uses all proposed changes
except the final direct-transfer hunk. It retains the π contribution
2 × (order − 1), exhausted-donor check, lowest compatible valence and
repeated D and T restoration. In `addAllTautomers` the second branch
retains the exact original condition

```java
if (order12>=2 && order23<=2 && hasAcidicHydrogen(mol, atom3))
```

The **full** draft additionally allows a carbon already in a double bond
to donate in the specific X=C=C sequence when hydrogen remains and the
substitution permits a triple bond. Normal carbon, nitrogen, oxygen,
halogen and spectator ion valences are used only for the fixtures in this
probe. The checks map every heavy atom, retaining element, isotope, formal
charge and all bond endpoints. H, D and T counts are specified by hand.
Separate enumeration of bond orders 1 through 3 enforces the original
total bond-order sum and vertex capacities. This is an upper bound on
assignments. The helper's observed count is recorded separately.

| Build | Products | Inventory or valence failures | Different generic IDs | One-way mapped transfers |
|---|---:|---:|---:|---:|
| Pin or parent | 67 | 2 | 38 | 12 |
| Narrow | 67 | 0 | 8 | 12 |
| Full | 123 | 0 | 22 | 30 |
| Combined with full | 123 | 0 | 22 | 30 |

Each product, including the original, counts once per source. Every
product was used as a fresh starting structure. Different IDs compare the
stereo-free tautomer identity against the original. A one-way result means
the reverse search never reached the original mapped bond orders.
These measures can disagree. A second pass reusing a single output molecule
must give the same assignment set and counts. The denominators differ
and this deliberately selected panel gives no population estimate.

The 17 shorter or local cases all conserved composition, returned to the
source and agreed on generic identity with the full correction. Checks
include a ring nitrile, blocked carbon donors, a methyl nitrilium ion,
an ammonium chloride salt, carbon-13 and nitrogen-15 labels, and a mixture
of D and T. The two inventory failures on the parent are the charged
aminoalkyne `[2H]N([2H])C#CC[N+](C)(C)C.[Cl-]` and its T analogue.
Of the two labelled hydrogens, only one remains in the nitrile product.
The other has been replaced by an ordinary hydrogen.

For malononitrile and succinonitrile the independent valence calculation
gives 6 and 20 mapped assignments respectively. Both sets are reached
exactly by the full draft. Succinonitrile has five edges whose bond orders
sum to nine. Eleven of its 20 products cannot return to the starting
bond orders, and seven give a different generic ID. The narrow result
has six products with two one-way and two different-ID results.
Repeating with four D atoms gives the same counts. Three other longer
cases, `N#CCCC(=O)N`, `N#CCCC(=O)OC` and `N#CCCC(=O)[O-].[Na+]`,
contribute another eight one-way and eight different-ID results with the
full draft. The counts motivate retaining explicit scrutiny of the
broader transfer rule even though the short direct cases improve.

## Stored search keys

[TautomerLookup](../validation/regression/TautomerLookup.java) supplies
a 13-row data source with precalculated OCL lookup codes. Each row is used
as a query through `StructureSearch` in both tautomer modes. All components
are retained. The expected row groups specify the chemical family and
whether the fixed remote stereocenter should distinguish configurations.
Controls include a nitrogen-15 isotopologue, reduced analogue, connectivity
isomer, and two unrelated halohydrin enantiomers. No key values are
hard-coded. Every hit list is checked against the expected row indices.

| Stored keys | Query build | Queries missing their own row |
|---|---|---:|
| Parent | Parent | 0/26 |
| Narrow | Narrow | 0/26 |
| Full | Full | 0/26 |
| Parent | Narrow, full or combined | 14/26 each |
| Full | Parent | 14/26 |

A parent query for isobutyronitrile finds just the nitrile. With both
sides corrected, it also finds the corresponding ketenimine. With only
queries updated, it finds just the ketenimine, missing the nitrile itself.
The nitrogen-15 nitrile then returns no rows. The narrow and full lookup
tables and result lists were identical on this panel. They can differ on
other inputs when a new path changes which bonds belong to a region.

**Rebuild both tautomer lookup columns from the original structures.**
Switch readers and tables together, or route queries to version-matched
tables while rebuilding. Retain matched tables for rollback. A raw IDCode
lookup is a different operation. These results concern the two derived
tautomer columns only.

## Replay and limits

Compile against the pin with Java 21. Set `legacy` and `corrected` to
the respective classpaths. The optional narrow build uses the condition
above. Each write creates a new local table.

```sh
out=$(mktemp -d)
javac -cp "$legacy" -d "$out" validation/regression/{TautomerBalance,TautomerLookup}.java
for mode in legacy corrected
do
    cp=$legacy
    if [ "$mode" = corrected ]; then cp=$corrected; fi
    java -ea -cp "$out:$cp" TautomerBalance "$mode"
    java -ea -cp "$out:$cp" TautomerLookup "$out/$mode.tsv"
    for reader in legacy corrected
    do
        rc=$legacy
        if [ "$reader" = corrected ]; then rc=$corrected; fi
        java -ea -XX:ActiveProcessorCount=2 -cp "$out:$rc" TautomerLookup "$out/$mode.tsv" "$mode" "$reader"
    done
done
```

Use `TautomerBalance narrow` for the counterfactual and the corrected
lookup expectations for this particular table. Pin 8b796f0e, 2026.12.2
and parent 4a80692d gave identical inventory reports and tables. The pin
balance replay matched. Isolated full and combined d7b712ed4 matched.
Removing only the reverse step from the combined build reproduced the
narrow parent inventory report. Corrected expectations on the pin failed
at isobutyronitrile. Misdeclaring a parent table as corrected failed on
query zero.

The supplemental charged isotope check and the original corrected
`triplePi`, `singleDonation`, `regionControls` and `reverseTransfer`
methods passed 1/5 on parent, 4/5 on narrow and 5/5 on full. With the
seven [tautomer state](tautomer-state.md) checks included on the combined
build, the results were 11/12 without the reverse step and 12/12 with it.
The partial option still fails `reverseTransfer` at ketene. It cannot
serve as a complete replacement for the draft or clear that gate issue.
