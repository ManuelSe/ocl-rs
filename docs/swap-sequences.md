# Substituent exchanges and stereo repair

[SwapSequences](../validation/differential/SwapSequences.java) tests the
interaction between the [swap proposal](mutator.md) and the
[stereo repair proposal](mutator-stereo.md). All edits use generated
mutations. The most informative case is `CC1(F)CC(C)(F)CO1`. Exchanging a
methyl group at one site with fluorine at the other leaves two identical
groups on each carbon. Neither site is stereogenic.

On parent 4a80692d the swap is skipped. With mutator-002 alone the
expected bonds appear but the first `validate()` throws a stereo exception.
Invalidating just the stereo helper bits makes validation pass. Adding
mutator-008 fixes the first validation as well. All four ordered methyl
and fluorine exchanges reproduced this interaction under 12 atom and
bond orderings. Starting with the same two sites assigned instead of
unknown gave 48 valid products with mutator-002 alone.

## Independent checks

Seven pairs of substituted pyridines and cyclic ethers cover opposite
tetrahedral configurations, both alkene geometries, chiral substituents
at both ends and labelled ²H, ¹³C and ¹⁵N. The branch positions are
exchanged in a separate SMILES template. The ring traversal and the
position of the incoming ligand in each branch stay fixed. This preserves
the intended local geometry even if CIP priorities change. The resulting
IDCode checks use OCL for both molecules. A separate graph check uses
map numbers to remove the two original edges and require the two crossed
edges, with every other edge unchanged. Aromatic bonds are compared
independently of the Kekulé form. Each map retains its element, isotope
and formal charge.

For each pair, both ordered proposals are applied, then a new inverse
proposal is generated from each product. The inverse alone is a weak
control because two skipped swaps also restore the original. A third
check runs three consecutive calls to `mutate` without inspecting
intermediate states. Either random choice implies the same exchange.
The set API must return the two available products when three are
requested. An additional cyclic ether with two ring sites in one AND
or OR group checks the group membership and identity after each swap.

The probe requires opposite configurations and an unlabelled analogue
to have different identities. Protecting one attachment or leaving only
one substituent prevents the exchange. The parent may choose random
parities at unknown sites. No particular random assignment is required.

## Applied products

There are 168 first products, 168 inverse products, 84 three-step
products, 168 set products, 48 enhanced stereo products and 96 products
that lose both centres per build. All 732 atom inventories matched on
every build. The table counts matching mapped graphs, matching chemical
identities and successful validation before and after a stereo refresh.

| Java build | Graph | Identity | First validation | Refreshed |
| --- | ---: | ---: | ---: | ---: |
| Pin 8b796f0e, release fca222ea or parent 4a80692d | 168 | 168 | 732 | 732 |
| Parent with mutator-group-008 f5a87e162 | 168 | 168 | 732 | 732 |
| Parent with mutator-002 344cb704f | 732 | 732 | 684 | 732 |
| Parent with mutator-002 and mutator-008 d18f93b6b | 732 | 732 | 732 | 732 |
| Parent with mutator-002 and mutator-group-008 | 732 | 732 | 732 | 732 |
| Combined proposals 5fb034ee3 | 732 | 732 | 732 | 732 |

Each isolated combination was merged from the common parent and compiled
against its jar. The combined run was repeated with identical output.
The 36 existing MutatorTest and MutatorStereoTest observations passed on
pin, release and parent. All 36 corrected assertions passed on the combined
proposals. Against all corrected assertions the swap alone passed 21,
the cleanup group alone 25, and their combination 27. The remaining nine
cover unmerged null-list, ring, weight and amide proposals.

## Bias callback boundary

A neutral bias provider copies each proposed molecule before returning
one. All 168 snapshots per build have the expected mapped graph.
Reinterpreting the drawing gives the expected stereoisomer for 144.
All 24 exceptions are the same fixture on every build. Starting from
`O1[C@H]([13C@H](F)Cl)CC[C@H]([15NH2])C1`, the scored drawing matches
`O1[C@@H]([15NH2])CC[C@H]([13C@H](F)Cl)C1`. The expected and corrected
applied product has `[C@H]` at the first ring site instead. Coordinates
are rebuilt during application, after scoring. There is no in-tree
provider or explicit guarantee of final stereo in this callback.
A stereo-sensitive external provider could score a different epimer.
This is a limitation on claims of agreement and remains separate from
the demonstrated skipped exchange.

Pool the swap with the cleanup group to avoid exposing the first-validation
failure. The evidence supports S2-A for the skipped swap and S2-B for
the pool pending review of broader stereo cases. The ring and amide
weight changes and null-list handling have no demonstrated dependency
on these exchanges. No conclusion is drawn about arbitrary axes,
allene stereo, mixed enhanced stereo groups or statistical preferences.

## Reproduction

Use JDK 21 and set OCL_JAR to the build under test. A class directory
containing an isolated Mutator build can precede the parent jar in the
classpath. Each row gives the fixture and seed, stage, atom inventory,
mapped graph, identity, first validation and validation after refresh.
The score rows are separate from the applied products.

```sh
tmp=$(mktemp -d)
javac -proc:none -cp "$OCL_JAR" -d "$tmp" validation/differential/SwapSequences.java
java -ea -cp "$tmp:$OCL_JAR" SwapSequences >"$tmp/swaps"
cut -d' ' -f2- "$tmp/swaps" | sort | uniq -c
```
