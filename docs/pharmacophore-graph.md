# Pharmacophore graph generation and descriptor exchange

[PharmGraphEncodingTest](../validation/java/src/test/java/PharmGraphEncodingTest.java) checks the graph generator's surrogate atom and bond codes. The assigned atomic numbers represent feature labels. Metal-ligand bonds attach annotations such as ring size and hydrogen-bond capabilities. Ordinary single and double edges distinguish linked and overlapping ring nodes. The public generator strips smaller components and adds explicit hydrogens to the input. For propane with a sodium counterion the remaining molecule has three carbons and eight hydrogens.

## Expected topology

* Methanol-like terminal hydroxy groups carry one acceptor and one donor annotation. An ether oxygen carries only the acceptor. Amide, amine and acid examples check the generator's feature counts and ionizable-group conventions.
* Saturated rings of sizes three through eight each have one ring node and a size annotation. Pyridine also has an acceptor. Naphthalene and biphenyl have the same ring labels but different edge types. Adamantane has four mutually connected six-membered ring nodes, so this descriptor already supports cycles.
* The separate pharmacophore tree generator and the synthon connector offset agree on U, Np, Pu and Am as identifiers one through four. Graph linker codes are 92 through 95. On a chain with two different connectors the two labels must stay attached to their original neighbours.
* The nine-membered cyclic ether has eight carbon centres, one polar group, one acceptor annotation, nine ring bonds and one annotation bond. Its open-chain analogue has one fewer bond. The atom-permutation checks first establish identical source IDCodes.

## Grouped issue under review

**pharmgraph-001** covers three related losses of connectivity. Splitting a connector label at R throws. Directly attached terminal O or N can be merged into the connector and remove its identity. A ring above the eight-atom compression limit loses its closing edge in the parent traversal. Four graph IDCodes were observed over nine atom orders of the same cyclic ether.

The proposal uses the existing synthon offset, excludes link nodes from acceptor interpretation and polar merging, and restores missing connections for expanded rings. No tree algorithm changes are included. The new graph outputs require regeneration of affected stored descriptors. No distinct graph version or internal caller was found. The existing [tree descriptor evidence](tree-descriptors.md) covers the separate PTree version and volume changes.

## Related checks and scope

[DescriptorInterchangeTest](../validation/java/src/test/java/DescriptorInterchangeTest.java) checks independent handler copies, reverse-order ethanol fingerprints, isolated C and O bits, encoded descriptor round trips, metadata tags, tab-delimited stereochemical IDCodes and repeated serial node comparisons. Existing tests cover malformed fragment fields, cross-mode node cache reuse and Flexophore wrappers. The graph and all-fragment traversal callbacks are exercised through subclass overrides in TreeCutTest. They may remain absent from the direct call inventory.

Nine methods passed twice on the pin 8b796f0e and once each on 2026.12.2, parent 4a80692d and union23. All nine deliberately altered expectations failed. The corrected graph test failed only in the combined connector and closure method on the three unchanged comparison builds. All nine passed with the isolated and combined changes. Adjacent pin suites passed 58 tests. The combined changes passed 35 earlier tree, similarity and wrapper tests. The Java 8 example was run on the pin, parent, union23 and both overlays.

A separate comparison used 48 control structures and one cyclic ether at each size 9 through 20, moving each atom to index zero in turn. The 174 permutations yielded four to ten graph IDs per size before the correction and one per size afterwards. All control IDs were unchanged on the isolated and combined builds. Direct mapping added eight signatures beyond the current test inventory.
