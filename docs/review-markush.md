# Markush alternatives and atom lists

## Scope and decision

`markush-003` remains S3-C. A lost restriction can change the hit set. The public API asks for validation before enumeration and promises a new representation on each call. It leaves the treatment of query features unspecified. No other Java production call to `getNextEnumeration` was found on the review parent. The generic editor uses the union of fragment flags for the whole drawing and keeps the separate structures by reference. That drawing convention does not establish the desired mode for each enumerated product.

The earlier proposal promotes the product if the selected component is a fragment. All components inherit the flag when a disconnected R-group is split. With one restricted option and an ordinary chlorine option, this changes the IDCode of acetyl chloride and its implicit hydrogen count from three to zero. Both component orders reproduce the effect. The revised candidate enables query copying only for explicit atom lists, atom query flags on real atoms or bond query flags in the selected component. Existing fragment cores stay fragments. A bare fragment flag on a substituent is insufficient by design. No convention for restrictions on a removed dummy atom is assumed. The proposal needs a maintainer decision about mixed queries.

`molfile-006` is assessed separately as S3-B. V3000 reads an atom list and then attempts an element lookup on the bracketed label. The backing number becomes zero, which is also the attachment marker. In V2000 the singleton conversion can clear a previously read map, charge and isotope through `changeAtom`. The trial skips the V3000 lookup and handles V2000 singleton inclusion directly. Inclusions of one element are explicitly normalized by the three-argument list setter. The two-argument documentation suggests a minimum of two members for inclusions. Both OCL writers accept the example, but prevalence and external format expectations remain open. The multi-entry attachment failure is independent of this ambiguity.

## Independent expectations

`ReviewMarkush` combines an acetyl core and R1 in both core modes with six choices, directly or after a V2000 or V3000 round trip of the R-group alone. The table gives the complete expected hit sets within the panel.

| Selected group | Expected positive targets |
| --- | --- |
| Terminal N or O on a non-ring bond | Acetamide, acetic acid |
| N or O without other restrictions | Acetamide, acetic acid, methyl acetate, N-methylacetamide, beta-lactam |
| Terminal N | Acetamide |
| N on a non-ring bond | Acetamide, N-methylacetamide |
| Chlorine | Acetyl chloride |
| Terminal N or O and a separate chlorine option | The corresponding two rows above, as separate products |

The lactam closes the carbonyl-to-nitrogen bond into a ring. Methanol lacks the acyl unit. Thioacetic acid and acetone put the wrong element at the attachment. Each product is checked against all nine targets by direct and indexed searches before and after IDCode storage. Fragment mode is enabled on a search copy to test whether the restrictions can be recovered. Ordinary product identity, implicit hydrogens, input IDCodes and exhaustibility are checked separately. The mixed option produces two products, giving 42 products and 1,512 comparisons in a complete run.

## Reproduction

Use JDK 21 and provide a classpath for each variant, with any individual compiled overlay before its base JAR. The optional local RDKit 2025.09.3 producer exercises a two-element list independently. Omit the Python step and final filename to run without it.

```sh
out=$(mktemp -d)
python3 -c 'from rdkit import Chem; print(Chem.MolToV3KMolBlock(Chem.MolFromSmarts("C-[N,O]")), end="")' > "$out/list.mol"
javac -proc:none -cp "$CP" -d "$out" validation/differential/ReviewMarkush.java
java -ea -Xmx192m -XX:ActiveProcessorCount=2 -Djava.awt.headless=true \
  -cp "$out:$CP" ReviewMarkush "$out/list.mol"
```

All 36 rows are printed before an error is raised for differences. The error is expected for incomplete variants. Targets are zero-indexed in declaration order. Failure to validate a definition prevents product searches for that row.

| Build | Definitions with differences |
| --- | ---: |
| Pin 8b796f0e and review parent 4a80692d | 18 each |
| Initial Markush draft 253c1da6 and combined review tree 550471aa | 8 each |
| Revised Markush alone on parent or replacing the initial change in the combined tree | 6 each |
| Parser alone on parent | 15 |
| Revised Markush and parser together on parent or combined tree | 0 each |

On the parent, the direct terminal N/O variation loses the acid hit and admits N-methylacetamide and the lactam. Its V2000 counterpart admits acetone while losing both intended hits. The six V3000 list definitions fail validation with an extra attachment. The first Markush proposal leaves those six failures and adds two chloride mode failures. The narrower trial resolves both chloride cases. The independent RDKit list accepts CN and CO and rejects CC and CS in both search modes on all variants. Its backing number changes from zero to six with the parser change. RDKit emits an ordinary element for a single oxygen.

## Regression checks and limits

`MarkushQuerySelectionTest` and `MolfileListIdentityTest` keep six pinned observations. On both pin and parent all six passed. With candidate expectations, two Markush checks and four reader checks passed in isolation, and all six passed with both fixes on each base. Two of six passed with the initial combined tree. Directly mapped oxygen-18 with charge −1 and map 11 became (8, 0, 0, 0) in V2000 and (0, 11, −1, 18) in V3000 in element, map, charge, mass order. Both trials together yield (8, 11, −1, 18) for both files.

The existing 36 candidate checks in MarkushEnumerationTest, MolQueryAuditTest, IoAuditTest, AtomListValenceTest and MolSubstitutionAuditTest passed in the combined tree before either revision, with each separately and with both. This includes previously proposed list sorting and Markush validation and stereo changes. The parser patch applies beside the sorting change in #282. It leaves SUBST processing and the separate #280 conflict untouched. No new guarantee is made about malformed lists, contradictory isotope fields, nested alternatives, unsupported query encodings or vendor-specific interpretation. These review trials do not approve a draft or alter reference outputs.
