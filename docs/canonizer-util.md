# CanonizerUtil identity modes and tautomer invariants

[CanonizerUtilTest](../validation/java/src/test/java/CanonizerUtilTest.java)
exercises the five [CanonizerUtil](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerUtil.java)
modes on 2026.12.1.
[StructureSearch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StructureSearch.java#L183-L222)
uses coordinate-free parsing for the three stereo-free routes and
2D coordinates for stereo-sensitive tautomer queries. The scientific
comparisons use full IDCodes, decoded structures, bond orders and atom
counts. The long-valued convenience methods are checked for agreement
with the general API on the same molecule and options.

## Expected distinctions

Seventeen molecular pairs are compared under five modes with and
without fragment selection. This yields 170 equality or inequality
checks before the separate mixture and helper-state controls.
The table gives representative pairs. Each row lists the modes in
which one shared IDCode is expected.

| Pair | Modes giving equality |
| --- | --- |
| Ethanol in opposite atom orders | All |
| Stable enantiomers or the two 1,2-difluoroethene configurations | NOSTEREO, BACKBONE, NOSTEREO_TAUTOMER |
| Ethanal and vinyl alcohol | BACKBONE, TAUTOMER, NOSTEREO_TAUTOMER |
| Ethanal and ethanol | BACKBONE |
| Benzene and cyclohexane | BACKBONE |
| Keto and enol with opposite configurations at a remote fixed site | BACKBONE, NOSTEREO_TAUTOMER |
| Two configurations at a site that becomes planar on enolization | All except NORMAL |
| Ethanol and dimethyl ether, or ethanol with and without carbon-13 | None |
| A deuterium moved from carbon to oxygen during enolization | TAUTOMER, NOSTEREO_TAUTOMER |
| Otherwise identical D and T substitutions | None |

Check ethylammonium chloride, sodium acetate and an organic molecule
plus water in both component orders. Largest-fragment selection is
followed by neutralization. All-component outputs preserve the extra
component. Equal-size ties are outside these checks.

Invalidate all helpers on fresh copies, then test no preparation,
neighbours, rings, parities, CIP and simple symmetry. Map numbers
should survive while leaving molecular identity unchanged. Snapshot
elements, masses, charges, maps, coordinates, bond endpoints, types and
query features on the selected inputs. Repeated calls should leave these
fields unchanged. No general guarantee about internal helper caches or
the ordering of explicit plain hydrogens is inferred.

A null molecule causes warnings, a null IDCode and zero from the
long-valued wrappers. A null mode throws. JUnit isolation and a finally
block protect stderr during these observations.

## Generic structures

[TautomerHelper.createGenericTautomer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TautomerHelper.java#L363-L427)
marks variable bonds as single with single and double query alternatives.
The three integers on one atom per region represent π electrons,
deuterium and tritium. A single carbonyl contributes two π electrons.
In acetone both methyl groups can take part, giving three marked bonds
and one label. Two independent ethanal components give two regions and
four combinations. Counts on different components must remain separate.
These checks concern the declared enumeration rules. No equilibrium
abundances, rates or isotope effects are estimated.

### tautomer-001 · triple bonds and hydrogen transfer

Three related regressions are covered by one proposal. The tests are
`triplePi`, `reverseTransfer` and `singleDonation`. Additional forms
exposed by reversing a proton transfer need both the corrected region
label and a consistent inventory of available hydrogens.

#### Triple-bond electron count

Both acetonitrile and ketenimine are enumerated from either starting
structure. The nitrile triple bond contains two π bonds. Its contribution
of four electrons equals that of the two consecutive double bonds.
[Region counting](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TautomerHelper.java#L326-L349)
counts only double bonds and yields zero for the nitrile.
The proposed correction adds twice the bond order above one for
each multiple bond in the region. D and T remain separate counters.
This changes affected stored generic IDs. It leaves enumeration alone.

#### Reverse transfer and isotope restoration

[Direct transfers](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TautomerHelper.java#L454-L515)
generate ketene from ethynol. The reverse is skipped because the
terminal carbon is already double bonded. The same asymmetry occurs
with sulfur. For nitrogen the starting aminoalkyne reaches all three
orders of the carbon–nitrogen bond, whereas the other inputs reach only
two. Each alternative must preserve four π electrons.

The proposed reverse step is restricted to consecutive double bonds
with two carbon atoms, capacity for a triple bond and hydrogen remaining
on the terminal donor. A fully substituted ketene, a substituted
nitrile with just one transferable D and an all-carbon cumulene serve
as controls. The change increases the set of reachable forms.

The reverse step also exposes a separate loss during
[isotope restoration](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TautomerHelper.java#L116-L167).
Starting with two D atoms on the amino group, the nitrile retains only
one D. The same holds for T. The mixed case retains both because each
pass can add one atom. Adding the reverse step alone reproduced this
loss on a newly reachable aminoalkyne from CD₃CN. The same proposal
therefore restores remaining D and T while free valence permits. Each
iteration consumes one isotope and one free valence. Check fresh and
reused output molecules. Position-specific isotope enumeration is
outside the helper's contract.

The original restoration pass also allows sulfur to use its maximum
valence. For `[2H]SC=C`, three ordinary H atoms and one D are expected.
After conversion to a thioaldehyde the pin retains D on sulfur and
reports five ordinary H atoms. Use the lowest compatible valence so
that D can move to carbon. The same check covers T, thioamide and
triple-bond examples. Substituting the implicit hydrogen count lost
the isotopes on query fragments, where implicit H can be disabled.
The fragment control retains one explicit D or T in both forms.

#### Exhausted donor

Replacing OH in ethynol by OD or OT yields an extra form with a triple
bond to neutral oxygen. The same happens with HO–C≡N. The expected
oxygen orders are one and two. During bond-order enumeration the
explicit isotope remains attached after the first transfer. The
proposal rejects a second donation once the increase in π bonding has
used the original hydrogen inventory. Check each oxygen bond order,
atom charge and D or T count, including protium controls.

The reverse step and relocation loops initially exposed 32 new
invalid cases in a local sweep of 3,714 isotope variants. For example,
`N#CCO[2H]` and `N=C=CO[2H]` each yielded a fifth form with a triple
bond to neutral oxygen. With the donor guard, the four pairs of
terminal N and O bond orders are (3,1), (2,1), (1,1) and (1,2).
Eight pre-existing sulfur failures remained until the valence change
above. The final joint correction had zero formula, charge, C/N/O
valence or isotope-dependent count discrepancies in this sweep and in
a separate expanded run of 16,491 inputs. The two corpora overlap.

### canonizerutil-001 · 3D mirror images

Four distinct halogens point to alternate corners of a cube centred on
carbon. Negating all z coordinates reverses handedness and preserves
connectivity and distances. With all helper preparations and both
fragment options, the pin returns opposite assigned parities even in
NOSTEREO, BACKBONE and NOSTEREO_TAUTOMER. Removing stereo bonds leaves
3D coordinates available for a fresh assignment.

Use the existing Canonizer stereo suppression option at the final
canonicalization of those three modes. Preserve the label option for
the generic tautomer. Check the decoded carbon parity, equality with
the planar unspecified molecule, preservation of the original geometry,
and an alternative ligand containing a remote aldehyde. NORMAL and
TAUTOMER should distinguish the reflected pair. The upstream source
uses CR line separators. The proposed change preserves interior
separators and ends the file with LF.

## Verification

Run `python3 scripts/project.py test-java` after integration. Nine
targeted Maven tests passed without skips. Standalone pinned JaCoCo
reported 66/67 lines, 27/28 branches and 12/12 methods in CanonizerUtil.
TautomerHelper reached 283/308 lines, 235/290 branches and 20/22
methods. Nested classes are counted separately. The suite leaves
global tautomer limits and warning settings untouched.

Two pinned JVM runs, 2026.12.2 and 4a80692d passed the observations.
With PIN set to false, the three tautomer tests and `spatialStereo`
failed on each unchanged build. The joint tautomer proposal removed
the three tautomer failures. The CanonizerUtil proposal removed the
stereo failure. Both patches together passed against all three JARs.
The Java 8 PR examples were
checked on the originals, isolated changes and combined snapshot.

A separate local compatibility check combined eight planar SMILES
prefixes with twelve suffixes. These included opposite tetrahedral
and alkene configurations, unspecified sites, two-centre examples,
carbonyls and aromatic rings. All 960 IDCodes across both fragment
settings and all modes were byte-identical on 4a80692d, the isolated
3D change and the combined proposals. This small control set excludes
the affected triple-bond motifs. No accepted reference was changed.

The π count and reverse step address independent parts of generic
identity. A local cross-check compared ethynol, methyl-substituted
ethynol and the sulfur analogue with their consecutive-double-bond
forms, plus two nitriles with both their ketenimine and aminoalkyne
forms. The seven pairs give 28 comparisons under both generic modes
and both fragment options. Equality held in 8/28 on each original
pin and snapshot, 16/28 after the isolated π count change, 8/28
after the isolated reverse step and 28/28 on both combined builds.

## Additional local review and remaining asymmetry

The independent review used neutral paths of length three through six
atoms with C, N, O and S valences 4, 3, 2 and 2. Enumerate single,
double and triple bonds. Retain paths with at least one multiple bond,
one heteroatom and one H. Identify the two traversal directions of each
path. This gives 10,988 starts. Map heavy atoms by their position.
Use ordinary H, all D, all T, and alternating D and T in both orders,
then reverse atom and bond order for each variant.

Across 109,880 searches and 270,530 emitted structures the joint
correction preserved H/D/T counts, total charge, C/N/O valences and
the mapped heavy bond-order sets under these transformations.
An additional 78 aromatic, cyclic, branched and disconnected examples
with seven isotope assignments and five index orders gave 2,730
searches and 11,760 structures. These checks also passed, including
generic stereo-free identity under permutation for each assignment.
These are bounded local comparisons. The focused JUnit cases above
are the committed regression suite.

For the ordinary H paths, restart enumeration from every product and
compare mapped sets and generic IDCodes with the original input.
The one-way criterion means that at least one product cannot generate
the starting structure again. Count each starting structure only once.

| Measure | Unchanged | Joint proposal |
| --- | ---: | ---: |
| Directed input and product pairs including self | 24,763 | 27,053 |
| Starts with at least one one-way result | 1,304 | 631 |
| Starts with a generic-ID or enumeration-count discrepancy | 1,863 | 631 |

No existing product was lost. Previously mutual pairs, equal mapped
sets and equal generic IDs remained so. Mutual membership was restored
for 1,619 existing pairs. Among the 2,290 new pairs, 265 are one-way.
There are **46 newly affected starting structures** among the 631.
For example, `C#CC=C=O` now yields itself, `C#CC#CO` and
`C=C=C=C=O`. The last still yields only itself. This is a remaining
limitation of longer transfer paths. The proposed change covers the
direct three-atom step and leaves that longer-path logic in place.

## Order of failure witnesses

A release replay of the proposed assertions first stopped at a different
sulfur check. In 12 fresh JVMs per unmodified build, the unspecified
iteration order of Map.of exposed either excess hydrogen or the product
count first. The counts of first failures at the product-count assertion
were 3 on the pin, 7 on 2026.12.2 and 6 on 4a80692d. The other runs first
encountered a hydrogen discrepancy. Iterating by sorted input label made
the product-count failure first in all 36 repeats. The patched build passed
12 of 12 before and after ordering. The cases, expected values and recorded
failure line were retained.
