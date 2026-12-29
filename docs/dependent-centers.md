# Dependent tetrahedral configurations

[DependentCentersTest](../validation/java/src/test/java/DependentCentersTest.java)
extends the [odd-chain argument](odd-chains.md) to multiple unmarked
sites. In a methyl-terminated chain of three, five or seven CHX sites,
the halogen sequence reads the same from either end. With a H at each
site and carbon paths of unequal length away from the middle, every
off-center choice is independent. The central carbon initially has two
equivalent branches.

## Independent expectations

Write one bit for each local orientation in the order previous carbon,
halogen, next carbon and H. End exchange reverses the bit order and
complements every bit. This cannot fix the word since the central bit
changes. The 2ⁿ assignments have 2ⁿ⁻¹ identities. If the two branch
words read outwards are equal, no central orientation exists. This
occurs when every pair equidistant from the middle has opposite bits.
In these assignments both values of the unused bit give the same
identity. The count of assignments is distinct from the count of
molecules. A mirror complements all bits without reversal. With mirror
skipping enabled, restore each complement before testing completeness.

For the unsymmetrical control the chain ends in methyl and hydroxyl.
No end exchange is possible. Separately three and four identical
branches bearing a single variable site each cannot all be different
because only two local configurations are possible.

## enumeration-004

With CC(F)C(F)C(F)C, input validation passes. The pin returns four
permutations. Two have unknown central parity and are rejected by
StereoMolecule.validate for under- or overspecification. The other
two have no central parity. This leaves three distinct IDCodes, two
of them not fully specified. Preparation through parities, CIP or
simple symmetry does not recover the missing assignments.

The proposal uses a copy and temporary labels to detect a potential
center. The initial version required an acyclic saturated carbon and exactly one matching
pair of neighbors. In the first trial a redundant wedge survived when
the two branches remained equivalent. The revision recalculates the
parities, removes that wedge and updates the helpers. Check each
product's stereo problems, validation, keyed orientation and isomer
index. Test encoding and decoding of complete products and preserve
input identity. The revised example gives eight permutations covering
four valid identities. The correction does not promise unique products.
The extra choices cost time and can increase the permutation count, so
the count guard in enumeration-002 is included in the same review.

Four checks passed on the pin, following release, comparison parent and
previous combined tree. The two symmetric tests failed on all four
when corrected results were required. Four passed on the isolated fix.
The full combination including PR 335 passed all twelve cases with
the [earlier enumeration tests](stereo-enumeration.md). The result
does not generalize to ring centers, relative stereo groups, partially
marked drawings with preexisting stereo errors, or newly distinguishable
double bonds. No conformational stability claim is made.

## Two independently variable pairs

[BranchedCentersTest](../validation/java/src/test/java/BranchedCentersTest.java)
checks the same failure for a carbon attached to two CH(F)CH₃ branches
and two CH(Cl)CH₃ branches. Each pair has three unordered assignments,
RR, SS or RS. Only RS on both pairs distinguishes all four neighbors.
That combination has two central orientations. This gives 3 × 3 + 1 = 10
identities. The test separately constructs all orbits by exchanging
either pair and reversing the central bit. It restores complements when
mirrors are skipped. Reverse the order of F and Cl and substitute Br
to check independence of species and atom indexing.

The pin and the first draft each give 16 permutations, nine IDs and
four unresolved products. The revised draft gives 32 permutations,
ten IDs and no unresolved products. All validate. A methyl pair that
cannot be distinguished keeps the central atom nonstereogenic.
Three helper requests and both mirror modes were checked. The two
new tests and the four earlier ones passed both on the revised
standalone patch and on the pooled patch. Both count boundary checks
passed there too. All 14 passed with the other proposals. This does
not extend detection to three or four equivalent branches containing
multiple remote sites. See also the separate [chirality
classification](pseudo-stereo.md#two-different-pairs-of-arms).
