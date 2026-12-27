# Tautomer limits, molecule ownership and packed orders

[TautomerStateTest](../validation/java/src/test/java/TautomerStateTest.java)
exercises all eight public entry points of
[TautomerHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TautomerHelper.java)
on OpenChemLib 2026.12.1. It complements the
[identity and transfer tests](canonizer-util.md). The two process-wide
settings are used under JUnit isolation. Each limited construction
restores stdout and the source defaults of 100,000 and warnings enabled
in a finally block. Nonpositive caps and concurrent changes of these
settings are outside this test.

## tautomer-004 · positive limits and warnings

Each isolated ethanal component has two allowed arrangements of its
C–C and C–O bond orders, (1, 2) and (2, 1). For n indexed components
this gives 2ⁿ combinations, including the input. Atom indexes distinguish
components even when the molecules are identical. The checks read the
bond orders of each emitted structure and reject duplicate masks.
For one through five components the unrestricted counts are 2, 4, 8,
16 and 32. A caller-supplied molecule is reused throughout. Exhaustion
returns null without clearing the last result.

The positive maximum is interpreted as including the input form.
For one to three components every cap from one through 2ⁿ + 1 is
tested with and without warning suppression. A warning that the
maximum was exceeded is expected only when a distinct arrangement
was excluded. On the pin the check takes place after each complete
expansion. Two ethanals at a limit of one yield three forms. Three
ethanals at a limit of five yield six. Even ethanol at a limit of one
triggers the warning although there is no alternative.

The candidate checks the bound at insertion, counts only distinct
arrangements and marks changed bonds only for accepted forms.
When the total equals the cap, more queued candidates may need to
be examined to determine whether any distinct form was excluded.
The selected subset follows discovery order. No canonical choice of a
truncated subset is assumed. A conjugated aldehyde and two labelled
aldehydes exercise direct and vinylogous transfers at a cap of one.

## tautomer-005 · reusable generic result

When only one form is available, createGenericTautomer returns the
internal template. Passing that result to getNextTautomer as the output
container clears the template. Ethanol then has zero atoms. A change
to the name on one generic result is also visible on the next result.
The candidate returns a compact copy. Five fixtures include carbon-13,
deuterium, tetrahedral stereo and a salt.

The existing multiple-form branch already creates independent copies.
For two or three disconnected regions the tests require single bond
types with single and double query alternatives. Each carbonyl or enol
contributes two π electrons. D and T are counted separately within
each region. The returned region array is shared and treated as borrowed.
For `[2H]CC=O` the source D is at index 0. The observed region array
[1, 1, 1, 0] follows the helper's reordered atoms, matching both emitted
forms with D at index 3. No source-order mapping is assumed.

## BondOrders

The nested class has package access. The default-package test uses
reflection only for its public constructor, compareTo, setBond and
copyToTautomer. These calls cannot be attributed as direct bytecode
calls in the API inventory. No private fields are inspected.

Two-bit fields occupy signed 32-bit words in increasing bond order.
An inert carbon chain shifts the two variable bonds to start at
positions 0, 14, 15, 16, 30, 31 and 32. Comparisons check equality,
ordering at the sign bit and antisymmetry. Field replacement with
orders 0 through 3 is a storage check only. It does not assert chemical
validity of those artificial combinations. Only bonds flagged as
variable are written back. A variable double bond is crossed outside
a ring and ordinary in the cyclohexanone ring.

## Verification

Seven targeted Maven tests passed without skips. The pinned observations
passed twice on 8b796f0e and once each on 2026.12.2 and 4a80692d. In a
separate test copy with `PIN = false` only cap and reusableGeneric failed
on all three original builds. Each isolated snapshot patch corrected
its own failure. Both fixes together passed all seven on pin and
snapshot. The two complete Java 8 examples were checked on the original
builds, their isolated changes, both fixes on the pin and the combined
snapshot with tautomer-001. All seven tests and the three corrected
transfer regressions passed together with tautomer-001 on pin and
snapshot. An initial adjacent run lacked Gson. With the Maven dependency
restored all 39 adjacent tests passed before and after both changes.

Standalone JaCoCo measured 297/308 lines, 228/290 branches and 22/22
methods in TautomerHelper, plus 19/19 lines, 15/16 branches and 4/4
methods in BondOrders. Run `python3 scripts/project.py test-java` for
integrated verification.

An exploratory check used the 10,988 neutral C/N/O/S chains described
in the earlier transfer review, with ordinary H. The two new changes
preserved every default-limit mapped bond-order set, region array and
label-aware generic IDCode, both on the snapshot and on the snapshot
with tautomer-001. For each input, limits from one through one above
the full count were checked. The input always remained present, the
set was a subset of the unlimited enumeration, its size was the smaller
of the bound and the full count, and the marked generic bonds matched
exactly the bonds varying in the subset. These checks covered 35,751
limited searches without the transfer change and 38,041 with it.
They do not establish general closure of the tautomer rules.
