# SMILES and SMARTS interoperability

[SmilesAuditTest](../validation/java/src/test/java/SmilesAuditTest.java)
uses fresh SmilesParser instances in explicit SMILES or SMARTS mode,
CIP helpers, IsomericSmilesCreator and fresh SSSearcher instances with
the default existence test. All inputs are synthetic. Atom indices are
zero-based, user map numbers are preserved literally when requested and
all comparisons are exact. Run `python3 scripts/project.py test-java` after
the generated inventory is integrated.

## Independent checks and transformations

- Four zwitterionic alanines combine two isotope placements with two
  opposite configurations. The atom table is keyed by six unique maps.
  Check all five edges, bond orders, atomic numbers, masses, charges and
  hydrogen counts. Swap nitrogen and oxygen indices and repeat. Without
  the mapping flag every output map is zero and all four identities
  remain distinct. For the mapped alkene the two higher-priority halogens
  lie on opposite sides with equal slash directions and on the same side
  with opposite directions.
- Both aromatic and Kekulé output are tested against the following
  counts. Only implicit hydrogens are present. A fused ring edge is
  counted once. The benzoate anion and its sodium ion sum to zero charge.

| Molecule | Atoms | Bonds | H | Aromatic bonds | Charged atoms |
|---|---:|---:|---:|---:|---:|
| Aspirin | 13 | 13 | 8 | 6 | 0 |
| Pyrrole | 5 | 5 | 5 | 5 | 0 |
| Naphthalene | 10 | 11 | 8 | 11 | 0 |
| Sodium benzoate | 10 | 9 | 5 | 6 | 2 |

- Each mapped amide query requires the carbonyl C, O and N and a
  specific hydrogen count on nitrogen. Acetamide, N-methylacetamide
  and N,N-dimethylacetamide each satisfy exactly one query. An ester and
  an amine lack the required connectivity and must fail all three.
- Empty and null writer inputs yield an empty string. Malformed rings,
  brackets and excess closing parentheses are rejected. The existing
  [permissive opening parenthesis](state-traces.md) is retained for
  `C(C`, which is read as ethane. The same parser accepts a subsequent
  valid cyclopropane.

## Compatibility observations

The pinned Canonizer.cipComparePriority compares direct carbon masses
before expanding ligand shells. On `[C@@H]` with the traversal N,
methyl, carboxylate, H, OCL therefore assigns S with a carbon-13
carboxylate but R with a carbon-13 methyl. Both placements are checked
as OCL observations. The [priority audit](cip-audit.md) shows why the
carboxylate must take priority in both placements. Graph, map and handedness preservation
are tested separately from that convention.

Naphthalene initially yields `c1ccc(cccc2)c2c1`. After writing Kekulé
SMILES and parsing again the aromatic spelling is `c1cc2ccccc2cc1`.
The traversal ranks neighbours using the explicit bond order. Both
spellings and unchanged canonical IDCode are checked. This does not
establish a unique text representation across resonance assignments.

## Pending discrepancies

Each regression in the project expects the pinned failure. A corrected
result must trigger review. Each separate control is runnable on its own.

- **smiles-001** — excludedElements and atomListControl. The atom list
  in `[!#7;!#8]` is combined with a wildcard exclusion flag. The writer
  ignores that flag when formatting the list and returns `[N,O]`.
  Carbon is lost and nitrogen and oxygen are accepted. Conjoined negated
  atomic numbers restore the intended selection for one or two excluded
  elements, including a map and a two-hydrogen condition.
- **smiles-002** — combinedBondModes and bondControl. Combining mapping
  with SMARTS suppresses the bond type alternatives in `[C:5]-,=[O:7]`
  and the ring and chain qualifiers in separate carbon queries. The writer
  compares the entire mode to a single flag in two places. Masking that
  flag restores both methanol and formaldehyde hits and distinguishes
  ethane from cyclopropane. An additional Kekulé output flag is covered.
- **smiles-003** — chargeSigns and chargeControl. For a nitrogen query
  with no explicit charge and only positive charges permitted, a plus
  sign is appended by both atom and feature formatting. Reparse gives
  charge +2, missing ammonium. The negative case similarly misses
  `[NH2-]`. Writing one sign restores the documented source approximation
  by a unit charge. A sign predicate can also admit larger magnitudes.
  Those are still outside this approximation. Neutral queries and explicit
  charges of magnitude one and two are checked separately.

## Local comparison evidence

Eleven tests passed on the pin 8b796f0e and snapshot 2d39ecf3. The
snapshot JAR SHA-256 was
`a7e5a3e6b892b1958384072eb8ee9dacaa92b258d3f3a56c124f1a079c7ece73`.
The writer source was identical on both builds. For local comparisons,
the writer alone was recompiled and placed first on the class path.
The proposed corrections were checked with a separate copy of the tests
requiring the intended outcomes. These JUnit Platform results were the
same on both builds. No tests were skipped.

| Writer | Passed | Expected failures with corrected assertions |
|---|---:|---|
| Original | 8 | All three |
| Exclusion change only | 9 | Bond and charge |
| Bond change only | 9 | Exclusion and charge |
| Charge change only | 9 | Exclusion and bond |
| All three changes | 11 | None |

The controls cover a subset of the OCL SMARTS dialect. Recursive queries,
explicit hydrogen maps, pseudo-elements, stereochemical SMARTS and
cross-toolkit interpretation remain open. No scientific exception has
been approved.
