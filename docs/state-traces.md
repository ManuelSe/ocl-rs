# Graph traces v1

[Cases](../validation/specs/states.json) and [independent predicates](../validation/scientific/state-facts.json)
share the locked source. They are hand-authored UTF-8 development data. SHA-256
digests live in validation/datasets/SHA256SUMS. Each case has a unique ID and
category. Use the three contracts named states, state-facts and traces. The
offline executor accepts validated fixtures only. The public pilot allowlist
has not changed.

## Replay

Run `python3 scripts/project.py reference-candidate`. Each new directory under
reports/local contains states.jsonl and state-inputs.json beside pilot files.
Compare states.jsonl with validation/reference/states.provisional.jsonl using
git diff --no-index. Never promote a candidate automatically. The candidate
and baseline are observations. Only the facts and relations define scientific
predictions. Reproduce with two separate JVMs via `python3 scripts/project.py verify`.
Exact v1 comparison covers all keys, types, list order, IDs and strings after
canonical JSON serialization. Counts, discrete flags and identities have no
numerical tolerance. A timeout of 60 seconds aborts the entire capture.

## Semantics

Start at frame zero with a null SMILES for a new empty StereoMolecule or
parse the supplied string using the [pilot settings](../contracts/README.md).
Each edit acts on the previous prepared table, then records another frame.
Indices are zero-based. addAtom takes atomic number as index. addBond takes
the two atom indices as index and value and creates a single bond. charge
(elementary charges), isotope (mass number, zero for natural abundance) and
map (manual positive tag) take atom index and integer value. order sets the
indexed bond to single, double or triple. deleteAtom and deleteBond remove
the indexed item. Deletion compacts tables before the next raw snapshot.

Each frame records the raw atom and edge tables and helper mask before
preparation. The atomMap and bondMap arrays run from raw to prepared indices.
They are distinct from chemical atom mapping tags. Request cHelperCIP on
initial parsed structures and cHelperRings for empty and edited states. Record
statusAfter at this point, before getIDCode may further elevate the mask.
Counts and indexed info cover the relevant prefix excluding ordinary terminal
hydrogen. Raw and ready tables include every retained atom and bond. Stereo
fields are null when no CIP preparation was requested. For parsed structures
zero means unassigned, one R/M or E/P, two S/P or Z/M, three a CIP problem.
Parity is index-relative and uses OCL flags. The radical field is the OCL
integer mask. Ring sizes are vertex counts and zero means acyclic. Distances
are topological. No coordinate precision claims follow from these traces.

For these ordinary covalent graphs, cutting an edge gives an independent
check of its smallest cycle via shortest path between its endpoints plus
one. The smallest incident cycle determines vertex size. This checks the
location of rings even if a swap preserves aggregate counts. The mapped
raw and ready tables must agree for every endpoint, order, isotope, charge,
label and tag. The scientific comparator also checks exact indexed CIP
values, isotopic reversals, symmetry and specified identity relations.

## Additional exhaustive tests

[CanonicalOrbitTest](../validation/java/src/test/java/CanonicalOrbitTest.java)
enumerates 720 permutations of each of five six-carbon trees. The chain can
reverse. The two methylpentanes permit exchanging two equivalent branches.
The geminal dimethyl structure permits permuting three terminal methyls.
The vicinal dimethyl structure permits two independent methyl exchanges and
an end exchange. Dividing 720 by 2, 2, 2, 6 and 8 gives 1,290 labelled trees.
This exhausts the six-vertex trees allowed by carbon tetravalence because
the Prüfer sequence has four entries with six choices each and only six
stars exceed degree four. Every tree requires fourteen implicit H. Labels
must collapse to five distinct identities and canonical maps must recover
all edges, nonedges and implicit hydrogen counts after decoding.

[RingStateTest](../validation/java/src/test/java/RingStateTest.java) closes
and opens simple cycles of sizes 3–24. Reduction of one double bond in
benzene breaks aromaticity without breaking the cycle. Reversing the edit
restores it. Separate tasks compare 100 independent parses on four threads
to serial results. Do not infer shared mutable molecule safety. A 32-length
parser sweep preserves a pinned permissive behaviour. The [parser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L683)
checks closing parentheses while scanning but permits a trailing opening
parenthesis. An unmatched ring index or excess closing parenthesis returns
null. Never treat parse success as chemical validity.
