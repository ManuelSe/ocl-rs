# Portable mapped alkene traces v1

The [fixtures](../validation/specs/alkenes.json) and
[scientific expectations](../validation/scientific/alkene-facts.json)
are separate hand-authored development inputs. These synthetic
reactions exercise geometry transport. They do not imply that a
chemical transformation has been observed.

## Protocol

* Read the exact ASCII reaction SMILES bytes without a trailing
  newline. The trace input digest is their SHA-256. Preserve input
  order and stable IDs. The application pin applies to every case.
* Use [BranchedTransit](../validation/differential/BranchedTransit.java)
  on the pinned JAR with UTF-8, single-dot separation, seed 19 and
  CIP helpers. Repeat with all slash and backslash marks exchanged.
  For each order run five independent steps, starting with a fresh
  parser each time. Read the source, rewrite mapped reaction SMILES
  and parse again, encode all native fields and decode without
  requesting coordinate invention, encode mapping only and decode
  first without and then with that request. Capture both sides
  separately, reactant first. Each step uses a fresh source.
* Record endpoints in ascending map order and sort bonds by this
  pair. At each endpoint list the two outer maps by increasing
  internal atom index. Zero in the second slot means an implicit H.
  Retain the raw parity. It is dimensionless. Values 1 and 2 denote
  opposite and same relative to the first-listed neighbors.
  Unspecified parity fails every case in this panel.
* Compare against the fixed higher external map on each end. The
  fact tables use ascending map pairs, so their order need not
  match the trace order. Exchange same and opposite for each end
  where the reference changed. All comparisons are discrete.
  The [trace schema](../contracts/alkene-trace.schema.json) applies
  per JSON line. The [case](../contracts/alkenes.schema.json) and
  [fact](../contracts/alkene-facts.schema.json) schemas apply to
  the complete input documents.

## Independent derivation

In the sequence F/C=C/Cl the terminal groups are opposite. Reversing
both slashes preserves this relationship. Changing only one inverts
it. For a branch, place the other substituent on the opposite side
from its partner. Thus when F and Br are opposite in mark-on-branch,
Cl and Br are on the same side. In map-over-mass, Cl and Br have
higher map IDs than F and I. Switching both ends preserves the
F–I relationship even though I outranks Br by atomic number. The
shared-flip case reverses the single bond between two double bonds
and therefore inverts both relationships. The mapped pair
fixes the order in shared-reverse regardless of the written direction.
See the [SMILES convention](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
and the larger [grant comparison](branched-grants.md).

Twelve reactions cover fourteen sites, two roles, two orders and
five stages, giving 280 comparisons per run. Both assertion modes
and two fresh captures matched. An independent RDKit 2025.09.3
[reading](../scripts/alkene_cross.py) of both input directions agreed on all 56 relations.
Eighteen fixture or trace corruptions were rejected and an index
exchange with a compensating parity flip was accepted. The replay
test also rejects a stale JAR digest, damaged content, a parity
change with a recomputed digest and a duplicate key.

## Replay

Use the prepared environment. The runner writes observations to
the new candidate folder. Each Java process has a 60 second limit.
The comparison checks the input digests, pin, schemas, probe,
driver, local JAR and complete ordered observations. No candidate
is promoted or included in the public request interface.

```bash
python3 scripts/project.py reference-candidate
python scripts/alkene_traces.py "$candidate"
python scripts/test_alkene_traces.py
```

Set candidate to the newly printed folder. The [checker](../scripts/alkene_traces.py)
compares facts and structure. The digests alone cannot authenticate
who produced the observations. These extra runs do not supply
new JaCoCo or JUnit counts.
