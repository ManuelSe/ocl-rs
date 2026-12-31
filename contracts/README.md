# Version 1 protocol

Run python3 scripts/project.py runner after setup. UTF-8 JSON Lines on stdin
and stdout, LF framing, optional final LF, 65536 bytes per line. Send unique
ASCII IDs per batch, 1–64 characters, values at most 4096 UTF-16 code units,
1–64 independent non-nested rows, no options. Preserve order, including failures.
Use request.schema.json and response.schema.json. Version takes an empty object,
inspect and idcode take SMILES, decode takes the original IDCode string. Preserve
escapes and control characters exactly. Unknown operations, malformed records,
invalid UTF-8, oversize input and Java null yield typed errors. Missing or
unrecoverable envelope fields are null. Recover at the next LF. Caller imposes
a 60 s whole-capture timeout and discards partial captures. Use trusted bounded
development fixtures only. No process sandbox or hard per-row CPU limit.

Index table rows from zero in post-helper Java order. No promise of SMILES
index preservation. atoms excludes plain H, allAtoms includes retained H,
bonds counts all retained bonds. Aromatic edges require both ring and aromatic
flags. z is atomic number, mass is isotope number (0 unspecified), charge in
elementary charges, radical is OCL's integer flag. All counts are dimensionless.
No coordinates, floats or nonfinite values in v1. Binary payloads use standard
padded base64. Diagnostics stay off stdout. Timing lives in separate reports.

Batch and depiction fixtures are synthetic. The collect example carries the
validity mask in each row. The depiction is a 1-pixel PNG transport fixture with
synthetic metadata, opaque expiring SDF handle and a compact JSON text fallback.
No renderer, SDK server, Open WebUI integration or client evidence exists.
The planned tools and isolation policy are in [architecture](../docs/architecture.md).

### Mapped alkene fixtures

The [development protocol](../docs/alkene-traces.md) defines
alkenes.schema.json, alkene-facts.schema.json and alkene-trace.schema.json.
They describe offline inputs, judgments and candidate JSON lines.
