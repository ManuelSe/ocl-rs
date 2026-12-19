# Reference custody
Any contributor can propose evidence on a separate review change. Keep raw outputs
provisional in reports/local/candidate-* via python3 scripts/project.py reference-candidate.
Compare observations.json with validation/reference/provisional.json using git diff --no-index.
Rebuild from a clean pin, run verify and explain every field change. CI compares protected
validation, inventory, contracts, scripts and pin paths against the PR base. Require independent
review of changed inputs, checksums, mappings, source semantics, controls and tolerances.
The reviewer records identity, date, scope, digests and findings in docs/decisions.md.
Only the maintainer promotes explicitly after review. No generator may promote or bless.

For state traces compare states.jsonl with validation/reference/states.provisional.jsonl.
Check cases against state-facts.json before examining observed codes. Confirm both
the raw and mapped tables, every helper phase and complete key order. Run
python3 scripts/project.py mutation-java and python3 scripts/project.py coverage-java.
Keep pending discrepancies visible in validation/deviations/open.json. An automated
second opinion does not approve a deviation or unlock the gate.
