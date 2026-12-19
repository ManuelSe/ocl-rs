# OCL-RS | Codex project brief and bootstrap instructions

**Project decision record · 18 December 2026 · revision 1**

## Start here

Give this file to Codex in the intended project directory. Suggested opening prompt:

> Read the entire attached OCL-RS brief. Execute the **Bootstrap** milestone in this workspace, including the working Java validation pilot, repository instructions, project skills and verification. Use the agreed decisions in the brief. Resolve routine implementation choices yourself and document them. Run the checks, fix failures you can resolve and report the evidence using the handoff template. Stop at the Bootstrap boundary. Keep Rust implementation blocked until Java Reference Validation 1.0 passes. Do not push or publish anything.

**To Codex:** This is an implementation assignment. Create a working repository and run its checks. The later milestones define design constraints for setup and work for future sessions. A roadmap alone does not complete Bootstrap. Use the current working tree as the source of truth on subsequent runs. Preserve completed work and resume from evidence. Keep this brief in `docs/project-brief.md`, preserving any user-supplied original. Record later decisions separately.

### What success means

| Milestone | Evidence | Permission to proceed |
|---|---|---|
| **Bootstrap** | A fresh checkout can exercise real pinned Java OCL, verify independent expectations, reproduce reference results and catch an injected discrepancy. The inventory, skills, CI and backlog exist. | Report **Ready for Java validation**. End the initial assignment here. |
| **Java Reference Validation 1.0** | Comprehensive Java coverage and independently reviewed scientific evidence meet section 5 for all computational domains. | Only a verified gate opens implementation of Rust chemistry. |
| **Native port** | Each component meets its own compatibility, performance and interface criteria. | Release only the verified scope. Publish coverage gaps. |
| **Extensions and maintenance** | Independently versioned scientific changes, continuous upstream monitoring and regression evidence. | Keep the official behaviour available for the declared upstream version. |

A successful pilot never counts as comprehensive validation. Do not write Rust implementations, stand-in chemistry algorithms or bindings to an unverified core during either Java milestone. Design the Python, batch and MCP contracts now. Use the Java runner for development fixtures only. The production package must have no Java dependency.

## 1. Agreed product and engineering decisions

- Build an independent Rust implementation of [Actelion/OpenChemLib](https://github.com/Actelion/openchemlib). Working repository name `ocl-rs`, Python import `oclrs`. Check availability and naming rights before publishing. Do not imply upstream endorsement.
- Aim for the entire computational library, including 2D depiction, reactions, shape and pharmacophore methods, 3D algorithms and docking. Inventory Swing, JavaFX and editor functionality too. Track desktop UI parity as a separate deferred workstream. Never describe a computational release as full desktop parity.
- Use a hybrid port. Preserve public concepts, class names, accessible operations, subtype usability, algorithms, data formats, defaults, error semantics and observable effects. Give Rust freedom over ownership, composition, storage and execution. Record mismatches explicitly.
- Target at least warmed-up Java throughput and comparable or lower peak memory for equivalent workloads. Measure by component. Speed never excuses scientific drift.
- Provide PyO3 bindings, maturin wheels and an idiomatic Python convenience layer over the same native implementation. Batch and streaming operations are first-class. Offer a Rust API and CLI.
- Include an optional Python MCP server with local stdio and Streamable HTTP for Open WebUI. Establish schemas, artifacts, client tests and transport boundaries during design. Ship a working MCP path alongside the first native capabilities.
- Keep scientific compatibility separate from new science. No global legacy switch or blanket duplication of implementations. See section 8.
- Track upstream changes continuously through a pinned submodule, semantic mapping, reproducible reference builds and reviewed updates. No automatic baseline replacement.

## 2. Execute Bootstrap in this order

### 2.1 Inspect and initialize

1. Read applicable instructions. Inspect the directory, Git status, remotes, existing configuration and tool versions. Use the designated empty or existing OCL-RS repository. If inside another project, isolate work in an unused `ocl-rs/` directory. Never convert the original OCL checkout into this project. Preserve user edits and avoid destructive resets.
2. Initialize local Git if needed. Keep work local. Do not create a remote, publish packages, post issues, upload molecules or change account settings. Use project-local tooling and locked dependencies where possible.
3. Add `https://github.com/Actelion/openchemlib.git` as `upstream/openchemlib` using a Git submodule. Start with the reviewed [2026.12.1 source snapshot](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf) at `8b796f0e9e24d0e216baf42419806ed62f863ccf`. Verify the commit, POM version and clean working tree. This is a reproducible starting point, not a claim about the newest release. Report newer upstream changes separately. Never silently substitute HEAD.
4. Keep the submodule unchanged. Build from the pin in an isolated temporary copy or build directory. Inspect the upstream build first. Use a compatible JDK and Maven with pinned plugins and a reproducible wrapper or equivalent. Ensure the test classpath resolves the locally built artifact. Record source SHA, actual artifact digest, resource hashes, dependency versions and toolchain in build provenance. Guard against a same-version artifact in a shared Maven cache.
5. Retain upstream copyright, BSD-3-Clause terms and applicable notices. Audit individual source files, compiled resources, parameter sets, dependencies, models and datasets separately. Record redistribution restrictions. Leave licensing of original contributions as a documented decision for the owner if unresolved.
6. Create the instructions and skills in sections 3–4. Read newly created guidance explicitly in this session. Avoid relying on automatic discovery during a session already in progress.

### 2.2 Establish the repository layout

Use these locations consistently. Adapt existing project conventions where necessary and document the mapping. Create real files for Bootstrap. Reserve future paths in architecture documentation until they have working content.

| Path | Purpose |
|---|---|
| `README.md`, `AGENTS.md`, `.agents/skills/` | Quick start, durable project rules, executable workflows |
| `docs/` | Project brief, decisions, architecture, validation policy, API mapping guide, progress, handoff and extension policy |
| `upstream/openchemlib/`, `upstream/upstream.lock` | Original read-only source, URL, version and exact commit |
| `inventory/` | Generated Java declarations, resources, dependency graph, coverage, schemas and separately maintained component mappings |
| `validation/java/` | Standalone Maven project with JUnit tests and Java reference CLI |
| `validation/specs/`, `validation/datasets/` | Shared cases, schemas, provenance, licenses, retrieval and checksum manifests |
| `validation/reference/`, `validation/scientific/`, `validation/regression/` | Reviewed Java observations, independent expectations, reduced historical examples |
| `validation/differential/`, `validation/deviations/` | Comparators, negative controls and versioned discrepancy records |
| `benchmarks/`, `scripts/`, `.github/workflows/` | Reproducible workloads, local commands and matching CI |
| `contracts/` | Versioned runner, Python batch, tool and artifact schemas with valid and invalid examples |
| `reports/` | Generated summaries and evidence. Ignore bulky outputs, caches, private data and machine-specific files. |

### 2.3 Deliver a working vertical pilot in Java

Implement a standalone Java test project runnable against the pinned source without changing any upstream file. Build a long-lived UTF-8 JSON Lines reference process. One input record produces one output record, including on recoverable failure. Keep diagnostics on stderr. Avoid reflection-based arbitrary method execution. Start with an explicit allowlist of operations.

Minimum operations are version, parse and inspect, canonical IDCode, IDCode decode and a batch of independent requests. Exercise the real `SmilesParser`, `StereoMolecule`, `Canonizer` or equivalent public entry points. Confirm signatures and helper prerequisites in the pin. Verify both success and failure semantics. The Java convenience parser can return null on failure. Preserve that observation even if the transport reports a typed error.

Example input records, with the exact schema to be checked into the project:

```json
{"schema":1,"id":"a","op":"inspect","input":{"format":"smiles","value":"c1ccccc1"},"options":{}}
{"schema":1,"id":"b","op":"idcode","input":{"format":"smiles","value":"C[C@H](O)F"},"options":{}}
```

Return the request ID, schema, operation, status, typed result or error, warnings and reference identity. Define units, indexing, atom mapping, missing values, timeouts, invalid UTF-8 handling, exceptional floats and binary encodings. Separate scientific payloads from timing and machine metadata. Never leak stack traces or molecule contents into routine logs. Test fragmented input, malformed JSON, multiple requests, an invalid molecule followed by a valid one, and batch results associated with their original IDs.

**Pilot acceptance targets** are practical minimums for this setup assignment. They do not establish scientific sufficiency.

- At least 30 distinct curated inputs across at least 10 chemical or failure categories. Include benzene, fused rings, disconnected salts, zwitterions, ordinary and isotopic H, stereoisomer pairs, double-bond stereo, labelled atoms, symmetry, radicals or unusual valence, and malformed input. Include at least one structure represented beyond SMILES where required for full fidelity.
- At least 10 independently justified chemical assertions, 5 metamorphic or stateful checks and 3 distinct negative controls. Report unique structures, cases and assertions separately. Keep exact observed Java IDCodes separate from independently established facts.
- Verify benzene has six carbons and six aromatic ring bonds under the specified OCL perception settings. Verify equivalent input traversal preserves canonical identity and a defined enantiomer pair remains distinct. Exercise helper arrays before and after a graph edit. Compare the edited structure with a freshly built equivalent. Include explicit-H renumbering with a recorded mapping.
- Capture deterministic Java observations twice in fresh processes. Compare canonical payloads and fail on drift. Mutate copies in a temporary directory to demonstrate detection of a wrong IDCode, changed atom count and missing result. Verify a type, count or schema failure cannot silently disappear. Keep the tracked baseline intact.
- Add one reproducible Java benchmark workload with warm-up and measured iterations. Record its environment and inputs. Treat this as harness verification, with no Rust speed claim.
- Add a schema-validated MCP depiction example and batch error example using synthetic metadata. Clearly label fixtures. Do not present a mock response as an Open WebUI integration test.

### 2.4 Inventory the entire pinned project

Use Java source analysis with symbol resolution or a comparable parser and cross-check compiled public signatures. Avoid regex-only inventory. Include package, nested types, inheritance, constructors, overloads with full signatures, visibility, constants, enums, deprecated members, exceptions, inherited availability, resource consumers and source links at the pin. Record parser failures, unresolved dynamic dependencies and generated code. Include test and example locations. Distinguish declared, inherited and compiler-generated members.

Generate stable IDs and deterministic ordering. Keep generated declarations separate from curated mappings. Group mutually dependent classes together before planning parallel work. For each component track dependencies, resource digests, API IDs, Java test IDs, expected outcomes, independent evidence, known deviations, port destinations, Python names, MCP relevance, benchmarks, owner and current status. Generate a human-readable coverage table with denominators and gaps. Fail checking on vanished signatures, duplicate IDs, orphaned mappings or unexplained exclusions.

### 2.5 Make it reproducible

Provide a single documented command interface such as `python3 scripts/project.py <command>`. Use portable argument handling, explicit exit codes and pinned development dependencies. Implement these commands during Bootstrap and use them in CI.

| Command | Observable result |
|---|---|
| `doctor` | Checks Git, submodule pin, JDK, build tools, Python and prerequisites. Reports actionable failures. |
| `build-java` | Builds or verifies the pinned jar and records provenance. |
| `inventory` | Regenerates stable source/API/resource inventory and a gap report. |
| `test-java` | Executes JUnit and shared pilot specifications against Java. |
| `reference-candidate` | Writes a fresh, isolated candidate observation set. Never updates accepted expectations in place. |
| `verify` | Checks schemas, inventory consistency, Java tests, repeatability, reference comparison, negative controls, project skills and phase rules. Fails on zero collected tests. |
| `benchmark-java` | Executes the pilot workload and records results. |
| `upstream-check` | Reports remote changes relative to the lock without changing tracked files. Support a local fixture comparison for offline tests. |
| `status` | Prints milestone, counts, outstanding discrepancies and next eligible tasks, including the explicit Rust gate state. |

Provide a documented clean setup command and a short verification command. Test a fresh checkout with submodules, or use an isolated equivalent of the exact proposed tree including uncommitted files and disclose the difference. Repeat setup to demonstrate idempotence. Check generated outputs for unwanted absolute paths, timestamps and secrets. CI should run the same checks on pull requests and a scheduled read-only upstream scan. Pin third-party actions and keep permissions minimal. Distinguish local validation from hosted CI actually observed.

If network or tooling prevents any acceptance check, finish independent work, document the exact missing prerequisite and give the rerun command. Never claim readiness from static scaffolding or simulated chemistry.

**End Bootstrap after completing the handoff in section 11.** The remaining sections specify files to write now and policies for the subsequent work.

## 3. Write the repository instructions

Create a concise root `AGENTS.md` using the following text. Merge existing guidance carefully. Replace example command paths with the actual tested commands and link to the real files. Keep detailed procedures in project skills and documents. Add scoped rules in `validation/AGENTS.md` for reference integrity and later in implementation directories as needed. Never place project instructions in the submodule.

```markdown
# Working on OCL-RS

## Start every task

Read docs/project-brief.md, the latest decisions and the current handoff. Run
python3 scripts/project.py status and inspect the working tree. Select a ready
component with satisfied dependencies and read its upstream mappings and tests.
Use the matching .agents/skills workflow. Preserve other work and keep scope narrow.

## Phase boundary

Java Reference Validation 1.0 is a prerequisite for Rust implementation.
A passing Bootstrap pilot cannot open the gate. If the gate is closed, work on
the Java suite, coverage gaps, contracts, data or infrastructure. Never edit a
status flag to bypass missing evidence.

## Scientific integrity

- Treat upstream/openchemlib as read-only. Verify the pinned SHA and resources.
- Read the relevant source, call sites, defaults and mutation side effects first.
- Keep Java observations, independent expectations and candidate outputs separate.
- Never generate an expected result from the implementation under test.
- Do not weaken tolerances, drop cases, change scientific defaults or rewrite
  accepted outputs to resolve failures. Submit evidence changes separately.
- Preserve atom mappings, charge, isotopes, query and stereo features, units,
  numerical order and bit semantics. Investigate every unexplained discrepancy.
- Reduce discrepancies to reproductions and retain regression tests. Record
  known upstream bugs with impacted versions, evidence and review status.
- Keep the official algorithm path stable. Give new science separate identities,
  tests, versions and provenance.

## Engineering

- Preserve class names and map public methods to predictable snake_case.
  Document overloads, inheritance, nulls, errors, defaults and convenience aliases.
- Keep core chemistry independent of Python and MCP. Design scalar and batch
  semantics together. Preserve input IDs and order under parallel execution.
- Prefer safe Rust. Require documented invariants and targeted review for unsafe
  code. Validate equivalence before optimizing. Benchmark against warmed Java.
- Run python3 scripts/project.py verify and the relevant component checks.
  Record commands, case counts, failures, skipped checks and actual evidence.
- Work in an assigned branch and worktree if parallelized. Coordinate ownership
  of shared schemas, dependencies, manifests and reference data.
- Do not expose private molecules, credentials or local paths in logs or uploads.
  Do not publish, push, open external issues or change remote settings unless
  authorized by the user.

## Finish

Update component evidence, coverage, API mappings, decisions and the handoff.
Describe changes, deviations, checks and remaining risks. Distinguish untested,
blocked, expected upstream failures and passing results. Never certify your own
scientific exceptions as independently reviewed.
```

The scoped validation instructions must additionally define who can propose a reference change, how an independent reviewer checks it, how to reproduce the diff, where candidate outputs live, and how to detect edits to protected inputs in CI. Keep ordinary fixture generation separate from promotion. During Bootstrap label newly captured observations as provisional until reviewed.

## 4. Create these repository-local Codex skills

For each row create `.agents/skills/<name>/SKILL.md` with YAML front matter, a unique `name` matching its directory, and a specific `description` saying when to invoke it. Write actionable procedures with inputs, preconditions, commands, evidence paths, failure handling and exit criteria. Reuse the project command interface. Include a worked example and a negative check. No empty templates. For future phases describe prerequisites and explicitly stop when unmet. Never invent commands that supposedly already work.

```yaml
---
name: analyze-upstream
description: Inspect pinned OCL declarations, dependencies and observed behaviour before planning a component or updating its mapping.
---
```

| Skill | Procedure and required output |
|---|---|
| `analyze-upstream` | Verify pin, inspect declarations, call sites, cached state, resources and dependency cycles. Produce a component dossier with source links, edge cases and unresolved questions. |
| `create-reference-tests` | Derive shared cases, JUnit tests, independent expectations and controls. Run on the pin twice, label provenance and submit candidate observations separately. |
| `port-component` | Verify both gates and source map. Write a behaviour contract, port one bounded component and link tests. Stop on missing reference coverage or ambiguous behaviour. |
| `validate-equivalence` | Compare complete keyed results, exact fields, mapped structures, numerical errors and stochastic evidence. Report missing, extra and duplicate cases and reduced failures. |
| `investigate-discrepancy` | Reproduce on a clean pin, isolate stage, shrink structure or operation sequence with chemistry intact, classify root cause and add a regression. |
| `benchmark-component` | Freeze workloads and environment, check correctness, run warm-up and repetitions, compare throughput, latency, scaling and memory. Save raw measurements and uncertainty. |
| `create-python-bindings` | Map signatures, subtype usability and errors. Add typed wrappers, scalar/batch tests, documentation, wheel and no-Java import checks. |
| `create-mcp-tool` | Define bounded schemas, provenance, artifacts and error handling. Exercise both transports, direct protocol tests and applicable Open WebUI paths. |
| `sync-upstream` | Diff pinned and candidate Java, map impact, compare both against native results when available, and prepare an isolated synchronization change. Never auto-promote. |
| `review-scientific-code` | Reproduce independently, check inputs and assumptions, inspect tolerances and changes to references, challenge edge cases and report blocking findings with evidence. |
| `update-documentation` | Regenerate API and coverage tables, validate links and examples, update decisions, provenance and handoff. Keep planned capabilities visibly distinct. |

Validate skill front matter, unique names, referenced paths and command availability for the current phase. Exercise the first two skills on the pilot and verify that `port-component` refuses a closed gate. Where a Codex session can verify discovery, check it in a fresh session. Otherwise report static verification only. See [Codex skills](https://developers.openai.com/codex/skills/) and [repository instructions](https://developers.openai.com/codex/guides/agents-md/).

## 5. Java Reference Validation 1.0

**Next assignment after Bootstrap.** Grow the standalone Java suite until it can characterize the full computational scope. The original Java implementation is the compatibility reference. Independent scientific reasoning and data determine whether its behaviour is chemically defensible. A passed comparison alone cannot establish correctness.

### Evidence model

Give each case a stable ID, category, input bytes or content digest, format, flags, operation sequence, units, atom mapping convention, expectation type, rationale or citation, comparator version, tolerance rationale, applicable pins and output fields. Store language-neutral cases in validated JSON or YAML. Keep source-specific unit tests for internals. Reuse the shared cases across Java, Rust, Python and relevant MCP operations.

| Evidence | Use | Guardrail |
|---|---|---|
| Java characterization | Reproduce the pinned observations, including edge behaviour | Never treat an observed value as independent validation |
| Independent scientific expectation | Published values, analytic answers, curated chemistry, geometry or mathematical constraints | Document provenance, units, protocol and uncertainty |
| Metamorphic relation | Predict a relation under a controlled transformation | State preconditions, including stereo, label and coordinate handling |
| Historical regression | Reproduce failure and fix, preferably on both sides of the upstream change | Keep the smallest faithful counterexample and issue link |
| Cross-toolkit comparison | Locate disagreements with RDKit or other tools | Resolve convention differences before calling either implementation wrong |

Use schema checks, property-based generation, mutation testing, parser fuzzing, targeted adversarial inputs, stateful operation sequences and differential comparisons. Ensure checks catch omitted outputs, timeouts, NaN, infinity, invalid encodings, sign and indexing errors. Report expected failures explicitly and flag unexpected passes for review.

### Minimum domain matrix

| Domain | Cases and checks |
|---|---|
| Graph and mutation | Empty and disconnected structures, salts, radicals, isotope and charge changes, unusual valence, metals, atom deletion, bond edits, cloning and cache invalidation. Compare with fresh reconstruction. |
| Hydrogen and helpers | Plain, mapped, isotopic, labelled and unusual bonded H. Test `getAtoms` versus `getAllAtoms` before and after valid helper initialization. Record permutations and bond remapping. |
| Rings and aromaticity | Fused, bridged, spiro, macrocyclic, charged and heteroaromatic systems. Compare memberships and aromatic assignments with the appropriate model. |
| Stereo and canonicalization | Enantiomers, diastereomers, meso, E/Z, axial, undefined, CIP, enhanced stereo groups, symmetric graphs, atom permutations preserving parity, missing coordinates and coordinate invention. |
| I/O and identity | SMILES, query features, IDCode and coordinates, MOL V2000/V3000, SDF, supported reaction formats, flags and failures. Use lossless round trips only where the format can preserve the data. |
| Search and reactions | Query atom lists, wildcards, exclusions, overlapping and symmetric hits, count modes, mapped reactions, transformations and conservation constraints where applicable. |
| Descriptors and prediction | Bit order, signed words, versions, parameters, similarity edge cases, empty vectors, models, training-domain caveats and failed predictions. |
| PheSA and 3D shape | Pharmacophore types, directions, volume encoding, alignments, scores, empty points and symmetry. Capture official negative receptor image behaviour. See section 8. |
| Coordinates and conformers | Random seeds, stereochemistry, clashes, ring strain, diversity and energy distributions. Test pre-minimization geometry separately. |
| Force fields | Atom types, parameter lookup, individual terms, analytical versus finite-difference gradients at multiple step sizes, rigid transformations, constrained atoms and convergence. |
| Docking and interactions | Preparation assumptions, coordinate frames, pose validity, scores, symmetry-corrected RMSD, ranking, enrichment and dataset leakage. Separate fixed-pose scoring from stochastic search. |
| Depiction | Atom labels, isotopes, hydrogen placement, bond stereo, highlighting, clipping and dimensions. Use semantic checks and reviewed image comparisons with pinned fonts. |
| Robustness and concurrency | Truncated files, malformed records, unsupported structures, bounded resource use, repeated calls, interleaving, determinism, batch failures, chunk sizes and thread counts. |

Use [issue 183](https://github.com/Actelion/openchemlib/issues/183) and [PR 184](https://github.com/Actelion/openchemlib/pull/184) as an early historical regression. Reproduce bicyclo[1.1.1]pentane before force-field minimization, including the reported seeds. Inspect unset angle targets and collapsed geometry. Derive defensible geometry bounds independently, document the controls and keep historical builds separate from the baseline.

### Data plan and scale

Start with manually curated chemistry. Add reproducibly sampled, license-compatible public structures from sources such as ChEMBL, PubChem and the PDB Chemical Component Dictionary. Track dataset release, retrieval, license, checksums, deduplication, sampling seeds, exclusions and distributions. Preserve raw inputs alongside transformations. Never filter away parse failures or deduplicate exclusively by the IDCode being tested. Separate development and held-out data.

Planning targets, adjustable with measured costs and documented coverage arguments:

- Fast pull-request suite with 2,000–5,000 curated edge cases and around 10,000 representative structures for inexpensive operations.
- Nightly stratified comparisons on 100,000–1 million structures for inexpensive operations.
- Release-scale validation on 1–10 million where feasible, plus thousands of curated 3D examples across appropriate jobs. Use smaller powered samples for costly methods.
- Historical failures and targeted affected cases on every relevant change. Do not automatically download enormous corpora during Bootstrap.

### Gate evidence and enforcement

Implement a machine-readable gate report before claiming Java Reference Validation 1.0. The Bootstrap `status` command must default to closed when evidence is missing, stale or malformed. Bind passing evidence to the upstream SHA, resource and corpus digests, test revision, comparator configuration and review record. A candidate upstream update must revalidate affected evidence before promotion.

1. Every inventoried computational component and public signature is classified. Every in-scope operation maps to executable coverage for its meaningful behaviours, overloads, defaults, state and failure modes. Explicitly justify grouped equivalents. Resolve unknowns. No deferral of hard computational components to make the gate pass.
2. Each scientific domain has independent evidence, documented edge cases and useful negative controls. Report per-domain coverage alongside line, branch and targeted mutation results. Explain surviving high-risk mutants. Raw test counts alone cannot open the gate.
3. Repeatable Java observations, baseline benchmarks, controlled stochastic comparisons and CI evidence exist. Reproduce in a clean environment. Report the actual corpus and failures.
4. All discrepancies are resolved or independently reviewed as bounded known upstream defects. Preserve a test of the correct science alongside a characterization of the defect. No unexplained failures, silent skips, unreviewed tolerance changes or missing required data.
5. An independent reviewer checks the evidence, particularly exceptions and numerical choices. Record reviewer, date, reviewed scope, digests and findings. A separate agent can challenge the work. Leave unresolved scientific judgements for the maintainer. Never fabricate sign-off.
6. Test the gate itself with missing mappings, stale digests, corrupted fixtures, skipped suites and unresolved discrepancies. Each must close it. Keep the report and checklist in version control.

**When coverage is incomplete, continue Java work.** Report the highest-risk missing evidence and the next bounded task. A finite suite cannot prove absence of defects.

## 6. Native architecture and API contract

**Plan now, implement only after the Java gate.** Create a Cargo workspace with logical modules for core graph and stereo, canonicalization, I/O, search, descriptors, reactions, conformers, force fields, docking, PheSA, depiction, extensions, Python and CLI. Keep tightly coupled modules in one crate when needed to avoid cycles. Record decisions from the dependency graph. Keep Python packaging, MCP, fuzz targets and benchmarks outside the chemical kernels.

Use atom and bond tables, typed indices internally, explicit graph mutations, owned data and well-defined cache lifetimes. Use composition and traits to provide common behaviour without duplicating graph state. Preserve familiar public types `Molecule`, `ExtendedMolecule` and `StereoMolecule`. Test passing a stereo molecule everywhere a base molecule is accepted, including in Python. Preserve user-visible order, mutable object semantics, copy guarantees, cache effects and documented preconditions. Never assume index stability across a Java operation that renumbers atoms.

First reproduce integer widths, signed/unsigned shifts, wrapping overflow, bit packing, float precision, sort stability, iteration order, random streams, tie breaking, sentinels and error cases. Avoid unvalidated fast math. Optimize after measurement. Keep an explicit mapping between Java source methods and native modules even if the mapping is many-to-many.

### Two interfaces, one scientific implementation

| Java | Rust and direct Python method | Python convenience |
|---|---|---|
| `SmilesParser.parseMolecule(s)` | `parser.parse_molecule(s)` | `StereoMolecule.from_smiles(s)` |
| `StereoMolecule.getIDCode()` | `mol.get_idcode()` | `mol.idcode` |
| `getAtoms()`, `getAllAtoms()` | `get_atoms()`, `get_all_atoms()` | Clearly documented counts preserving the H distinction |
| `getAtomicNo(i)` | `get_atomic_no(i)` | Optional typed atom view with defined lifetime |
| `ensureHelperArrays(flags)` | `ensure_helper_arrays(flags)` | Automatic preparation where the convenience contract permits it |

Keep original class capitalization including `SSSearcher`. Establish an acronym dictionary and collision checks. Map overloads via typed arguments, explicit suffixes or keyword-only options and document every mapping. Preserve nullable results in direct bindings where appropriate. For example, a convenience constructor may raise a typed parse exception while the direct interface retains the Java null equivalent. Test both. Document changes to exception handling and silent side effects. Generate signatures, type stubs, examples and searchable Java-to-Rust-to-Python migration tables.

Build wheels with [PyO3](https://github.com/PyO3/pyo3) and [maturin](https://github.com/PyO3/maturin). Test supported Linux, macOS and Windows wheels on clean systems without Java, JPype, a JDK or a Rust compiler. Test imports and real calculations. Declare supported platforms based on actual CI.

### Batch contracts from day one

Define `MoleculeBatch.from_smiles`, streaming SDF input/output, batched descriptors, fingerprints and aligned result arrays. Example target interface:

```python
from oclrs import MoleculeBatch

batch = MoleculeBatch.from_smiles(smiles, n_jobs=8, on_error="collect")
fingerprints = batch.fingerprints("FFP512")
properties = batch.calculate_properties(["molecular_weight", "tpsa"])
errors = batch.errors
```

- Require scalar equivalence, stable IDs and ordering, explicit per-row errors and validity masks. No silent dropping or zero-vector substitution. Offer fail-fast and collect modes. Define cancellation, progress, backpressure and partial output semantics.
- Use bounded streaming chunks and native loops. Release the GIL around owned Rust computation. Never access Python objects without the required interpreter protections. Prefer NumPy-compatible arrays with documented dtype, shape, bit order and ownership. Evaluate Arrow later.
- Respect explicit worker limits, CPU affinity, available quotas and SLURM allocation. Avoid nested oversubscription and process-global thread changes. Document precedence and test with one and many workers.
- Derive per-record seeds from a stable documented scheme and input ID where independent seeded jobs are intended. Preserve sequential Java RNG semantics for compatibility operations that specify them. Test chunk size, scheduling, retries and duplicate structures.

### Comparison and performance policy

Compare complete keyed outputs before comparing values. Require exact categorical values, integer descriptors, canonical IDCode bytes and fingerprint bits. Match atom and bond data using documented mappings. Normalize search matches only according to the selected count mode. Check ordering separately where observable. Avoid losing stereo, labels or query flags during normalization.

Define absolute and relative tolerances per field, units and scale before testing candidates. For finite values use `abs(a-b) <= atol + rtol * max(abs(a), abs(b))` where appropriate. Handle nonfinite results explicitly. Compare intermediate terms and gradients. For stochastic algorithms predefine seeds, sample sizes, equivalence margins, confidence intervals and multiple-comparison policy. A failure to detect a difference does not demonstrate equivalence.

Use JMH or comparable warmed-up Java measurements and optimized release Rust benchmarks. Separate kernels, I/O, startup, Python crossing and end-to-end batches. Include PyOCL when available. Measure wall time, throughput, latency percentiles, peak resident memory and scaling with matched hardware, threads, inputs, precision and output checks. Archive raw runs, environment, medians and uncertainty. Investigate noisy or slower cases on controlled hardware. Never claim parity from a single average or hide slower workloads behind faster ones.

## 7. Maintain the link to upstream

Maintain the read-only Git submodule plus a lock and a versioned mapping such as `inventory/components.yaml`. Assert that lock SHA, Git submodule entry, working checkout and reference build agree. A sample curated entry follows. Verify paths against the pin and resolve IDs against the generated inventory.

```yaml
id: canonicalization
java_sources:
  - src/main/java/com/actelion/research/chem/Canonizer.java
planned_native_module: ocl_canon
status: inventoried
reference_cases: []
independent_cases: []
reviewed_deviations: []
```

1. Schedule a daily read-only GitHub Actions comparison against the detected default branch. Record commits, tags, changed paths, symbols, resources and build metadata. Include renames, deletions and transitive dependents. Flag unmapped changes. Store a report, deduplicate repeated findings and avoid executing untrusted changes with secrets.
2. Polling detects changes between checks. If upstream maintainers later authorize an event webhook, add it for lower latency. Review release-sized batches while surfacing important fixes promptly.
3. In isolated builds compare previous Java with candidate Java on identical inputs. Once native code exists, check current Rust against the old reference and candidate Rust against the new one. Include independent tests so shared errors remain visible. Preserve raw before/after evidence.
4. Classify changes as equivalent, new API, changed upstream behaviour, resource change, defect fix, regression or intentional divergence. Run affected and broad regression suites. Prepare separate changes for evidence and implementation. Update lock, mapping, provenance and documentation only after review. Keep rollback possible.
5. Never merge Java patches mechanically into Rust. Never promote a new pin, replace accepted fixtures, open public issues or merge a generated synchronization PR automatically. Provide a local dry run. Remote automation that writes externally requires authorization.

## 8. Extensions, scientific improvements and PheSA

| Change | Treatment |
|---|---|
| Equivalent optimization | Replace internals after compatibility and performance evidence. |
| New convenience or batching | Add directly over the same kernels. |
| Upstream fix | Validate both versions and retain a regression. |
| Locally discovered upstream defect | Document original and correct behaviour, prepare an upstream report, review the deviation and version the change. |
| New scientific method | New descriptive algorithm identity, version, tests and explicit selection. Keep the original default. |

For every scientific result make provenance retrievable without imposing a heavyweight object per scalar. Include native version and revision, upstream version and SHA, algorithm ID and version, parameter/resource hashes, seed and settings, units, applicable deviations and relevant execution environment. Version native releases independently. Preserve historical reproducibility through pinned releases and resources. Add a legacy execution option only for demonstrated needs.

### Worked boundary for PheSA

First characterize official [DescriptorHandlerShape](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/DescriptorHandlerShape.java), [ShapeVolume](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/ShapeVolume.java) and [NegativeReceptorImage](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/receptorpharmacophore/NegativeReceptorImage.java). The last class already accepts ligand and receptor inputs and returns a `ShapeVolume` from `calculate()`. Trace its callers and limitations. Determine which pocket-image capabilities actually need new work.

- Preserve official feature IDs, typing, Gaussian parameters, scoring, alignment conventions, descriptor encoding, defaults and reference outputs.
- Place experimental feature definitions, additional pharmacophore points or an alternative pocket-image method in an opt-in extension namespace with explicit configuration. Avoid shared mutable registries. Do not silently add points to an official calculation.
- Give extended descriptors a distinct schema and algorithm fingerprint. Reject incompatible comparisons unless a scientifically defined conversion is explicitly requested. Never serialize extended data as official PheSA without a proven lossless mapping.
- Run official regression cases before and after using extensions in the same process, across threads and after serialization. Validate input order, coordinate frames, transformations, typed point counts, directions, overlap, alignment and score distributions. Benchmark new science separately on held-out examples.

## 9. MCP and Open WebUI

Design the tool contracts in Bootstrap. Implement a thin optional Python package using the [official MCP SDK](https://github.com/modelcontextprotocol/python-sdk) as the first native operations become available. Target `pip install "oclrs[mcp]"` and `oclrs-mcp`. Support local stdio and authenticated Streamable HTTP at a documented endpoint such as `/mcp`. Keep protocol output separate from logs. Bind locally by default. Do not deploy a public service during setup.

Expose coherent tools for parsing, conversion, validation, stereochemistry, properties, descriptors, similarity, search, depiction, conformers, minimization and algorithm provenance. Advertise only implemented capabilities. Support bounded inline batches and asynchronous job IDs, status, cancellation and expiring artifacts for larger jobs. Reuse the native scientific API. Avoid arbitrary code, shell, path and URL access.

**Depiction contract.** Use a deterministic chemical renderer. Return a standard MCP image content block containing PNG bytes encoded as base64 with MIME type `image/png`. Include `structuredContent` with a machine-usable molecular representation, IDCode where supported, highlights with atom mappings, provenance and artifact handles. Include a compact serialized JSON text fallback. Prefer a lossless representation or retrievable MOL/SDF for features ordinary SMILES cannot represent. Keep base64 out of text. Offer SVG for publication, SDF for reuse and paginated grids for collections.

Use user-scoped opaque artifact IDs and authorized downloads accessible from the actual client. Do not give a remote browser a server-local path. Enforce authentication, isolation, expiration, size and compute limits, cleanup, safe rendering and log redaction. Test invalid and cross-user IDs. Keep proprietary input local unless explicitly authorized.

**Integration matrix.** Test a direct SDK client over both transports, a text-only path and a pinned [Open WebUI](https://docs.openwebui.com/features/tools/mcp/) deployment using Streamable HTTP. Record client, server, provider and model versions. Verify independently that the human sees the inline PNG, the intended vision model receives actual image data where supported, a text-only agent receives usable structures, downloads work and follow-up tools can reuse handles. Inspect a controlled test backend's request using public fixtures. A screenshot proves display only. Report unsupported paths and working fallbacks. Check the negotiated [MCP tool specification](https://modelcontextprotocol.io/specification/2025-11-25/server/tools) against the installed SDK.

## 10. Component workflow and parallel agents

Use the inventory to generate a dependency-aware queue. Suggested order after the global gate opens is graph and helpers, identity and formats, descriptors and search, reactions and depiction, conformers and force fields, shape and docking, then remaining computational coverage. Let actual cycles determine boundaries. Deliver Python, batch and applicable MCP support alongside each usable slice.

1. **Select** a component with verified prerequisites. Record source SHA, operation IDs, owner, read/write paths and tests.
2. **Characterize** the Java implementation, edge cases, numeric decisions, default options, mutations and dependencies. Close any reference gaps first.
3. **Implement** one bounded change. Keep scientific modifications out of compatibility ports.
4. **Compare** all mapped cases, minimize failures, add regressions and benchmark. Provide native tests, Python types, batch tests, MCP checks where relevant and documentation.
5. **Review** independently against the original source, reference evidence and scientific assumptions. Update component status only when evidence is linked. Recheck after integration.

When parallel work is authorized and available, give each independent task a separate branch and Git worktree from the same base commit. Initialize and verify the submodule in each. Isolate generated outputs, ports and caches as needed. Allocate one writer per shared file. The coordinator owns schemas, lockfiles, common API changes and merge order. Implementation agents must not approve their own reference or tolerance changes. Review agents should first reproduce results from a clean base. Run the combined suite after every integration. Never delete worktrees containing unsaved work. If agents are unavailable, run the same bounded tasks serially and disclose any missing independent review.

## 11. Handoff and next prompt

Write `docs/handoff.md` with the current milestone, tested environment, reproducible commands, evidence locations, actual counts, discrepancies, decisions, risks and next three eligible tasks. Keep an append-only decision history for changes to the scientific contract. Finish with this short report:

```text
Bootstrap result — READY FOR JAVA VALIDATION or INCOMPLETE
Rust implementation gate — CLOSED, with reasons
Repository and upstream — local path, pinned version and verified SHA
Working today — runnable features and exact commands
Evidence — test counts, independent checks, negative controls and repeat runs
Coverage — inventoried, covered, excluded and unresolved counts
Verification limits — local vs hosted CI, clean checkout status, unrun checks
Next work — three ordered Java validation tasks and any real blocker
```

Say “Ready for Java validation” only when the Bootstrap checklist in sections 2–4 passes locally. Distinguish pending external CI from a local failure. If resuming a later milestone, report the actual gate evidence instead of copying this initial status.

**Suggested second prompt**

> Continue with Java Reference Validation 1.0. Read the handoff, current inventory and validation policy. Work through the highest-risk uncovered domains, starting with molecular state, hydrogen handling, stereo and IDCode identity. Run the checks and update coverage and evidence after each bounded task. Keep the Rust gate closed until every criterion is satisfied. Report the exact remaining gaps and stop before implementing Rust.

