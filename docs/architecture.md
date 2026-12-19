# Architecture after Java validation

Keep the reference process development-only. Reserve a Cargo workspace with
graph, stereo, canonicalization and I/O modules co-located where the SCCs
demand it. Partition search, descriptors, reactions, depiction, conformers,
force fields, docking, PheSA and extensions by verified dependencies. Separate
CLI, fuzzing, benchmarks, Python packaging and MCP from kernels. Swing, JavaFX
and editor parity have a deferred desktop track. Keep computational depiction
in scope. Use owned atom and bond tables, typed internal indices, explicit
cache invalidation and composition with traits to preserve subtype usability.
Test order, copies, wrapping arithmetic, shifts, floating precision, tie breaks,
bit layout and sequential RNG before optimizing.

PyO3 and maturin will build oclrs wheels tested with real calculations on clean
Linux, macOS and Windows without Java or build tools. Support
MoleculeBatch.from_smiles, bounded streaming SDF read/write, fingerprints and
calculate_properties. Preserve scalar results, IDs, input order, masks and
per-row errors. Collect all or stop at first input-order error, yielding only
completed ordered prefixes. Cancel pending work on cancellation and report
completed counts. Backpressure blocks producers at the bounded queue. Return
owned contiguous arrays, e.g. float64 [row,property] with units and uint32
fingerprint words [row,word] preserving Java bit positions. Cap requested
workers by affinity, CPU quotas and SLURM allocation. Avoid nested pools and
global changes. Release GIL only on owned work. For independently seeded jobs
take the first eight SHA-256 bytes big endian over fixed-width master seed and
UTF-8 ID. Preserve specified sequential RNG streams. Test chunking and retries.

Ship optional oclrs[mcp] with the first verified native capabilities using the
official Python SDK, local stdio and authenticated loopback Streamable HTTP
/mcp. Advertise only implemented operations. Reuse scalar and bounded batch
kernels. Larger jobs use status, cancellation and expiring user-scoped artifact
IDs. Enforce authorization on every lookup, cleanup, size and compute budgets,
no arbitrary paths, URLs or shell. Redact logs. Return PNG plus machine data,
lossless SDF when needed, SVG and paginated grids. Follow the full integration
matrix in brief §9 including negotiated SDK, pinned WebUI, model receipt versus
display, text-only reuse and cross-user denial.
