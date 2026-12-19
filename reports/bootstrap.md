# Bootstrap evidence

See [handoff](../docs/handoff.md) for counts and limitations. Local evidence
is regenerated under ignored reports/local. Build provenance includes toolchain,
source lock, recipe, dependency and compiled resource SHA-256 digests. Each
candidate contains the observations and a provenance sidecar. JUnit summaries live in reports/local/junit.json. Details
live in validation/java/target/surefire-reports. Use upstream-check to refresh
the read-only change report. It lists changed paths, diff hunks, affected pinned
symbols and conservative transitive dependents. Review new symbols separately
in an isolated candidate build. Identical reports reuse the same local file.
