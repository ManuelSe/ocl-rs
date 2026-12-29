# Rigid fragment likelihoods and cache state

`RigidFragmentStateTest` targets the generator classes in
`org.openmolecules.chem.conf.gen`. All three findings reproduce on
`8b796f0e`, 2026.12.2 and `4a80692d`. Each proposal is local and awaits
review. The suite records parent behavior with `PIN=true`. A separate
challenge uses corrected expectations.

## rigidfragment-001 · Weights and retained coordinates

`RigidFragmentProvider.createFragment` can use a custom force field or
MMFF94s+. It uses a tenfold factor per 1.36 kcal/mol and rejects energies
more than 2.72 kcal/mol above the minimum. With custom energies 0 and 1.36
for two cyclohexane conformers, the corresponding fractions are 10/11 and
1/11. The observed order is 1/11 and 10/11. A constant shift of 16 leaves
the result unchanged. The cause is a reverse walk through the list to
remove rejected conformers, while the weights are filled from the front.

The proposal fills the population array from the end, preserving the order
of retained conformers and all floating-point operations on the sum. The
test interleaves failures and high energies among eight cyclooctane
conformers. The three surviving energies 1.36, 0 and 2.72 should have
relative weights 10, 100 and 1. Both the coordinate correspondence and
weights are checked on a cache hit. Ties, a single survivor and fallback to
self-organization when all energies are unavailable are separate controls.

An independent ratio check on actual MMFF94s+ cyclooctane compares each
weight to the first using its energy difference. On the pin, one low-energy
state near 12.1397 kcal/mol received 3.61%, while a higher-energy state near
13.5802 received 41.36%. The model and cutoff are taken as given. This
checks energy association and does not establish physical population accuracy.
The corrected weights can affect sampling. Existing cache files contain no
energy data from which to diagnose the original ordering, so affected
entries must be regenerated to benefit from the correction.

## rigidfragment-002 · Parallel cache completion

A four-record butane SD file fits entirely in the two-worker input queue.
A controlled provider counts the first fragment of each record and delays
work until the producer joins or interrupts its workers. A five-second
guard bounds the wait. The unmodified producer interrupts immediately
after the last enqueue, which lets workers exit with molecules pending.
The test checks the shortfall, since the exact number can vary by schedule.
The standalone delayed-provider example counted zero of four on all three
parent builds despite a reported successful export.

The candidate flags completion after the last enqueue. A worker checks the
flag before queue emptiness, so work put before completion remains visible.
Timed 50 ms offers and polls allow progress when a worker fails or the last
record has already been taken. The producer joins all workers before export.
The example then counts four. The test covers 0, 1, 3, 4, 5 and 13 allowed
records with two workers, plus a three-record single-worker limit, output
files at all five hit thresholds and reloading the first file. Concurrent
cache hit counter accuracy is outside this test.

The candidate reports an `IllegalStateException` to the caller on a worker
failure or interrupted queue submission. This observable behavior prevents
an apparently successful partial export. Interruption during join is saved
and restored after completion. A bounded standalone check on the pin used
two workers and a provider that throws on the first fragment, interrupts
the producer during a full-queue offer, or interrupts the producer during
join. The first two cases supplied 24 records and required failure with
the original cause and no first cache file. Join interruption used four
records and required full completion. Interrupt status and worker termination
were checked in all cases. All three cases passed three repeats each on
the isolated and combined overlays, 18 checks total. The failing-worker
probe was restricted to the proposed code because the parent can block when
no consumers remain. A provider that itself never returns remains outside
the shutdown guarantee.

## rigidfragment-003 · Reload and retry

`RigidFragmentCache.loadCache` records a filename after a failed attempt
and keeps loaded names after `clear()`. Reusing the same path after either
event therefore leaves an empty cache. The proposal records a name after
a successful read and close, clears the name set with the cache and uses
the same lock for loading and clearing. It retains duplicate suppression
for resident files. Tests cover plain text and ZIP files, missing-then-
available input, load identity and clearing. This is not transactional
recovery of partially parsed malformed cache files.

A two-conformer NCO entry exercises serialization, table export and
independent coordinate checks after loading. Relative distances and signed
z coordinates use a 0.003 Å allowance for coordinate encoding. Likelihoods
1/4 and 3/4 and the canonical key stay paired with each row. Other controls
check admission capacity, hit thresholds, miss counts, hit ratio, ranking
and aggregate counter reset without resetting per-entry usage.

## Verification

Compiled the suite with `javac -proc:none` against the pin and JUnit and
the independent examples and overlays with `javac --release 8`. The two
affected Java sources are identical across the three parent builds.
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class RigidFragmentStateTest`
passed seven observations twice on the pin and once on each comparison
build, with zero skips. The corrected challenge failed in three methods
on each parent, two unrelated methods per isolated fix and zero on the
combined fixes. All three Java examples were run on each parent, the
corresponding isolated overlay and the combined overlay. All eight existing
`EnsembleTest` and `PopulationAuditTest` methods passed on every isolated
and combined overlay on the pin. Tests use local synthetic input and private
caches. The distributed fragment archive was left unchanged.

## Worker coverage on CI

The hosted c25d505 report and local report differed by one covered
line in the selected classes. In RigidFragmentCache the queue take
and initialization at line 412 were missed on CI and reached locally.
All public entry and domain mutation counts agreed. A separate
workerCompletion run on the unchanged pin missed the line four times,
twice with one CPU and twice with 16. In a scratch control with
13 records, two workers, four queue slots and no deliberate pause,
at least nine records must be consumed for the producer to finish.
Both CPU settings then covered all eight instructions on the line.
This is consistent with the already characterized interruption race.
It does not establish which workers ran on the hosted machine.
