# Headless compound file selection and routing

[CompoundFilesTest](../validation/java/src/test/java/CompoundFilesTest.java)
checks [CompoundFileHelper](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/CompoundFileHelper.java)
and [CompoundFileFilter](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/CompoundFileFilter.java).
Run `python3 scripts/project.py test-java` after central registration.
The 23 cases retain the pinned observations. Alternative expectations are
kept separately. The nine proposed corrections await review.

## Inputs and controls

* A test subclass supplies selections, cancellations, identifier choices,
  output names and message capture. No dialogs or preferences are used.
  All I/O uses JUnit temporary directories. A resource lock protects the
  helper's static current directory, restored in a finally block.
* A hand-written carbon-13 carbonyl in MOL and SD checks both elements,
  mass and double bond. Compare the molecular graph with decoded IDCodes,
  request coordinates and keep a zero-padded identifier. Repeat with
  gzip and ZIP. Reuse the synthetic IDCode in legacy ODE and DWAR text to
  check row order, selected names and counters after missing structures.
  A subsequent SD read must reset the error count.
* Save a carbonyl reduction in RXN, parse it with the embedded reaction
  code ignored and check one reactant and product with bond orders 2
  and 1. Cover cancellation, automatic suffixes, an uppercase suffix,
  rejection of an incompatible name and a missing output directory.
* Exercise the published extension lists, legacy open-only suffixes, save
  filters, masks, unknown paths and description cache transitions. Text
  delimiters and SD/RD versions intentionally share extensions.
* Two tests launch bounded child JVMs with temporary working and home
  directories. The first keeps a decoy MOL2 file separate from the
  selected group. The second uses Turkish locale settings without
  changing the parent locale. Both include same-process parser controls.

## Findings

| ID | Test | Observation and proposed correction |
| --- | --- | --- |
| compoundfile-001 | `multipleDots` | Reader selection starts at the first period. A valid batch.1.sdf leaves the parser null. Use the existing suffix lookup including recognized compression. |
| compoundfile-002 | `selectedGroup` | A selected two-record MOL2 file yields nitrogen from a local namesake. Pass the selected path to loadGroup and project every nonempty compound in order. |
| compoundfile-003 | `jointRemoval` | Removing .sdf.gz leaves .sdf behind. Use the joint extension index already used for basename removal. |
| compoundfile-004 | `highBits` | The extension list scan excludes bits 24–26. Include zipped SD and gzipped PDB and mmCIF. Consumers that inline the public mask need recompilation. |
| compoundfile-005 | `compressedSubset` | Compressed protein suffixes disappear from partial selections. Register the requested compressed flags independently of the full group. |
| compoundfile-006 | `dottedFilter` | A documented optional leading dot becomes part of the key. Strip one period on registration. |
| compoundfile-007 | `emptyFilter` | A default filter rejects ordinary files. Its description and that of the directory-only filter throw. Handle empty maps explicitly and honor the documented exclusion of dot-prefixed files while keeping directories navigable. Type masks without registered suffixes stay restrictive. |
| compoundfile-008 | `cachedDescription` | Appending after display leaves the previous label cached. Use the existing setter to clear the cache. |
| compoundfile-009 | `localeCase` | Uppercase CIF, GIF and ZIP suffixes fail under Turkish case conversion. Use locale-independent keys for lookup, registration and both SD compression paths. |

The [MOL2 loader](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/AbstractParser.java#L40-L98)
already reads the group, then returns only its first member from
`load(String)`. The helper promises all compounds. A single group call
addresses both the path and cardinality problems. MOL and MOL2 bypass
the parser loop that counts records and errors. No counter contract was
found for this path, so this behavior remains unchanged. Unsupported
reader inputs are outside the documented set.

The private dispatch method has its own case conversion on the pin.
The first correction routes it through the public extension lookup.
The ninth corrects that lookup and SD detection. End-to-end uppercase
ZIP reading through the helper under Turkish settings needs both.
These cases are distinct from compressed parser factory selection in
sd-001. No platform file chooser behavior is inferred.

## Verification

The pinned build 8b796f0e, release 2026.12.2 (fca222ea) and snapshot
4a80692d were checked headlessly with assertions enabled. The original,
nine individual corrections and the combined changes each ran with
both expectation sets. The isolated changes moved only their named
tests. Forward and reverse patch order produced identical sources.
All nine Java 8 snippets were run before, individually corrected and
combined on each build.

A separate check on each combined build enumerated all 32 subsets of
the five protein flags in open and save modes. For seven suffixes in
two cases this gives 896 filter checks per locale. Both English and
Turkish runs also checked the extension sets, a rejected MOL input,
and plain, dotted uppercase and mixed-case ZIP filenames. Focused
JaCoCo 0.8.13 including both child JVMs reached 22/22 methods,
364/364 lines and 283/297 branches of CompoundFileHelper, and 13/13
methods, 56/57 lines and 28/30 branches of CompoundFileFilter.
The unvisited filter line recreates a private map if it is null.

The combined corrections also ran alongside the nine earlier MOL2 and
AbstractParser corrections. All 40 corrected cases from both suites
passed on each build. The first branch-local review rejected two
subprocess cases whose upstream calls were invisible to the method
index. Direct checks of the selected MOL2 group and a lower-case ZIP
fixture now run in the parent as well. Both expectation sets and the
three-build matrix were repeated.

`python3 scripts/project.py verify` passed after temporary local
registration and regeneration of inventory and review inputs. The
branch-local run covered 793 tests with 119 prior differences before
central registration. Rust remains blocked.
