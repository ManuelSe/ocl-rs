# Decision history (append only)

## 2026-12-19 · Bootstrap
Adopt brief revision 1 without changing scientific defaults. Preserve the supplied
original. Use Linux, Python 3.12, JDK 21, gitlink and exact upstream lock. Use
isolated git archive and a reduced build POM to avoid loading upstream publishing
extensions. Match Java 8 source/target, JavaFX 11.0.2 and unfiltered resources.
Fix the archiver timestamp. Use a SHA-512 checked Maven 3.9.9 distribution and
project-local repository. Resolve OCL only through an absolute system dependency
to that archive build, check its code source and resource bytes. The bootstrap
artifact is a local validation build with its own metadata. Do not redistribute.

Use javac Trees and language model for attribution, ASM for erased public JVM
signatures and file-level SCCs for scheduling. Keep nested types in their source
unit. Hash home-directory constants, retain classpath resource names. Use JSON
for contracts and mappings. Use exact comparison v1 and a provisional baseline
with no automatic promotion. Count distinct successful Java IDCodes as a
reproducible identity measure, with traversal and H normalization caveats.
Gate implementation deliberately has no success path during Bootstrap.

Original contribution license, name clearance, scientific exception approval and
future gate certification remain with the owner and independent reviewers.
