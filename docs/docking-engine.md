# Docking search and replay

[DockingEngineTest](../validation/java/src/test/java/DockingEngineTest.java)
uses the [pinned DockingEngine](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/DockingEngine.java)
with ChemPLP and maximum common substructure (MCS) alignment.
A synthetic shell has methane centers at the 26 nonzero triples from
{−5, 0, 5}³ Å. A hand-positioned butane reference and the shell are shifted
by (11, −8, 3) Å. The nonzero offset makes returning coordinates in the
internal frame detectable. The candidate is a separate butane graph.
The receptor requires explicit hydrogens.

## Independent checks and replay

- Three starts are available from one requested MCS start with the factor
  of three. Three requested Monte Carlo steps give one step per start.
  Both inputs cover the whole chain, locking the only rotatable bond.
  The [pair formula](dock-ranking.md) is summed in the external frame over
  all 104 carbon pairs for each returned structure. No metal or hydrogen
  bonding term is possible. The grid padding is 12 Å.
- For the score consistency check, a separate MMFF94S+ evaluation at the
  returned coordinates uses dielectric constant 80. With δ equal to internal
  energy minus the conformer minimum, reported strain is max(δ − 10, 0)
  and the score is the pair sum minus min(δ, 10). The force field and the
  minimum calculation reuse OCL. Only the pair calculation is independent.
  Absolute tolerances of 1e−9 in energy or coordinate units accommodate
  floating-point summation and rotations.
- Fresh engines must agree on the two best poses under a cap of two and
  the single best pose through the single-result overload. Inputs retain
  their coordinates. Editing the first result leaves its neighbor and
  the query unchanged. A stop request at the first poll retains one
  completed pose.
- To exercise the random stream directly, a LigandPose built from a
  returned structure first locks the central bond identified by heavy
  neighbor counts. A locked proposal leaves the state unchanged and
  consumes no draws. After release, six signed torsion increments must
  follow Java Random seeded with 12345, modulo 2π to 1e−12 radians.
  Translation and rotation stay fixed.

## Limits and controls

Replay applies only to this fixed geometry and seed. Regenerating a new
reference for each search changes the input. In exploratory runs using a
propane reference and pentane candidate, the same seed also allowed
different returned sets. MCS ranking selects a limited subset of conformers
and does not specify a tie breaker. The [follow-up](dock-ties.md) traced this variation to ties at
the selection cutoff. Shape search, statistical convergence,
binding affinity and biological performance are outside this check.

Four tests passed in five isolated JVM runs with assertions enabled.
Reversing the result insertion comparison failed rankedSearchAndReplay.
Advancing the LigandPose constructor seed by one failed freeAndLockedTorsion.
Each isolated change left the other three checks passing.

## Repeated process checks

On OpenJDK 21.0.10, 15 separate JVMs each used one, two, four or sixteen
active processors, with assertions enabled and a 768 MB heap. Twelve runs
used this panel alone. Thirty-six placed it before, among or after
DockingTest, DockRankingAuditTest and InteractionAuditTest. Twelve used
randomized class and method orders. All 1,152 test executions passed,
including 240 runs of the new checks across ten method orders. These
checks cover ordering and CPU sensitivity for the fixed fixture only.

## Constructor controls

Run the same MCS search with the two-argument and grid-size constructors,
and explicitly with 50 steps, 10 starts, 6 Å padding and ChemPLP. The
callback cancels after the first completed pose. Check the initial result,
score contributions, input identity and original coordinates across all
three overloads. This tests the first result only. It cannot establish
that the full search would consider the same number of candidates.
The original implicit hydrogen rejection case is retained.
