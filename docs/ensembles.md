# Seeded conformer validation

Run `python3 scripts/project.py ensemble-java` after setup. The
[protocol](../validation/ensembles/protocol.json) fixes inputs, seed order,
budgets and the statistical decision. [EnsembleTest](../validation/java/src/test/java/EnsembleTest.java)
checks the first seed twice under JUnit. The full command runs two separate
JVMs, requires identical bytes locally and checks the structure of the
streams again in Python. Local ensemble-1.jsonl and ensemble-2.jsonl contain
a histogram followed by ordered arrays of case ID, strategy, seed and frames.
The [summary](../reports/ensembles.json) binds the raw capture, protocol,
JAR and pin. It is a provisional observation. Reproducibility across
different CPUs, Java versions or library revisions remains untested.

## Raw proposal test

Butane has one rotatable heavy-atom bond. The pure random sampler has
three discrete choices, with expected mass 1/3 each. A fixed SplittableRandom
stream supplies 4,096 nonzero seeds for fresh samplers on one initialized
generator. Use only the first proposal of each sampler, before rejection,
deduplication and collision filtering.

For each bin take the empirical proportion ± √(log(6/0.001)/(2 × 4096)).
Hoeffding's two-sided bound and a union bound over three bins give a
simultaneous radius of 0.0326 under independent draws. This models
pseudorandom sampling. The entire interval must lie within 0.075 of 1/3.
This coarse screen targets large bias, including loss of a state. The
sample size leaves more than four percentage points for sampling drift.
It does not establish small-bias equivalence or physical populations.
The observed counts were 1,379, 1,386 and 1,331. A one-bin control failed.

## Returned geometries

Eight seeds exercise likely systematic, pure random, likely random and
adaptive random generation for butane and hexane. Five rigid cases use
only likely random because they have no torsion choices. The generator
uses no fragment cache or fragment optimization. Each stream allows
400 torsion sets and at most eight returned geometries. Check unique
torsion indices per flexible stream, three staggered butane states and
multiple hexane states. A negative cosine of three times the dihedral
allows 30 degrees around each ideal staggered position.

Compare torsion sine and cosine to projected vectors within 1e-10 for
double precision roundoff. A projected cosine magnitude above 0.9
distinguishes the same and opposite sides of the two butenes. A sine
magnitude above 0.25 screens out a nearly planar cyclohexane segment.
It cannot identify a chair by itself. The two tetrahedral configurations
have opposite signed volumes in fixed ligand order. A 0.1 cubic angstrom
guard excludes near-coplanarity. Translation preserves volume and reflection
negates it. The all-pair 0.7 angstrom floor screens for collapsed coordinates
in these molecules only.

On the two acyclic alkanes, minimize a separate molecule with MMFF94 for
up to 1,000 steps. Require convergence and energy increase at most the
requested energy tolerance of 1e-8 kcal/mol. Check the original coordinates
remain unchanged. The two full runs each yielded 400 frames in 104 streams.
The reader rejects a missing stream, an empty stream, a nonfinite coordinate,
an uphill relaxation and an inverted signed volume. Final shape frequencies,
energy ranking, macrocycles and stochastic docking need additional protocols.
