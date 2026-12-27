# Return depth under two torsion samplers

## Development design fixed before sampling

Use [the two-rotor inputs and sector definitions](two-rotors.md).
For each seed initialize a fresh generator for each of the four mapped
SMILES traversals under each of two strategies. Use pure random sampling
and the likelihood-weighted random sampler with the same 400-set ceiling,
no cache and no fragment minimization. Record the first ten return slots
before any additional energy minimization. Require a first pose. After the first null pad the
rest of that traversal with exhausted markers. Count exhausted slots as
their own state. Report early exits, ties and within-block discordance.
Do not infer which rejection mechanism produced a null.

Schedule 12,288 ordered seed blocks. Use the first six bytes of SHA-256
of ASCII ocl-return-depth-v1/i for zero-based decimal i as a big-endian
unsigned integer. Require distinct, nonzero seeds and no overlap with
the three earlier paired schedules. Repeat the capture in independent
JVMs with a different number of workers. Require byte identity and count
only the first pass.

Within each strategy and compound compare the two traversals at every
slot on every state, including exhausted. There are 2 × 2 × 10 × 10 = 400
contrasts. The paired indicator difference is in [−1, 1]. With n blocks
and k contrasts, use simultaneous 99% Hoeffding radius
sqrt(2 log(2k / 0.01) / n). Require every absolute difference plus the
radius to be strictly below 0.10, the earlier coarse development margin.
The family failure bound at zero effects, 2k exp(−n (0.10 − radius)² / 2),
must be below 0.01 before capture. Treat blocks as independent draws for
this model. No independence within a block is assumed. The design tests
traversal sensitivity, including later returned poses. It does not
require uniform torsions, equality across strategies, coverage of every
possible state or a thermal distribution.

The likelihood-weighted sampler starts with a most probable proposal
and changes sampling on retries. The generator may repair collisions
and return second choices. The torsion-set limit is also bounded by
the available permutations. These are returned poses, not samples
from a specified equilibrium law.

## Reproduction

After build-java run `python3 scripts/return_depth.py`. The two sets of
48 JVMs each process the same ordered shards of 256 seeds, first with
eight workers and then with twelve. The replay checks changes in process
scheduling. It cannot test repartitioning or concurrent use of one JVM.
An initial three-worker attempt was stopped before its first shard was
recorded for throughput reasons. No seeds were changed.

`python3 scripts/test_return_depth.py` checks the prespecified power
bound and the two adjacent integer counts at the strict boundary. It
also challenges the parser with missing, invalid and post-exhaustion
records. A synthetic shift affects only the weighted chlorine case and
must be detected in both the pose and exhaustion categories.

## Independent recount

After both captures and the comparison, run
`python3 scripts/audit_return_depth.py`. The recount reconstructs the
path for each traversal, checks the element order and graph, then uses
the oriented angle between plane normals for each torsion. The open
interval from 0.5 to 2.5 Å is a corruption guard for the four bonds
in these two molecules. It is not a general chemistry criterion.
A pose within 1e-10 radians of a state boundary requires investigation.
The audit verifies the count and order of comparisons, discordances,
exhaustion, block counts, hashes and the decision for every contrast.
The ordinary verification command runs synthetic controls only.
