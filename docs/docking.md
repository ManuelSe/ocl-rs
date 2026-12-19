# Fixed-pose docking checks

[DockingTest](../validation/java/src/test/java/DockingTest.java) exercises three
deterministic protocols on the project pin via `python3 scripts/project.py test-java`.
All inputs are synthetic. Distances and RMSD are in Å. Energies are native
score units. The points are specified in one Cartesian frame, with implicit
hydrogens, no alignment or minimization, and zero-based indices.

- `fixedPosePairSumAndReferenceFrame` uses methane interaction sites typed by
  InteractionAtomTypeCalculator. The 2 Å clash must score worse than the
  4 Å contact. The 10 Å point lies beyond the 6 Å grid cutoff. A single-site
  probe must agree with the ligand score at 4 Å. Rotate the separation from
  x to y and translate both partners. Sum two disconnected sites at 4 and
  2 Å, then exchange receptor and ligand. Exact equality is expected because
  these distances are exactly representable and only two terms are added.
- `piecewiseScoreAndLigandGradient` checks the four M3 parameter sets in
  [PLPTerm](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/scoring/plp/PLPTerm.java).
  The parameter values are compatibility inputs. Linear interpolation gives
  half the repulsive height at half A, half the well depth on both ramp
  midpoints, constant depth across the plateau and zero beyond D. For each
  profile check nine energies and five smooth gradients. The z derivative
  of the translated ligand is independently estimated by central differences
  at 0.001 and 0.00001 Å. The initial gradient is nonzero to detect overwrites.
  Energy tolerance 1e-13 allows a few dozen floating-point roundoff units
  at scale 20. Derivative tolerance 1e-8 covers that scale of subtraction
  error divided by the smaller step. Corners have no unique derivative.
- `assignmentCorrectsPermutationButPreservesPoseAndType` uses the two possible
  assignments of ethane heavy atoms. Exchanging endpoints gives zero RMSD,
  a common offset of (0, 3, 4) on one pose gives 5, and moving just one site
  by 1 gives √(1/2). Swapping unlike methanol atom positions cannot be repaired
  by a type-preserving permutation. This checks assignment by interaction
  type on two-site graphs. Larger graphs require checking bond preservation.

These model checks do not validate experimental affinities, receptor
preparation, multi-site hydrogen bond directionality, stochastic pose
recovery, ranking or enrichment on leak-controlled held-out compounds.
