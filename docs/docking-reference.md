# MCS docking references and constraints

[DockingReferenceTest](../validation/java/src/test/java/DockingReferenceTest.java)
exercises both public search overloads of
[DockingEngine](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/DockingEngine.java).
A methane receptor with explicit hydrogens and a butane binding site
are specified in Å. Keep one start, no Monte Carlo steps, 12 Å padding
and the first ChemPLP result. This isolates alignment and local refinement.

- **docking-009**. Setting a second butane pose 2 Å to the left
  previously had no effect. Only the null check used the supplied
  object. After copying the reference into the receptor frame and using
  that copy for both matching and alignment, the heavy atom centroid
  moves left by more than 0.5 Å. This directional check is specific
  to the fixture. Soft restraints allow subsequent relaxation. Caller
  coordinates and the result for the original reference are checked.
- **docking-010**. The generator canonicalizes the largest fragment.
  The position and bond lists must therefore use that fragment's
  numbering. Ethane has only bond 0, yet the pin selects bond 2 from
  the reference. For propan-1-ol the three matched carbons must exclude
  oxygen regardless of traversal. Matching the input alone left the
  wrong atom restrained in one ordering. Read the private lists by
  reflection to check them directly, independently of the final score.
  The candidate retains the upstream search argument order. Reversing
  it for 1,126 smaller candidates gained 20 larger matches but lost
  size in 38 cases on the unmodified search implementation.
- **docking-011**. A C–O–C–O path shares no bond with C–C–C–C.
  The pin indexes an empty match list. A checked docking failure is
  expected from both overloads. Retry a valid query on the same engine.

Run `python3 scripts/project.py test-java` for the observations. The
five methods and the [existing five search tests](docking-engine.md)
were also run in both expectation modes against three unchanged
builds, three isolated fixes and the combined candidate. All 14 runs
had the expected outcomes. The three patches overlap. In the combined
candidate the generated molecule is matched to the copied reference,
both matches are checked and both restraint lists use one embedding.

A separate check using the translated methane shell and shifts of 0
and ±2 Å along each axis confirmed that inverse transformation restored
the supplied reference within 10⁻⁹ Å even after the caller moved its
own copy. For all nine inputs the single and capped-one poses agreed
exactly. These checks cover one scoring function and synthetic geometry.
They do not establish a physical binding affinity, stochastic ranking,
or optimal assignment of symmetric matches.
