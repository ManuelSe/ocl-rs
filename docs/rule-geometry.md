# Geometry of local conformational rules

[RuleGeometryTest](../validation/java/src/test/java/RuleGeometryTest.java)
checks the local geometry and rule selection used by
[ConformationSelfOrganizer](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/so/ConformationSelfOrganizer.java).
The pin is 8b796f0e. The organizer prepares parity helpers after any
explicit hydrogen removal. The creation order is distance, plane,
straight line, tetrahedral stereo, axial stereo and torsion. In particular,
torsion selection depends on the previously constructed plane list.
The tests isolate the relevant rules and also exercise the organizer
constructor. No random conformer is needed for these checks.

## Independent controls and Java conventions

- Four vertices with entries ±1 and positive coordinate product form
  a regular tetrahedron. Center distances are √3, edge lengths are √8
  and the signed determinant for the first three vertices is +4.
  Cyclic axis permutations preserve sign and a reflection reverses it.
  For both SMILES configurations, with an implicit H or four heavy
  neighbors, the test checks generated and explicitly constructed rules.
  In 48 arrangements the corrected sign, distances, fixed center and
  second application are checked separately. The 0.68 penalty per atom
  per misplaced substituent is a Java convention. Unspecified stereo
  generates no tetrahedral rule.
- A nitrile and a diyne each give one continuous linear strand. An allene
  places its three carbons on a line. Specified axial stereo selects
  opposite torsion signs for the two configurations. No tetrahedral
  rule should be assigned to this axis. The atom lists and diagnostic
  spelling are recorded as Java observations. See the separate
  [handedness and line strain checks](self-organization.md).
- In ethylbenzene the six ring carbons and the benzylic carbon lie in
  the reference plane. The terminal methyl group begins outside it.
  Moving the benzylic carbon off the plane must introduce strain.
  A correction must reduce that strain and translate the pendant group
  with its attachment point, preserving the complete displacement vector.
- The synthetic butane rule has one target at 0° and a range of ±20°.
  This isolates periodicity from database preferences. At offsets of
  10°, 30°, 45° and 90° Java uses severities of 0, ¼, 1 and 1.
  The endpoint contribution is three times the severity times the
  squared fraction of 60°, capped at that angle. Both signs and both
  movable ends are checked. A half step is verified using the dot product
  and oriented area of unit projections onto the plane normal to the
  central bond. The opposite end and both outer bond lengths must stay fixed.
- A test rule deposits exactly 0.1 strain on one atom of butane.
  Only an outer atom at this threshold disables the torsion. The
  no-argument distance placeholder is explicitly disabled before scoring.
  The collision method prints a diagnostic line on the pin.
- The absolute tolerance of 10⁻¹⁰ in the relevant coordinate, angle
  projection or score units allows for roundoff in small synthetic
  geometries, rotations and plane fitting. Atom indices, flags and rule
  counts are exact. These checks do not estimate physical energy accuracy.

## selforganizer-007 · Plane order affects torsion selection

The two SMILES `C/C=C/CNC(C)=O` and `CC(=O)NC/C=C/C` describe
the same E amide. The two unconstrained linker bonds rotate outside
the planar groups. All atoms of the additional torsion 3,4,5,7 in the
first ordering belong to the amide plane. On the pin its extra penalty
is nine units in a synthetic planar 180° arrangement, measured for
that rule alone. This is an observed scoring difference, independent
of which amide conformation is energetically favored.

| Case | Pin with alkene first | Pin with carbonyl first | Proposed, either order |
| --- | ---: | ---: | ---: |
| E or Z amide | 3 | 2 | 2 |
| E or Z amide with explicit H | 5 | 4 | 4 |
| E or Z ester | 3 | 2 | 2 |

Changing only the order of the plane entries on the **same molecule**
also switches the result. With three planes, rotating the list gives
5, 4 and 5 torsions. The proposed result is four in every order.
An isolated amide, ester and internal alkene require no torsion.
The bond joining two alkene planes retains its single torsion, since
neither plane alone covers all four atoms.

In `TorsionRule.conflictWithPlaneRules` the first missing atom ends
the entire search. The proposal continues with the next plane and stops
when a single plane covers all four atoms. The virtual atom case is
unchanged. More planes may be visited and the resulting conformers
and rankings may change. This proposal is pending review. No change
to the upstream pin or accepted chemistry is made here.

## Focused verification

Compile the class with Java 21, JUnit Platform Console and the pinned
OpenChemLib library. Run the console with `-ea -Djava.awt.headless=true`
and `execute --select-class RuleGeometryTest` with the test directory
and each library on the console classpath.

All seven pin characterizations passed on 8b796f0e, 2026.12.2, parent
4a80692d and the previous combined build d5e7f2ef. Only `planeOrder`
failed the corrected expectations on the pin, parent and prior combined
build. Both the isolated and combined patched classes passed all seven
corrected checks. The Java 8 example printed 3 and 2 before the change
and 2 and 2 afterward. A separate paired check covered E and Z amides,
a pyridyl amide and a butyl amide with implicit, retained and removed
hydrogens. All 12 pairs matched after the change. The butyl control
retained its original counts throughout.
The 15 existing SelfOrganizationTest and DistanceRulesTest cases also
passed on the pin and against the isolated patch on the parent.

Temporary mutations to the linker count, plane order, pendant displacement,
axial sign, tetrahedral determinant, torsion cap and collision endpoint
caused all seven tests to fail. The focused Evidence scan found 50
public call targets, including 27 previously unreferenced coordinate
methods and constructors. The diagnostic `StraightLineRule.main` was
left out. Full-suite verification and independent sign-off are separate.
