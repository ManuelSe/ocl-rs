# Terminal acceptor direction derivatives

## phesamath-005

[TerminalAcceptorGradientTest](../validation/java/src/test/java/TerminalAcceptorGradientTest.java)
selects acceptors through [PharmacophoreCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/PharmacophoreCalculator.java).
In acetonitrile (`CC#N`) the nitrogen has one neighbor. The
[AcceptorPoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/AcceptorPoint.java)
direction points from the nitrile carbon to that nitrogen.
The atom's coordination alone does not select the derivative branch.
For acetone, the calculator supplies an extra reference atom and two
IDs for the [carbonyl lone pairs](acceptor-gradient.md). That calculation
is unaffected here.

### Absolute check

Place the nitrile carbon at the origin and the nitrogen 1.2 Å along
x. With a fixed reference d = (0.8,0.6,0) and scale s = 0.75, the
weighted `PPGaussian.getSimilarity` is s(2 + 0.8)/3 = 0.7. Moving
the nitrogen along x leaves this value fixed. Moving it a distance h
along y turns the bond by atan(h/1.2). The y derivative at zero is
s × 0.6/(3 × 1.2) = 0.125 per Å. The carbon gets the opposite sign.

The pin gives nitrogen derivatives of 0.200 and 0.150. Its one-neighbor
branch differentiates the displacement, while `updateCoordinates`
normalizes it. The proposed gradient at the acceptor is
s[d − (d·u)u]/(3L), with unit direction u and bond length L. It has
the same geometry as [donor and exit derivatives](bond-direction-gradients.md)
and is implemented independently for isolated review.

### Controls

- Eight SMILES encodings cover four nitriles including reversed
  acetonitrile order, a sulfoxide, a sulfone, a sulfonate and a
  phosphate. Twelve site selections with implicit and expanded H at
  four lengths give 96 geometries. For u = (2,−3,6)/7 and perpendicular
  t = (3,2,0)/√13 choose d = 0.8u + 0.6t. The expected endpoint derivative
  is 0.15t/L. The score stays on the positive branch and no clipping
  convention is inferred at negative or zero dot products.
- All 3,672 centered differences at steps 1e−5 and 5e−6 Å use the
  weighted score after refreshing each point's coordinates. The linear
  example adds 18 comparisons. Absolute tolerances are 1e−14 for
  analytic components and 3e−10 per Å for the displacement checks to
  allow rounding and truncation. The poses are local geometry probes.
- A nonidentity atom map changes the acceptor index from 2 to 0.
  The Cartesian argument gives a y axis while the cached vector points
  along x. The proposal reads the supplied coordinates, assigns both
  endpoint contributions and preserves unrelated entries. A length
  computed as zero leaves the destination unchanged because no direction
  derivative is defined. This does not endorse the arbitrary unit
  direction returned by the forward normalization at zero.
- Methanol with expanded H and trimethylamine exercise the ordinary
  two- and three-neighbor branches. Their endpoint gradients must sum
  to zero under translation. This condition alone cannot establish
  their individual derivatives.

### Compatibility and verification

The Cartesian array must now contain both atom positions. That argument
was previously ignored by this branch. The forward score is unchanged.
The former calls from `EvaluableFlexibleOverlap` were removed by
148e9614. No active caller of this derivative was found on the pin
or comparison snapshot.

The proposed change applies in either order with phesamath-003 and
gives identical source. One earlier assertion in
`AcceptorGradientTest.otherBranches` records the old one-neighbor
convention. For its 1.25 Å x axis, d = (1,2,−3) and s = 3, the
corrected acceptor vector is (0,1.6,−2.4). A separate one-line candidate
expectation preserves the other observations and source line numbers.

Offline Maven with `-Dtest=TerminalAcceptorGradientTest,AcceptorGradientTest`
passed all eight tests. JUnit Console with assertions enabled passed
8/8 before and after with corresponding expectations on 8b796f0e,
2026.12.2, 4a80692d and cumulative 3eb442f4. On every unchanged build
the corrected expectations failed `nitrile`, `terminalGroups`,
`coordinateOrder` and `AcceptorGradientTest.otherBranches`. The Java 8
example printed the two nitrile derivatives above on all four builds.
The pin replay passed 128 tests before and after the isolated change.
The proposal awaits review.
