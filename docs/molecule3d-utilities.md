# Isolated atoms and Molecule3D serialization

[Molecule3dUtilityTest](../validation/java/src/test/java/Molecule3dUtilityTest.java)
uses HF, H₂O, NH₃ and CH₄, each with a separate argon atom. The
central atom has degree one through four when all hydrogens are
explicit. The only isolated vertex in each graph is argon. After
removal the original connected component must retain each label,
coordinate and partial charge and a second call should be idempotent.

For a center with n hydrogens, vary all n+2 starting positions,
both directions and four helper preparations (none, neighbors, rings
and CIP). All 144 ordinary cases lose the central atom and keep only
disconnected H on the first call. None remain after the second call.
Substituting D or T in 288 controls avoids the failure. The pin,
2026.12.2, parent 4a80692d and prior combined build agree.

The heavy neighbor count omits ordinary H at the center but sees
the center from H. The proposed molecule3d-007 counts all explicit
edges, including zero-order metal bonds. This retains a Na–O
coordination pair that the old method removes. The policy for those
edges is undocumented and no production caller was found, hence S2-B.
The standalone water example went from 2 atoms and 0 bonds followed
by 0 and 0 to 3 and 2 on both calls. The isolated and combined patches
passed the affected regression and isotope controls. A pin overlay
also passed all 18 selected tests.

A separate control serializes a local HDO fixture, checks that the
deserialized instance is distinct, changes its name and checks the
original. Invalid Base64 and a truncated stream are rejected. These
tests cover trusted local round trips only.
