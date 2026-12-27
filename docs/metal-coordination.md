# ChemPLP metal coordination

[MetalCoordinationTest](../validation/java/src/test/java/MetalCoordinationTest.java) checks the placement of vacant coordination sites through the public `LigandPose` and `ChemPLP` scores. The synthetic inputs represent a metal and oxygen acceptors in Å. These are local score tests. They do not establish a preferred coordination number for experimental zinc complexes or validate binding affinities.

## docking-012 · The better five-coordinate fit can be lost

[ChemPLP on the pin](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/scoring/ChemPLP.java) collects receptor acceptors within 2.6 Å of a metal at construction. The available sites from the selected template are placed 2.2 Å from the metal. During pose setup, a metal term is created for each ligand acceptor and site. The strongest term at each site enters the energy and `METAL` contribution. Magnesium and calcium use a separate radial term.

Two decisions in the same fit cause the discrepancy.

- A trigonal bipyramid can win the RMSD comparison without updating the stored minimum. With four occupied oxygens the tetrahedron is ineligible. Any finite octahedral fit can then displace the winning trigonal fit.
- The assignment search puts the first acceptor at vertex zero. In a trigonal bipyramid the first acceptor may be equatorial. Of the five stored vertices, 0 and 1 are axial. Vertices 2 and 3 have radius √(1.1² + 1.905²), slightly below the radius of vertex 4 at 2.2. Trying only vertex 2 for an equatorial start left a score of −5.093082 in place of −5.093102 on one ordering of the elongated fixture below.

The proposed patch saves the lower RMSD and tries initial vertices 0, 2 and 4 for two to four occupied acceptors. Rotation by 180° around x exchanges vertices 0 and 1, and 2 and 3, leaving 4 fixed. Cyclic shifts of each assignment preserve distinct indices and cover all remaining permutations for each first vertex. Four occupied acceptors require 72 trigonal fits instead of 24 alongside 60 octahedral fits. Setup time can increase. Changed vacancies can affect docking scores and optimized poses. No new parameter, gradient rule or tie policy is proposed.

## Independent expectations

`axialFirst` and `equatorialFirst` put Zn²⁺ at the origin and oxygen atoms at (0,0,2.2), (2.1,0,0), and (−1.1,±1.905,0). The oxygen atoms are separate implicit waters. A trigonal bipyramid in the input orientation fits the metal and four neighbours with RMSD at most 0.1/√5 Å. The pair separated by 3.81 Å must be placed about 3.11 or 4.4 Å apart by an octahedron. Even sharing that error equally between the pair gives an RMSD of greater than 0.58/√10 Å. The bound includes rounding of the stored octahedron. No optimization implementation is needed for this comparison.

A neutral water probe has two explicit hydrogens and no heavy neighbours on its oxygen. Its site term is −6 within 0.6 Å of a vacancy, 30(d − 0.8) in the next 0.2 Å and zero beyond. The probe at (0.52,0,−2.2) should be rewarded. At (−2.2,0,0.4) the additional octahedral site should be absent.

| Probe | Unmodified | Proposal with mapped centroids |
| --- | ---: | ---: |
| Near the axial vacancy | 0 | −6 |
| Near the additional octahedral site | −6 | 0 |
| Occupied oxygen positions | 0 | 0 |
| Both axial probes summed for three equatorial neighbours only | −6 | −12 |

All 24 receptor oxygen insertion orders are tested both directly and under (x,y,z) → (z+4,x−2,y+3). For a metal-only binding set the objective includes the separate oxygen donor repulsion 20 − 19.95 r/3.2 at the first probe's metal distance r. The strain reference is 1000 to keep the internal penalty inactive. Adding all receptor oxygens to the binding set retains the metal score. `equatorialPlane` independently checks the two vacancies above and below three equatorial oxygens at 120°. Their sum removes the arbitrary sign of the plane normal.

### Tilted ramp and controls

For `tiltedRamp` the positive x oxygen is moved to 2.3 Å. The slightly longer of the rounded equatorial vectors now points along +x. This lets the fit be solved by reflection symmetry about the xz plane. The two mapped centroids have x coordinates 0 and 0.02, both at z = 0.44. For rotation about y, the angle-dependent inner product is

```text
(2.2 × 2.3 + 2 × 1.1² + 0.8 × 2.2²) cos θ − 0.1 × 0.44 sin θ
= 11.352 cos θ − 0.044 sin θ.
```

The maximum occurs at θ = atan2(−0.044, 11.352). The negative axial vertex transforms to (0.02 − 2.64 sin θ, 0, 0.44 − 2.64 cos θ) before rescaling to radius 2.2. Four lateral probe positions exercise the smooth ramp in two frames with all four first neighbours. For x = −0.6 and z = −2.2 the predicted score is −5.093101987887081. The unchanged score is zero. Using the same mirror assignment on the shortened 2.1 Å case would miss the slight radius difference. Its minimum pairs the shortened contact with one of the two shorter template vectors.

`symmetricControls` uses an ideal tetrahedron, the rounded tetrahedral coordinates and an octahedron. The ideal tetrahedral unit vectors have pairwise dot product −1/3. The stored template is slightly asymmetric, so a 2.9 Å axial probe need not score exactly −3 for a tetrahedron. Four lateral probes independently reconstruct the site's x and y coordinates from differences of squared distances. Radius 2.2 then predicts the axial probe energy within 1e−10. The two axial probes must imply the same height within 1e−12. These tolerances allow binary64 arithmetic in the smooth inverse distance calculation. Occupied sites, the opposite direction, distances past the cutoff and a fully occupied octahedron give zero. `simpleMetals` checks the Mg and Ca plateau through 2.6 Å and the linear decrease in magnitude through 3.0 Å.

## Reproduction and checks

Run `mvn -Dtest=MetalCoordinationTest test` in `validation/java` with the configured pin. For isolated checks use a separate test copy with `PIN = false`. Compile the proposed ChemPLP change with `javac --release 8` and place those classes ahead of the matching OCL JAR. JUnit Console was run with assertions enabled.

| Code | Pinned observations | Corrected expectations |
| --- | ---: | ---: |
| Each unchanged parent, 8b796f0e, 2026.12.2 and 4a80692d | 6/6 | 2/6 |
| Release and snapshot with RMSD comparison alone | — | 3/6 |
| Release and snapshot with assignments alone | — | 3/6 |
| Release and snapshot with both | — | 6/6 |
| Pin with both changes alone | — | 4/6 |
| Pin with both and merged b7ea8e50 | — | 6/6 |

The RMSD edit alone restores `axialFirst`. The assignment edit alone restores `equatorialPlane`. The standalone draft example and its equatorial-first reorder gave the first two table rows on all parents and complete fixes.

**Backport prerequisite.** [The mapped-centroid correction](alignment-audit.md) from upstream #221 is present in the release and snapshot. Applying only the metal patch to the old pin introduces an extra tetrahedral vacancy and yields −4.930363 instead of −5.093102 on the first tilted probe. Both checks pass with the merged Kabsch class. This prerequisite matters for the complete geometry controls even though the short example works on a bare pin backport.

The six cases and 58 existing docking, interaction and pose checks passed together on the pin, the pin with mapped centroids, and that combination with the metal proposal and corrected assertions. With assertions disabled, the six focused tests also passed on the parent and on the complete corrected pin. Replacing the observed score 0 with −6 for the first axial probe in a temporary copy failed both input-order tests on the pin.

A separate sweep on 4a80692d checked every missing vertex and every permutation of the remaining acceptors. It repeated each ideal case in two frames with and without deterministic small perturbations. Missing vacancies were scored at their ideal positions and each occupied position was checked for zero. All 480 five-coordinate cases missed the expected −6 plateau on the parent and reached it after correction. The 96 tetrahedral and 2,880 octahedral cases passed on both. Across both runs no occupied position was rewarded.

To reproduce the sweep, order the tetrahedral vertices with +z first and then the three ideal test vectors, the trigonal vertices as +z, −z, +x and the two 120° equatorial neighbours with positive y first, and octahedral vertices as ±z, ±x, ±y. Use 2.2 Å radii, the identity and (0.6z−0.8y+3.2, 0.8z+0.6y−5.6, −x+0.4). For the perturbed pass add (0.04 sin i, 0.03 cos(i+1), 0.02 sin(i−1)) Å to occupied oxygen i after transforming it, using the original zero-based vertex index in radians. Leave the probes at the transformed ideal coordinates. No random or private input is involved. These results await independent review.
