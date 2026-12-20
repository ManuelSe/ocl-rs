# MMFF optimizer scale and convergence

[ScaleGradientAuditTest](../validation/java/src/test/java/ScaleGradientAuditTest.java)
checks force-003 on pin 8b796f0e. Run `python3 scripts/project.py test-java`
after integration. Distances are in Å, energies in kcal/mol and derivatives
in kcal/(mol Å). All inputs are synthetic.

## Contract and scope

[ForceField](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/ForceField.java#L8-L12)
specifies that updateGradient returns the gradient scale.
[ForceFieldMMFF94](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/ForceFieldMMFF94.java#L183-L204)
first multiplies all components by 0.1. If their largest signed value
then exceeds 10, a second factor starting at 0.1 is applied. That factor
is halved until its product with the largest scaled component is at most
10. The two-pass branch returns just the second factor. Both passes
were already present in 001a9c59, including in the source before
the package move at 8eb4f828.

The proposed change returns the product in the two-pass branch. Preserve
the exact gradient arithmetic, the signed maximum, the threshold and
the single-pass return value. These are separate design choices. In
particular, addGradient recomputes the scaled vector and ignores the
return value. Calling it after updateGradient is a public way to inspect
the scale on a deterministic field. This check does not assess the
suitability of adding scaled terms to external scoring gradients.

## Independent checks

- On isolated Na+, verify zero native energy. Add one external term
  E = 5x² with derivative 10x along x. The first scaling alone maps
  a raw 100 to 10. The next branch maps 200 to 2, 1010 to 5.05 and
  2010 to 5.025. Those require factors 0.01, 0.005 and 0.0025.
  Check negative and zero controls, nonzero initial accumulator values
  on spectator axes and unchanged coordinates.
- For an Na+ and Cl− pair 1.5 Å apart on x, disable van der Waals and
  use the default constant dielectric. Differentiating the MMFF energy
  −332.0716/(r + 0.05) gives slope 332.0716/1.55². The two x components
  have opposite signs. Both show a factor 0.01, while 0.1 is reported.
- For the quadratic starting at x = 20, the initial direction is −2.
  The full step lands at x = 18 and E = 1620. The raw derivative is
  180, so the scaled derivative is 1.8. The
  [stopping test](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/AbstractForceField.java#L211-L226)
  divides 1.8 × 18 by max(E × scale, 1). This gives 2 with the full
  factor, versus 0.2 on the pin. Deliberately choose a loose tolerance
  0.5 and a budget of one step. The pin reports success, whereas the
  corrected comparison reaches the iteration limit. With tolerances
  0.1 and 2.5 the decisions agree. Both converge at the minimum with
  20 steps allowed and tolerance 1e−5.

Use absolute bounds 1e−15 on scales, 1e−12 on vector entries and
1e−10 on the ion and first-step energies. These allow rounding in a few
binary64 operations at the stated magnitudes. Status codes are exact.

## Differential checks

With JDK 21, all four original methods passed on 8b796f0e, 24c640de
and 45b1a43f. Requiring corrected behavior failed the two high-scale
witnesses and the convergence witness on each original build. Compiling
the changed class with `javac --release 8` and placing it ahead of each
JAR restored 4/4 with zero skips. Only updateGradient was changed.

For an additional comparison on the pin, generate one conformer for each
of C, CCO, CC(=O)O, c1ccccc1, C1CCCCC1, CC(C)N, COC and ClCCC with
ConformerGenerator(seed, null, false) for seeds 7, 42 and 53. On fresh
molecule copies shift atom zero along x by 0, 0.25 or 0.5 Å. Use MMFF94
with default settings. Across 72 minimizations the initial energies,
scaled gradient vectors, successful status codes, final energies and
positions matched exactly before and after the correction. This does
not guarantee identical stopping behavior for other inputs. When the
denominator changes, more iterations can be needed and final coordinates
can differ. The discrepancy remains pending independent review.
