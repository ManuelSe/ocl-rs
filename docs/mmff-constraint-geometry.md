# MMFF position restraints and hydrogen filtering

`MmffConstraintGeometryTest` uses synthetic coordinates in Å and explicit hydrogens. The fixtures isolate terms and do not represent optimized geometries. Energies are in kcal/mol. All three bundled parameter sets are used for torsions.

## Restraint geometry

For a displacement of length r from the reference and a flat radius d, let u = max(0, r − d). The energy is k u²/2. Outside the flat region the gradient points along the displacement with magnitude k u. Inside the region the gradient is zero. Centered Cartesian energy differences use steps of 10⁻⁴ and 10⁻⁵ Å. At a positive boundary along +x only the outward sample contributes, giving k h/4 for that component at step h.

- In ethanol, the first carbon is moved 0.25 Å inside a radius of 0.5 Å. The remaining heavy atoms are displaced by (1,2,2) and (−2,1,−2). Each contributes 3.125 k. Moving every hydrogen leaves the sum unchanged. Tests cover k of 0, 1, 2 and 50. The largest centered difference error allowance is 2 × 10⁻⁷ for this panel, allowing second-order truncation and subtraction at energies above 300.
- With only this term active and k = 1, the public field scales the gradient by 0.1. Calling `addGradient` evaluates the full gradient again after `zeroGradient`. In the minimizer, fixing carbon 1 preserves its entire contribution while the oxygen relaxes. Only the oxygen moves, leaving 3.125 kcal/mol.
- The all-heavy-atom constructor snapshots coordinates. The external constructor retains its reference array. Moving the source oxygen leaves the snapshot intact. Changing the external point by (3,4,0) gives 12.5 at k = 1 and d = 0. Individual hydrogens can be restrained externally and omitted by the hydrogen filter.
- `flatBoundary` records the explicit denominator floor of 10⁻⁸ Å. For k = 1, d = 0 and r = 10⁻⁹ Å the analytic energy derivative and numerical slope are 10⁻⁹. Both reported gradients are 10⁻¹⁰. This is a regularization observation. No new scientific cutoff is proposed.
- The direct gradient controls use k = 1 and atom zero for the external term. The independently differentiated energies also cover other k values and indices. [The earlier gradient cases](model-audit.md) retain the pin differences for force-001 and force-002, corrected upstream in #197 and #198.

## force-019 — torsion filtering

The overload for filtered energy was introduced across MMFF terms in upstream commit `785447b3`. The field passes `skipHydrogen` to each term. The torsion implementation accepts the argument and ignores it. Other contributions filter interactions involving hydrogen, including both ends of a stretch-bend term. `filteredControls` checks an explicit 90° water angle with unit bond lengths using the MMFF94 values of 103.978°, 0.969 Å and coupling 0.210. A distinct electrostatic control imposes charges −0.8 and +0.4 and separation class ONE_X to exercise the term directly. It makes no claim that this bonded pair belongs in a nonbonded list.

At 90° the independent torsion expression reduces to (V1 + 2 V2 + V3)/2. The type-zero rows are shared by the three bundled torsion tables in `resources/forcefield/mmff94`.

| Atom types | V1 | V2 | V3 | 90° energy |
| --- | ---: | ---: | ---: | ---: |
| 5,1,1,5 | 0.284 | −1.386 | 0.314 | −1.087 |
| 1,1,1,5 | 0.639 | −0.630 | 0.264 | −0.1785 |
| 1,1,1,1 | 0.103 | 0.681 | 0.332 | 0.8985 |

With two threefold groups offset by a quarter turn about the ethane C–C axis, the first and second harmonics cancel and all third cosines vanish. Nine constant contributions give −3.546. Filtering leaves all nine rows and the same energy on each unchanged build.

The proposed change records whether the constructed term includes an atom of atomic number one. Filtered calls then give zero and emit no row for these terms. The full field retains only its header in the filtered ethane fixture. The tests cover both hydrogen ends separately, a terminal deuterium without another hydrogen in that torsion, a four-carbon control, absent detail buffers, unfiltered energies and finite differences of unfiltered gradients. This assumes the atom types remain fixed for the lifetime of the parameterized term.

## force-020 — external restraint identification

An external restraint refers to one specific atom. The `atoms` field currently reads `all` for every such row. Three water restraints with the same distance, radius and energy produce indistinguishable atom fields. The proposed correction prints the zero-based constrained atom like the other atom-specific terms. The field test checks every column and the header, summed energy, and the surviving oxygen row when hydrogens are omitted. An all-heavy-atom restraint keeps `all`. No parser was found in the checked OCL sources. External consumers matching literal `all` on `extPosConstraint` rows may need an update.

## Reproduction

Run `mvn -Dtest=MmffConstraintGeometryTest test` in `validation/java` with the configured pin. The seventh method, `vocabulary`, also exercises the public mechanics helper constructors, exception messages, separation values on a five-carbon path, and the MMFF aromaticity enum on benzene and cyclohexane.

For candidate checks only, compile a separate copy with `PIN = false`. Compile the two modified sources separately with `javac --release 8` and place the resulting classes ahead of the corresponding unmodified JAR. With assertions enabled, JUnit Console gave the same results on pin `8b796f0e` twice, release 2026.12.2 and snapshot `4a80692d`.

| Classes and expectations | Passed | Remaining mismatches |
| --- | ---: | --- |
| Unmodified, pinned observations | 7/7 | none |
| Unmodified, corrected expectations | 5/7 | both findings |
| force-019 only, corrected expectations | 6/7 | externalRows |
| force-020 only, corrected expectations | 6/7 | torsionHydrogens |
| Both, corrected expectations | 7/7 | none |

The standalone draft examples also ran against each parent, isolated correction and both together. The first printed −1.087 and false before correction, then 0.0 and true. The second printed all twice before correction, then 0 and 1. On the pin, 61 existing mechanics tests passed unchanged on the parent and each isolated overlay. With both corrections, 68/68 passed including the new corrected assertions. The same 68 passed with the force-009 and force-010 proposals and their respective corrected assertions included. This evidence covers local checks pending independent review.
