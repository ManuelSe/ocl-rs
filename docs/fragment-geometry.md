# Fragment geometry and torsion measurements

`FragmentGeometryTest` covers the geometry of assembled conformers and the
flexibility model. Its repository observations use `PIN=true`. Corrected
expectations are separate. Both local proposals reproduce at `8b796f0e`,
2026.12.2 and `4a80692d` and await review.

## conformergen-005 · Unrecorded starting angle

`Conformer.getBondTorsion` documents −1 for an unset entry. Constructing a
conformer from the same molecule and coordinates is enough to reach that
state. `BaseConformer.rotateTo` subtracts −1 from the requested angle.
For trans butane and a target of 90°, rotating by 91° produces 271°,
equivalent to −89°. The stored value is then 90° and the discrepancy persists
on subsequent turns.

The independent check projects terminal directions onto the plane normal to
the bond. It uses the signed angle between the projected rays, with OCL's
sign convention. For a virtual terminal the direction is opposite the sum
of its two normalized substituent rays. The test uses angular residuals
modulo 360°, including negative and multi-turn targets. Butane, pentane,
one and two virtual terminals, hex-3-yne and a disconnected spectator are
checked at 1e−8 degrees. Distances on each side must remain unchanged
within 1e−10 Å, and stationary atoms must remain fixed.

The proposal measures the angle with `TorsionDB.calculateTorsionExtended`
when the entry is absent. A copy of the torsion atom array prevents
temporary virtual-terminal substitutions from affecting the rotor. Neighbor
helpers are requested for virtual terminals. If the measurement is nonfinite,
no rotation or new torsion is recorded. Already recorded values retain the
original arithmetic. The caller still needs matching atom numbering and
valid geometry. A stale value left after unrelated coordinate edits is
outside this change.

## rigidfragment-004 · Isotope-defined tetrahedral centers

The example `[2H][C@]([3H])(F)CC` has four distinct substituents on the
central carbon. Reversing the stereo marker must reverse the signed volume.
In the test traversal, the scalar triple product of the first three
substituent coordinates relative to the fourth is positive for `@` and
negative for `@@`. Coordinates are also converted to a fresh 3D canonical
ID after ordinary hydrogen removal and helper invalidation. The parent
returns the opposite enantiomer when an initially empty cache is supplied.
With caching disabled the same input and seed preserve the configuration.
A cache previously populated by an H/D example can mask the defect.

`RigidFragmentProvider.createFragment` gives every hydrogen in the working
fragment mass 2, including tritium. Cache canonicalization then treats
two distinguishable substituents as equivalent. This reassignment happens with a
disabled cache as well, although the copied parities then survive. Simply
giving unlabelled H mass 1 on labelled fragments still conflates it with
explicit protium. That alternative left 12 mismatches on the last two
traversals with ordinary H and protium below. These tests check OCL's
distinction between an explicit isotope and an unspecified mass.

The revised proposal protects all hydrogens and bypasses cache lookup
and insertion whenever the fragment contains a hydrogen isotope label.
That costs fresh generation for such fragments. Unlabelled fragments
retain the deuterium placeholder and unchanged keys. Existing cache files
and the original molecule are untouched. Old entries from labelled
compounds can still match ordinary queries, so custom caches populated
with labelled inputs may warrant rebuilding. A minimizer probe checks
ordinary ethane, all-D, singly labelled protium, all-protium and a repeat
of ordinary ethane. The parent hits four times. The proposal hits once,
counts three bypasses and presents the real isotope labels to the custom
minimizer with or without a cache.

The extended check used the twelve traversals below. Each traversal was checked
with both stereo markers, seeds 123, 42 and 621, initial ring, CIP and
simple symmetry helpers, and either a disabled cache or one private cache
per enantiomer pair. Each row represents 36 runs per build. Signed volume
and reconstructed 3D ID agreed on every classification.

| Input traversal | Parent mismatches | Corrected |
| --- | ---: | ---: |
| `[2H][C@]([3H])(F)CC` | 18 | 0 |
| `[3H][C@]([2H])(F)CC` | 18 | 0 |
| `CC[C@]([2H])([3H])F` | 12 | 0 |
| `F[C@]([2H])([3H])CC` | 12 | 0 |
| `[1H][C@]([2H])(F)CC` | 18 | 0 |
| `[2H][C@H](F)CC` | 0 | 0 |
| `[3H][C@H](F)CC` | 0 | 0 |
| `Cl[C@H](F)CC` | 0 | 0 |
| `[1H][C@]([3H])(F)CC` | 18 | 0 |
| `[1H][C@H](F)CC` | 0 | 0 |
| `F[C@H]([1H])CC` | 6 | 0 |
| `CC[C@H](F)[1H]` | 6 | 0 |

This panel gave 108 mismatches in 432 trials per build on the pin,
release and comparison snapshot, and zero mismatches on each patched
build. Both cached and uncached labelled H/D and H/T coordinates agree
atom by atom after the change for the seeded control. The unlabelled
chlorine control retains its exact cache hit and reflection checks.

## Additional geometry controls

- The core atom maps of `CCCCCOCC` must partition the graph with explicit
  hydrogens. The extended sets must contain exactly the core and its direct
  neighbors. Every extended mapping round-trips and internal distances
  survive fragment placement.
- For `CCCC.CC.O`, each component retains its internal distances. Projected
  centers coincide in x and y and consecutive bounding boxes have a 3 Å
  gap along z.
- The COD tables under `src/main/resources/resources/cod` supply the empirical
  inputs for the flexibility model. For open C4–C6 chains the 68° and 180°
  peaks have frequencies 9 and 91 with intervals 48–88 and 168–192°.
  Reflection gives the third interval 272–312°. The largest gap is 96°,
  and the two 120° contributions are discounted by factors
  1 − (9/91)^0.3 and 1 − √(9/91). For cyclohexane the 55° peak has interval
  44–66°. Symmetry gives an equally weighted mirror and a 228° largest
  gap. The six-member ring correction is 1/4.
- The local cosine transformation, graph weights and final power correction
  are checked against these reduced formulas, including all-false masks,
  implicit and explicit ordinary hydrogen and rigid controls. The check
  follows `TorsionRelevanceHelper`'s linear weights. The calculator's
  summary comment refers to a square root. No scientific change is
  proposed on the basis of that documentation difference.

## Verification

Compiled with `javac -proc:none` against JUnit and the pin. Both candidate
classes and standalone examples were built with `javac --release 8`.
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class FragmentGeometryTest`
passed seven observations twice on the pin and once each on the release
and comparison snapshot. Corrected challenges failed in exactly two
methods per unchanged parent, the one remaining method per isolated patch,
and zero methods with both patches. The Java examples changed from
`90 -89.0` to `90 90.0` and from `true false` to `true true` across all three
builds. Existing generator, cache, ensemble and population controls passed
25/25 on each isolated pin overlay.
All 32 methods passed with both corrections together and again with
[the generator proposals](generator-state.md) and
[the cache proposals](rigid-fragment-state.md) applied as well.
